# popsomatic R library: count parsing, recurrence panel of normals,
# Shearwater-style beta-binomial caller, artifact filters, burden and spectra.
# Depends only on data.table. Sourced by workflow/scripts/*.R and tests/r/.

suppressPackageStartupMessages(library(data.table))

COMP <- c(A = "T", C = "G", G = "C", T = "A", N = "N")
revcomp <- function(x) {
  vapply(strsplit(x, ""), function(b) paste(rev(COMP[b]), collapse = ""), "")
}

# ---------------------------------------------------------------------------
# Joint count matrix (bcftools query of mpileup AD/ADF/ADR) -> long table
# ---------------------------------------------------------------------------
COUNT_COLS <- c("chrom", "pos", "ref", "alts", "sample", "ad", "adf", "adr")

#' Read a cohort count matrix (bcftools query output, gzipped or plain).
#' keep: optional data.table with chrom and pos. Only the rows of those
#' positions are parsed (every sample's row at a kept position is kept, so
#' the result at those positions is the same as with the whole file). The
#' file is read in blocks, so memory follows the kept rows, not the file.
read_counts <- function(path, keep = NULL, block_lines = COUNTS_BLOCK_LINES) {
  if (!file.exists(path) || !length(readLines(path, n = 1L, warn = FALSE))) {
    return(empty_counts())
  }
  if (is.null(keep)) {
    raw <- fread(path, header = FALSE, col.names = COUNT_COLS, sep = "\t",
                 colClasses = list(character = c(1, 3:8), integer = 2), na.strings = NULL)
    return(parse_counts(raw))
  }
  want <- unique(paste(keep$chrom, keep$pos, sep = "\t"))
  if (!length(want)) return(empty_counts())
  parts <- list()
  .for_each_raw_block(path, block_lines, function(raw) {
    raw <- raw[paste(chrom, pos, sep = "\t") %chin% want]
    if (nrow(raw)) parts[[length(parts) + 1L]] <<- raw
  })
  parse_counts(rbindlist(parts))
}

#' Apply fun() to the parsed counts of one genomic bin at a time (bin_bp of
#' one contig) and rbind the results. Every row of a position lands in the
#' same bin, whatever its place in the file (pseudo-reference cohorts write
#' one pileup per genome, one after another, inside each chunk), so a
#' function that works per site (recurrence, Shearwater p-values) gives the
#' same rows as on the whole matrix. Memory follows the largest bin. The bins
#' are written as plain text under tmpdir and removed afterwards.
counts_by_bin <- function(path, fun, tmpdir = tempdir(), bin_bp = COUNTS_BIN_BP,
                          block_lines = COUNTS_BLOCK_LINES) {
  if (!file.exists(path) || !length(readLines(path, n = 1L, warn = FALSE))) {
    return(fun(empty_counts()))
  }
  dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
  dir <- tempfile("counts_bins_", tmpdir = tmpdir)
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE), add = TRUE)
  bins <- character()
  n_rows <- 0
  .for_each_raw_block(path, block_lines, function(raw) {
    b <- paste0(raw$chrom, ":", raw$pos %/% bin_bp)
    for (u in unique(b)) {
      id <- match(u, bins)
      if (is.na(id)) { bins <<- c(bins, u); id <- length(bins) }
      fwrite(raw[b == u], file.path(dir, sprintf("%07d.tsv", id)), append = TRUE,
             sep = "\t", col.names = FALSE, quote = FALSE)
    }
    n_rows <<- n_rows + nrow(raw)
  })
  message(sprintf("counts_by_bin: %.0f rows in %d bins of %g bp", n_rows, length(bins), bin_bp))
  out <- lapply(seq_along(bins), function(id) {
    raw <- fread(file.path(dir, sprintf("%07d.tsv", id)), header = FALSE, col.names = COUNT_COLS,
                 sep = "\t", colClasses = list(character = c(1, 3:8), integer = 2), na.strings = NULL)
    fun(parse_counts(raw))
  })
  rbindlist(out, fill = TRUE)
}

COUNTS_BLOCK_LINES <- 2e6
# 1 Mb: the densest 5 Mb bins of a 225-library cohort (about a billion rows
# in all) took shearwater past 16 GB. Results do not depend on the bin size.
COUNTS_BIN_BP <- 1e6

.for_each_raw_block <- function(path, block_lines, fun) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "r") else file(path, "r")
  on.exit(close(con))
  repeat {
    lines <- readLines(con, n = block_lines, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[nzchar(lines)]
    if (length(lines)) {
      # one string ending in a newline: older data.table reads a single
      # line without one as a file name
      fun(fread(text = paste0(paste(lines, collapse = "\n"), "\n"), header = FALSE, col.names = COUNT_COLS, sep = "\t",
                colClasses = list(character = c(1, 3:8), integer = 2), na.strings = NULL))
    }
  }
  invisible(NULL)
}

#' Raw query rows -> long table (one row per sample x site x allele).
parse_counts <- function(raw) {
  if (!nrow(raw)) return(empty_counts())
  ad <- .int_cols(raw$ad); adf <- .int_cols(raw$adf); adr <- .int_cols(raw$adr)
  complete_alleles(raw, expand_alleles(raw, ad, adf, adr), ad, adf, adr)
}

#' Give every sample piled up at a site a row (alt_n = 0) for every allele
#' seen there in any sample with the same REF base. A joint mpileup does this
#' by itself; pileups split by calling reference (one per genome in the
#' pseudo-reference modes) list only each group's own alleles, and the
#' recurrence panel and beta-binomial background need the zero counts.
complete_alleles <- function(raw, out, ad = .int_cols(raw$ad), adf = .int_cols(raw$adf),
                             adr = .int_cols(raw$adr)) {
  if (!nrow(out)) return(out)
  site <- data.table(chrom = raw$chrom, pos = raw$pos, ref = toupper(raw$ref), sample = raw$sample,
                     depth = .row_sum(ad), depth_f = .row_sum(adf), depth_r = .row_sum(adr))
  site <- unique(site, by = c("chrom", "pos", "ref", "sample"))
  alleles <- unique(out[, .(chrom, pos, ref, alt)])
  full <- merge(site, alleles, by = c("chrom", "pos", "ref"), allow.cartesian = TRUE)
  full <- merge(full, out[, .(chrom, pos, ref, alt, sample, alt_n, alt_f, alt_r)],
                by = c("chrom", "pos", "ref", "alt", "sample"), all.x = TRUE)
  for (k in c("alt_n", "alt_f", "alt_r")) set(full, which(is.na(full[[k]])), k, 0L)
  full[, names(empty_counts()), with = FALSE]
}

empty_counts <- function() {
  data.table(chrom = character(), pos = integer(), ref = character(), alt = character(),
             sample = character(), depth = integer(), alt_n = integer(),
             alt_f = integer(), alt_r = integer(), depth_f = integer(), depth_r = integer())
}

#' Comma-separated integer fields -> list of integer columns (field k of
#' every row; missing or non-numeric fields are 0). Vectorised: a list of
#' one vector per row cost about 1 KB per row on cohort-sized matrices.
.int_cols <- function(x) {
  cols <- if (length(x)) tstrsplit(x, ",", fixed = TRUE, fill = NA_character_) else list()
  if (!length(cols)) cols <- list(rep(NA_character_, length(x)))
  lapply(cols, function(v) {
    v <- suppressWarnings(as.integer(v)); v[is.na(v)] <- 0L; v
  })
}

.row_sum <- function(cols) Reduce(`+`, cols)

.col_or_zero <- function(cols, k, n) if (k <= length(cols)) cols[[k]] else integer(n)

#' One row per sample x site x non-reference allele (the mpileup '<*>' is dropped).
expand_alleles <- function(raw, ad = .int_cols(raw$ad), adf = .int_cols(raw$adf),
                           adr = .int_cols(raw$adr)) {
  n <- nrow(raw)
  alts <- if (n) tstrsplit(raw$alts, ",", fixed = TRUE, fill = NA_character_) else list()
  ref <- toupper(raw$ref)
  ok_ref <- ref %chin% c("A", "C", "G", "T")
  depth <- .row_sum(ad); depth_f <- .row_sum(adf); depth_r <- .row_sum(adr)
  pieces <- lapply(seq_along(alts), function(j) {
    i <- which(alts[[j]] %chin% c("A", "C", "G", "T") & ok_ref)
    if (!length(i)) return(NULL)
    data.table(.i = i, .j = j, chrom = raw$chrom[i], pos = raw$pos[i], ref = ref[i],
               alt = alts[[j]][i], sample = raw$sample[i], depth = depth[i],
               alt_n = .col_or_zero(ad, j + 1L, n)[i],
               alt_f = .col_or_zero(adf, j + 1L, n)[i], alt_r = .col_or_zero(adr, j + 1L, n)[i],
               depth_f = depth_f[i], depth_r = depth_r[i])
  })
  out <- rbindlist(pieces)
  if (!nrow(out)) return(empty_counts()[, .(chrom, pos, ref, alt, sample, depth, alt_n, alt_f, alt_r,
                                            depth_f, depth_r)])
  setorder(out, .i, .j)
  out[, c(".i", ".j") := NULL]
  out[]
}

# ---------------------------------------------------------------------------
# Recurrence panel of normals
# ---------------------------------------------------------------------------
#' Number of distinct animals with alt evidence per site-allele.
recurrence_table <- function(counts, samples, min_alt = 2, min_vaf = 0) {
  x <- merge(counts, samples[, .(sample, animal)], by = "sample")
  x[, has_alt := alt_n >= min_alt & (depth > 0 & alt_n / pmax(depth, 1) >= min_vaf)]
  x[, .(n_animals_alt = uniqueN(animal[has_alt]),
        n_samples_alt = sum(has_alt),
        animals_alt = paste(sort(unique(animal[has_alt])), collapse = ",")),
    by = .(chrom, pos, ref, alt)]
}

write_pon_vcf <- function(rec, min_animals, fai, path) {
  contigs <- fread(fai, header = FALSE, select = 1:2, col.names = c("chrom", "len"),
                   colClasses = list(character = 1))
  pon <- rec[n_animals_alt >= min_animals]
  pon[, ord := match(chrom, contigs$chrom)]
  setorder(pon, ord, pos, alt)
  con <- file(path, "w")
  on.exit(close(con))
  writeLines(c("##fileformat=VCFv4.2",
               "##source=popsomatic recurrence panel of normals",
               sprintf("##contig=<ID=%s,length=%d>", contigs$chrom, contigs$len),
               "##INFO=<ID=NANIMALS,Number=1,Type=Integer,Description=\"Animals with alt reads\">",
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"), con)
  if (nrow(pon)) {
    # one record per position and REF base, alleles joined. With per-genome
    # pseudo-references (bxd/cc/do) samples at one position can have
    # different REF bases, so a position can carry two records.
    v <- pon[, .(alt = paste(unique(alt), collapse = ","),
                 n = max(n_animals_alt), ord = ord[1]), by = .(chrom, pos, ref)]
    setorder(v, ord, pos, ref)
    writeLines(sprintf("%s\t%d\t.\t%s\t%s\t.\t.\tNANIMALS=%d",
                       v$chrom, v$pos, v$ref, v$alt, v$n), con)
  }
  invisible(nrow(pon))
}

# ---------------------------------------------------------------------------
# Beta-binomial (Shearwater-style) caller
# ---------------------------------------------------------------------------
#' Upper tail P(X >= x) for X ~ BetaBinomial(n, mean mu, overdispersion rho).
pbb_upper <- function(x, n, mu, rho) {
  stopifnot(length(x) == length(n), length(n) == length(mu))
  a <- mu * (1 - rho) / rho
  b <- (1 - mu) * (1 - rho) / rho
  out <- numeric(length(x))
  for (i in seq_along(x)) {
    xi <- x[i]; ni <- n[i]
    if (is.na(xi) || ni <= 0 || xi <= 0) { out[i] <- 1; next }
    if (xi > ni) { out[i] <- 0; next }
    k <- if (xi <= ni - xi) 0:(xi - 1) else xi:ni
    lp <- lchoose(ni, k) + lbeta(k + a[i], ni - k + b[i]) - lbeta(a[i], b[i])
    s <- sum(exp(lp))
    out[i] <- if (xi <= ni - xi) max(0, 1 - s) else min(1, s)
  }
  out
}

#' Lower tail P(X <= x) for X ~ BetaBinomial(n, mean mu, overdispersion rho).
#' n, mu and rho are recycled to the length of x.
pbb_lower <- function(x, n, mu, rho) {
  len <- length(x)
  n <- rep_len(n, len); mu <- rep_len(mu, len); rho <- rep_len(rho, len)
  out <- rep(NA_real_, len)
  for (i in seq_len(len)) {
    xi <- x[i]; ni <- n[i]
    if (is.na(xi) || is.na(ni) || is.na(mu[i]) || is.na(rho[i]) || ni <= 0) next
    if (xi >= ni) { out[i] <- 1; next }
    if (xi < 0) { out[i] <- 0; next }
    a <- mu[i] * (1 - rho[i]) / rho[i]; b <- (1 - mu[i]) * (1 - rho[i]) / rho[i]
    k <- 0:xi
    lp <- lchoose(ni, k) + lbeta(k + a, ni - k + b) - lbeta(a, b)
    out[i] <- min(1, sum(exp(lp)))
  }
  out
}

# ---------------------------------------------------------------------------
# Germline-het test (filters.germline_vaf_test: cap | betabinom | both)
# ---------------------------------------------------------------------------
# A somatic call should sit well below the VAF of a germline het. The hard cap
# (modes.<mode>.max_vaf) ignores depth: at 12x a 4/12 site passes it although
# a het can easily give 4/12, and at 300x a 0.37 site fails it although a het
# almost never gives 0.37 by chance alone. The het test asks instead: if this
# site were a germline het, how likely is an alt count this low or lower?
#   p_het = P(X <= alt_n), X ~ BetaBinomial(depth, mu_het, rho_het)
# mu_het (allele balance at hets, < 0.5 with reference bias) and rho_het
# (extra spread between sites from allele-specific expression, ASE) are
# fitted on known germline het sites of the cohort, per tissue, because ASE
# differs between tissues. A call fails the test when p_het >= alpha.

HET_TEST_DEFAULTS <- list(alpha = 0.01, min_fit_sites = 200L, min_fit_depth = 20L,
                          default_mu = 0.5, default_rho = 0.05, mu = NULL, rho = NULL,
                          max_fit_positions = 200000L)

#' Known germline het positions used to fit the het model: all of them, or a
#' fixed random subset of max_fit_positions (0 = all). In DO every animal is
#' het at a large share of founder SNPs, so reading the cohort counts at every
#' het position of every animal would not fit in memory; a subset fits mu and
#' rho per tissue just as well.
het_fit_positions <- function(germline, max_n = HET_TEST_DEFAULTS$max_fit_positions, seed = 1L) {
  if (is.null(germline) || !nrow(germline) || !all(c("gt", "chrom", "pos") %in% names(germline)))
    return(data.table(chrom = character(), pos = integer()))
  pos <- unique(germline[gt == "het", .(chrom = as.character(chrom), pos = as.integer(pos))])
  max_n <- as.numeric(max_n)
  if (length(max_n) && !is.na(max_n) && max_n > 0 && nrow(pos) > max_n) {
    set.seed(seed)
    # computed outside [ ]: inside, `pos` would be the column, not the table
    keep <- sort(sample.int(nrow(pos), max_n))
    pos <- pos[keep]
  }
  pos
}

het_cfg <- function(cfg) {
  out <- HET_TEST_DEFAULTS
  for (k in names(cfg)) if (!is.null(cfg[[k]]) && !identical(cfg[[k]], "None")) out[[k]] <- cfg[[k]]
  out
}

#' Maximum-likelihood beta-binomial fit of allele counts k out of depth n.
#' Returns mu (mean allele fraction) and rho (overdispersion, 0 = binomial).
fit_betabinom <- function(k, n) {
  ok <- !is.na(k) & !is.na(n) & n > 0
  k <- k[ok]; n <- n[ok]
  nll <- function(par) {
    mu <- plogis(par[1]); rho <- plogis(par[2])
    a <- mu * (1 - rho) / rho; b <- (1 - mu) * (1 - rho) / rho
    -sum(lbeta(k + a, n - k + b) - lbeta(a, b))
  }
  mu0 <- min(max(sum(k) / sum(n), 0.01), 0.99)
  # method-of-moments start for rho, kept inside (1e-4, 0.5)
  v <- stats::var(k / n); bin <- mean(mu0 * (1 - mu0) / n)
  nb <- mean(n)
  rho0 <- if (is.finite(v) && v > bin) min(max((v - bin) / (mu0 * (1 - mu0) * (1 - 1 / nb)), 1e-4), 0.5) else 1e-3
  o <- stats::optim(c(qlogis(mu0), qlogis(rho0)), nll, method = "Nelder-Mead",
                    control = list(maxit = 2000, reltol = 1e-10))
  list(mu = plogis(o$par[1]), rho = plogis(o$par[2]), converged = o$convergence == 0)
}

#' Allele counts of each sample at the known germline het sites of its genome.
#' germline: genome, chrom, pos, and gt (het | hom); alt is used when present,
#' otherwise the sample's most-supported alt allele at the site. Returns
#' sample, tissue, chrom, pos, alt_n, depth.
het_site_counts <- function(counts, samples, germline) {
  empty <- data.table(sample = character(), tissue = character(), chrom = character(),
                      pos = integer(), alt_n = integer(), depth = integer())
  if (is.null(germline) || !nrow(germline) || !"gt" %in% names(germline) ||
      !"genome" %in% names(samples) || !nrow(counts)) return(empty)
  het <- unique(germline[gt == "het", intersect(c("genome", "chrom", "pos", "alt"), names(germline)),
                         with = FALSE])
  het[, pos := as.integer(pos)]
  smp <- samples[, .(sample, genome, tissue)]
  x <- merge(counts[, .(sample, chrom, pos, ref, alt, depth, alt_n)], smp, by = "sample")
  on <- intersect(c("genome", "chrom", "pos", "alt"), names(het))
  x <- merge(x, het, by = on)
  if (!nrow(x)) return(empty)
  setorder(x, sample, chrom, pos, -alt_n)
  x <- x[, .SD[1], by = .(sample, chrom, pos)]
  x[, .(sample, tissue, chrom, pos, alt_n, depth)]
}

#' Het allele-balance model per tissue: fitted on that tissue's known het
#' sites (depth >= min_fit_depth) when it has >= min_fit_sites, else on all
#' tissues of the cohort pooled, else the configured defaults. mu / rho set in
#' the config override the fit ("fixed"). leak_rate is the share of the fit's
#' own known hets that the test would wrongly pass as somatic at alpha: it
#' should be close to alpha if the model fits.
het_fit_table <- function(het_counts, tissues, cfg) {
  cfg <- het_cfg(cfg)
  tissues <- sort(unique(as.character(tissues)))
  h <- het_counts[depth >= cfg$min_fit_depth]
  leak <- function(d, mu, rho) if (nrow(d)) mean(pbb_lower(d$alt_n, d$depth, mu, rho) < cfg$alpha) else NA_real_
  one <- function(d, src) {
    f <- fit_betabinom(d$alt_n, d$depth)
    data.table(source = src, n_sites = nrow(d), median_depth = as.numeric(median(d$depth)),
               mu = f$mu, rho = f$rho, converged = f$converged)
  }
  pooled <- if (nrow(h) >= cfg$min_fit_sites) one(h, "fitted_cohort") else
    data.table(source = "default", n_sites = nrow(h), median_depth = if (nrow(h)) as.numeric(median(h$depth)) else NA_real_,
               mu = cfg$default_mu, rho = cfg$default_rho, converged = NA)
  out <- rbindlist(lapply(tissues, function(t) {
    d <- h[tissue == t]
    r <- if (nrow(d) >= cfg$min_fit_sites) one(d, "fitted_tissue") else copy(pooled)
    if (!is.null(cfg$mu)) { r[, mu := as.numeric(cfg$mu)]; r[, source := "fixed"] }
    if (!is.null(cfg$rho)) { r[, rho := as.numeric(cfg$rho)]; r[, source := "fixed"] }
    r[, `:=`(tissue = t, n_tissue_sites = nrow(d), leak_rate = leak(d, r$mu, r$rho))]
    r
  }))
  if (!nrow(out)) out <- data.table(tissue = character(), source = character(), n_sites = integer(),
                                    n_tissue_sites = integer(), median_depth = numeric(), mu = numeric(),
                                    rho = numeric(), converged = logical(), leak_rate = numeric())
  out[, alpha := cfg$alpha]
  setcolorder(out, c("tissue", "source", "n_sites", "n_tissue_sites"))
  out[]
}

#' p_het of each (alt_n, depth) under its tissue's het model.
het_pvalue <- function(alt_n, depth, tissue, fit) {
  i <- match(as.character(tissue), fit$tissue)
  pbb_lower(as.integer(alt_n), as.integer(depth), fit$mu[i], fit$rho[i])
}

#' TRUE where a call fails the germline-VAF test of the given kind:
#' cap: VAF > max_vaf; betabinom: p_het >= alpha (or no p_het); both: either.
germline_vaf_fail <- function(vaf, p_het, test = "cap", max_vaf = NULL, alpha = 0.01) {
  test <- if (is.null(test)) "cap" else match.arg(test, c("cap", "betabinom", "both"))
  cap <- if (is.null(max_vaf)) rep(FALSE, length(vaf)) else (!is.na(vaf) & vaf > max_vaf)
  bb <- is.na(p_het) | p_het >= alpha
  switch(test, cap = cap, betabinom = bb & !is.na(vaf), both = cap | (bb & !is.na(vaf)))
}

#' Test each sample x site-allele against the other animals of the cohort.
#' Background excludes every sample of the same animal (other tissues are
#' handled by the cross-tissue filter). Both strands must be significant.
shearwater <- function(counts, samples, rho = 1e-4, pseudocount = 0.5, fdr = 0.05,
                       min_alt = 3, one_strand = character()) {
  x <- shearwater_p(counts, samples, rho = rho, pseudocount = pseudocount, min_alt = min_alt,
                    one_strand = one_strand)
  shearwater_q(x, fdr = fdr, min_alt = min_alt)
}

#' Libraries whose reads all lie on one genomic strand per gene: single-end
#' (measured from the BAM when the strandedness table has paired_frac, else
#' the units sheet's layout) AND stranded (measured frac_r1_sense <= 0.2 or
#' >= 0.8). In these a true variant is never seen on both read strands, so
#' the two-strand tests (filters.min_alt_per_strand, Shearwater's per-strand
#' test) cannot be applied. Paired-end stranded libraries keep both strands
#' (read 1 and read 2 point opposite ways) and unstranded libraries carry
#' reads of both orientations, so both keep the test.
#' paths: strandedness tables (results/qc/{ref}/{sample}.strandedness.tsv);
#' layout: named vector/list sample -> "PE" | "SE" (| "mixed").
#' Returns data.table(sample, frac_r1_sense, paired, stranded, one_strand).
one_strand_libraries <- function(paths, layout = NULL, stranded_cut = 0.2) {
  empty <- data.table(sample = character(), frac_r1_sense = numeric(), paired = logical(),
                      stranded = logical(), one_strand = logical())
  paths <- unlist(paths)
  if (!length(paths)) return(empty)
  x <- rbindlist(lapply(paths, function(f) {
    d <- fread(f, sep = "\t", colClasses = list(character = "sample"))
    if (!"paired_frac" %in% names(d)) d[, paired_frac := NA_real_]
    d[, .(sample, frac_r1_sense = as.numeric(frac_r1_sense), paired_frac = as.numeric(paired_frac))]
  }))
  if (!nrow(x)) return(empty)
  lay <- if (is.null(layout)) rep(NA_character_, nrow(x)) else
    vapply(x$sample, function(s) { v <- layout[[s]]; if (is.null(v)) NA_character_ else as.character(v) }, "")
  # measured pairing wins; the sheet's layout only for tables written before
  # paired_frac existed; unknown = paired (keeps the test)
  x[, paired := fifelse(!is.na(paired_frac), paired_frac >= 0.5,
                        fifelse(is.na(lay), TRUE, lay != "SE"))]
  x[, stranded := !is.na(frac_r1_sense) & (frac_r1_sense <= stranded_cut | frac_r1_sense >= 1 - stranded_cut)]
  x[, one_strand := !paired & stranded]
  x[, .(sample, frac_r1_sense, paired, stranded, one_strand)]
}

#' Shearwater per-site step: background and p-values (no multiple testing).
#' Works on any set of whole sites, so it can run one genomic bin at a time
#' (counts_by_bin) with shearwater_q() applied once to all bins' rows.
#' one_strand: samples whose reads lie on one strand (one_strand_libraries());
#' these are tested on both strands pooled against the pooled background,
#' since their other strand has no reads and its test can never pass.
shearwater_p <- function(counts, samples, rho = 1e-4, pseudocount = 0.5, min_alt = 3,
                         one_strand = character()) {
  x <- merge(counts, samples[, .(sample, animal)], by = "sample")
  if (!nrow(x)) {
    return(data.table(sample = character(), chrom = character(), pos = integer(),
                      ref = character(), alt = character(), alt_n = integer(),
                      depth = integer(), p = numeric()))
  }
  key <- c("chrom", "pos", "ref", "alt")
  tot <- x[, .(Xf = sum(alt_f), Nf = sum(depth_f), Xr = sum(alt_r), Nr = sum(depth_r)), by = key]
  per_animal <- x[, .(af = sum(alt_f), nf = sum(depth_f), ar = sum(alt_r), nr = sum(depth_r)),
                  by = c(key, "animal")]
  bg <- merge(per_animal, tot, by = key)
  bg[, `:=`(mu_f = (Xf - af + pseudocount) / (Nf - nf + 2 * pseudocount),
            mu_r = (Xr - ar + pseudocount) / (Nr - nr + 2 * pseudocount))]
  x <- merge(x, bg[, c(key, "animal", "mu_f", "mu_r"), with = FALSE], by = c(key, "animal"))
  x[, `:=`(p_f = 1, p_r = 1)]
  test <- x$alt_n >= min_alt
  if (any(test)) {
    x[test, p_f := pbb_upper(alt_f, depth_f, mu_f, rho)]
    x[test, p_r := pbb_upper(alt_r, depth_r, mu_r, rho)]
  }
  x[, p := pmax(p_f, p_r)]
  pooled <- test & x$sample %chin% as.character(one_strand)
  if (any(pooled)) {
    bgp <- bg[, .(mu = (Xf + Xr - af - ar + pseudocount) / (Nf + Nr - nf - nr + 2 * pseudocount)),
              by = c(key, "animal")]
    x <- merge(x, bgp, by = c(key, "animal"), all.x = TRUE, sort = FALSE)
    pooled <- x$alt_n >= min_alt & x$sample %chin% as.character(one_strand)
    x[pooled, p := pbb_upper(alt_f + alt_r, depth_f + depth_r, mu, rho)]
    x[, mu := NULL]
  }
  x[, .(sample, chrom, pos, ref, alt, alt_n, depth, alt_f, alt_r, mu_f, mu_r, p_f, p_r, p)]
}

#' Shearwater multiple testing: BH over every tested row (alt_n >= min_alt)
#' of the cohort; a call needs q < fdr.
shearwater_q <- function(x, fdr = 0.05, min_alt = 3) {
  if (!nrow(x) || !"mu_f" %in% names(x)) {
    return(data.table(sample = character(), chrom = character(), pos = integer(),
                      ref = character(), alt = character(), alt_n = integer(),
                      depth = integer(), p = numeric(), q = numeric(), call = logical()))
  }
  x[, q := 1]
  test <- x$alt_n >= min_alt
  if (any(test)) x[test, q := p.adjust(p, "BH")]
  x[, call := test & q < fdr]
  x[]
}

# ---------------------------------------------------------------------------
# Annotation helpers
# ---------------------------------------------------------------------------
#' Point-in-interval lookup. bed: chrom, start (0-based), end; returns logical.
in_bed <- function(chrom, pos, bed) {
  if (is.null(bed) || !nrow(bed)) return(rep(FALSE, length(pos)))
  # foverlaps uses closed intervals: a point is [pos, pos] and BED [s, e) is [s+1, e]
  q <- data.table(chrom = chrom, start = as.integer(pos), end = as.integer(pos), .i = seq_along(pos))
  b <- copy(bed)[, .(chrom = as.character(chrom), start = as.integer(start) + 1L, end = as.integer(end))]
  setkey(b, chrom, start, end)
  hits <- foverlaps(q, b, by.x = c("chrom", "start", "end"), type = "any", nomatch = NULL,
                    which = TRUE)
  out <- rep(FALSE, length(pos))
  out[unique(hits$xid)] <- TRUE
  out
}

#' Membership in a stranded BED6: with a known site strand only intervals on
#' that strand count; with unknown strand ("."), any interval counts.
in_bed_stranded <- function(chrom, pos, strand, bed) {
  if (is.null(bed) || !nrow(bed)) return(rep(FALSE, length(pos)))
  if (!"strand" %in% names(bed)) return(in_bed(chrom, pos, bed))
  out <- in_bed(chrom, pos, bed)
  for (st in c("+", "-")) {
    i <- which(strand == st)
    if (length(i)) out[i] <- in_bed(chrom[i], pos[i], bed[strand == st])
  }
  out
}

#' Transcribed strand of each site from the gene table: "+", "-", or "." when
#' no gene or genes on both strands overlap.
gene_strand <- function(chrom, pos, genes) {
  out <- rep(".", length(pos))
  if (is.null(genes) || !nrow(genes)) return(out)
  q <- data.table(chrom = chrom, start = as.integer(pos), end = as.integer(pos), .i = seq_along(pos))
  g <- genes[, .(chrom = as.character(chrom), start = as.integer(start) + 1L, end = as.integer(end), strand)]
  setkey(g, chrom, start, end)
  h <- foverlaps(q, g, type = "any", nomatch = NULL)
  if (!nrow(h)) return(out)
  s <- h[, .(st = if (uniqueN(strand) == 1L) strand[1] else "."), by = .i]
  out[s$.i] <- s$st
  out
}

#' Substitution class on the transcribed (RNA) strand, e.g. "A>G" for
#' A-to-I editing. Unknown strand gives the reference-strand class.
tx_class <- function(ref, alt, strand) {
  r <- ifelse(strand == "-", COMP[ref], ref)
  a <- ifelse(strand == "-", COMP[alt], alt)
  paste0(r, ">", a)
}

#' Six pyrimidine-collapsed classes (C>A C>G C>T T>A T>C T>G).
collapsed_class <- function(ref, alt) {
  flip <- ref %chin% c("A", "G")
  paste0(ifelse(flip, COMP[ref], ref), ">", ifelse(flip, COMP[alt], alt))
}

#' APOBEC3-type TCW context (DNA signature SBS2/13), on the transcribed strand.
#' `cls` is the transcribed-strand class from tx_class(). With unknown strand
#' both orientations are tested (C>T at TCW, or G>A at WGA).
apobec_context <- function(context, strand, cls) {
  ctx <- ifelse(strand == "-", revcomp(context), context)
  known <- strand %chin% c("+", "-")
  out <- cls == "C>T" & substr(ctx, 1, 1) == "T" & substr(ctx, 3, 3) %chin% c("A", "T")
  unk <- (cls == "C>T" & substr(context, 1, 1) == "T" & substr(context, 3, 3) %chin% c("A", "T")) |
         (cls == "G>A" & substr(context, 3, 3) == "A" & substr(context, 1, 1) %chin% c("A", "T"))
  ifelse(known, out, unk)
}

#' APOBEC1 RNA editing context: C>U flanked by A/U on both sides (WCW), the
#' A/U-rich preference of APOBEC1 in mouse liver and gut (mostly 3' UTRs).
apobec1_context <- function(context, strand, cls) {
  W <- c("A", "T")
  ctx <- ifelse(strand == "-", revcomp(context), context)
  known <- strand %chin% c("+", "-")
  out <- cls == "C>T" & substr(ctx, 1, 1) %chin% W & substr(ctx, 3, 3) %chin% W
  unk <- cls %chin% c("C>T", "G>A") & substr(context, 1, 1) %chin% W & substr(context, 3, 3) %chin% W
  ifelse(known, out, unk)
}

#' APOBEC1 mooring-like flank: the 10 nt 3' of the edited C on the transcript
#' (A/U-rich mooring sequence 4-6 nt downstream) are >= `min_au` A/U.
#' `flank` is the 21-nt reference window centred on the site. Unknown strand
#' tests C>T with the + orientation and G>A with the - orientation.
apobec1_mooring <- function(flank, strand, cls, min_au = 0.7) {
  ok <- !is.na(flank) & nchar(flank) == 21 & !grepl("N", flank)
  f0 <- ifelse(ok, flank, strrep("N", 21))
  au <- function(s) nchar(gsub("[^AT]", "", s)) / 10
  down_plus <- au(substr(f0, 12, 21))
  down_minus <- au(substr(revcomp(f0), 12, 21))
  known <- strand %chin% c("+", "-")
  out_known <- cls == "C>T" & ifelse(strand == "-", down_minus, down_plus) >= min_au
  out_unk <- (cls == "C>T" & down_plus >= min_au) | (cls == "G>A" & down_minus >= min_au)
  ok & ifelse(known, out_known, out_unk)
}

#' Rows of the cohort coverage BED (chrom start end n animal_list; sorted,
#' non-overlapping, as bedtools multiinter writes it) that contain one of the
#' given positions, read by one streaming awk pass. The whole file of a large
#' cohort (35 GB for 225 BXD heart libraries) does not fit in memory, and
#' covered_others() only looks up call positions.
read_coverage_at <- function(path, chrom, pos, tmpdir = tempdir()) {
  empty <- data.table(chrom = character(), start = integer(), end = integer(), n = integer(), names = character())
  if (!length(path) || !file.exists(path) || file.size(path) == 0 || !length(pos)) return(empty)
  q <- unique(data.table(chrom = as.character(chrom), pos = as.integer(pos)))
  setorder(q, chrom, pos)
  qf <- tempfile("covq", tmpdir = tmpdir)
  fwrite(q, qf, sep = "\t", col.names = FALSE)
  on.exit(unlink(qf))
  # positions per chromosome in order; one pointer per chromosome walks
  # forward with the (sorted) intervals: keep start < pos <= end
  awk <- paste0("awk -F'\\t' 'NR==FNR { n[$1]++; p[$1, n[$1]] = $2 + 0; next } ",
                "{ c = $1; if (!(c in n)) next; if (!(c in i)) i[c] = 1; s = $2 + 0; e = $3 + 0; ",
                "while (i[c] <= n[c] && p[c, i[c]] <= s) i[c]++; ",
                "if (i[c] <= n[c] && p[c, i[c]] <= e) print }' ", shQuote(qf), " ", shQuote(path))
  x <- fread(cmd = awk, sep = "\t", header = FALSE, col.names = names(empty),
             colClasses = c("character", "integer", "integer", "integer", "character"))
  if (!nrow(x)) empty else x
}

#' Known germline sites of a cohort's genomes (germline_sites.tsv.gz: genome,
#' chrom, pos, alt, gt), read without loading the table: for DO it holds
#' every founder SNP of 188 heterozygous genomes. Returns list(
#'   het   = het rows at up to max_het het positions (a seeded subsample,
#'           the same positions het_fit_positions() picks from the whole table),
#'           for the germline-het model fit;
#'   calls = genome, chrom, pos of rows at the given genome x position keys
#'           (the candidate calls), for the known-germline flag).
read_germline_sites <- function(path, call_keys = NULL, max_het = HET_TEST_DEFAULTS$max_fit_positions,
                                seed = 1L, tmpdir = tempdir()) {
  cols <- c("genome", "chrom", "pos", "alt", "gt")
  empty <- data.table(genome = character(), chrom = character(), pos = integer(), alt = character(), gt = character())
  out <- list(het = empty, calls = empty[, .(genome, chrom, pos)])
  if (!length(path) || !file.exists(path) || file.size(path) == 0) return(out)
  src <- paste("gzip -cdf", shQuote(path))
  # pass 1: het positions in first-seen order (as unique() on the table)
  hp <- fread(cmd = paste0(src, " | awk -F'\\t' 'NR > 1 && $5 == \"het\" && !s[$2 FS $3]++ { print $2 FS $3 }'"),
              sep = "\t", header = FALSE, col.names = c("chrom", "pos"),
              colClasses = c("character", "integer"))
  if (nrow(hp)) hp <- het_fit_positions(hp[, .(chrom, pos, gt = "het")], max_het, seed)
  keys <- rbind(if (nrow(hp)) data.table(tag = "H", a = hp$chrom, b = as.character(hp$pos), c = ""),
                if (!is.null(call_keys) && nrow(call_keys))
                  unique(data.table(tag = "C", a = as.character(call_keys$genome), b = as.character(call_keys$chrom),
                                    c = as.character(call_keys$pos))))
  if (is.null(keys) || !nrow(keys)) return(out)
  kf <- tempfile("germk", tmpdir = tmpdir)
  fwrite(keys, kf, sep = "\t", col.names = FALSE)
  on.exit(unlink(kf))
  # pass 2: keep het rows at the chosen positions (tag H) and rows at the
  # calls' genome x position (tag C)
  awk <- paste0("awk -F'\\t' 'BEGIN { OFS = FS } NR == FNR { if ($1 == \"H\") h[$2 FS $3] = 1; ",
                "else c[$2 FS $3 FS $4] = 1; next } FNR == 1 { next } ",
                "{ if ($5 == \"het\" && (($2 FS $3) in h)) print \"H\", $0; ",
                "if (($1 FS $2 FS $3) in c) print \"C\", $0 }' ", shQuote(kf), " -")
  x <- fread(cmd = paste(src, "|", awk), sep = "\t", header = FALSE, col.names = c("tag", cols),
             colClasses = c("character", "character", "character", "integer", "character", "character"))
  if (!nrow(x)) return(out)
  list(het = x[tag == "H", ..cols], calls = unique(x[tag == "C", .(genome, chrom, pos)]))
}

#' Number of OTHER animals of the cohort covered at each site, from the
#' cohort coverage BED (chrom start end n animal_list).
covered_others <- function(chrom, pos, animal, coverage) {
  n <- rep(0L, length(pos))
  if (is.null(coverage) || !nrow(coverage) || !length(pos)) return(n)
  q <- data.table(i = seq_along(pos), chrom = chrom, s = as.integer(pos), e = as.integer(pos), animal = animal)
  cv <- copy(coverage)[, `:=`(s = as.integer(start) + 1L, e = as.integer(end))]
  setkey(cv, chrom, s, e)
  o <- foverlaps(q, cv, by.x = c("chrom", "s", "e"), by.y = c("chrom", "s", "e"), nomatch = NULL)
  if (nrow(o)) {
    o[, others := mapply(function(lst, a) sum(strsplit(lst, ",", fixed = TRUE)[[1]] != a), names, animal)]
    n[o$i] <- as.integer(o$others)
  }
  n
}

#' SBS96 class, e.g. "A[C>T]G", pyrimidine-centred on the reference strand.
sbs96_class <- function(context, ref, alt) {
  ok <- !is.na(context) & nchar(context) == 3 & !grepl("N", context)
  ctx0 <- ifelse(ok, context, "NNN")
  flip <- ref %chin% c("A", "G")
  ctx <- ifelse(flip, revcomp(ctx0), ctx0)
  r <- ifelse(flip, COMP[ref], ref); a <- ifelse(flip, COMP[alt], alt)
  ifelse(ok, paste0(substr(ctx, 1, 1), "[", r, ">", a, "]", substr(ctx, 3, 3)), NA_character_)
}

read_bed <- function(path, ncol = 3) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)
  b <- fread(path, header = FALSE, sep = "\t", colClasses = list(character = 1))
  setnames(b, 1:3, c("chrom", "start", "end"))
  if (ncol >= 6 && ncol(b) >= 6) setnames(b, 4:6, c("name", "score", "strand"))
  b
}

read_genes <- function(path) {
  if (!file.exists(path) || file.size(path) == 0) return(NULL)
  fread(path, header = FALSE, sep = "\t", colClasses = list(character = c(1, 4:7)),
        col.names = c("chrom", "start", "end", "gene_id", "gene_name", "strand", "biotype"))
}

# ---------------------------------------------------------------------------
# Primary call set (primary_set: in config.yaml)
# ---------------------------------------------------------------------------
#' The calls the analyses use by default: a caller set, outside the editing
#' class (A-to-I), minus calls carrying any flag in `exclude`. Decided Dec
#' 2026: Mutect2 calls (whether or not Shearwater also made them) without
#' APOBEC1-like or known C>U sites, since requiring both callers left 0-3
#' calls per liver library. Dec 16 2026 (liver pilot QC): the whole C-to-U
#' class (c2u_class, transcribed C>T) is excluded too, as A>G is, because
#' APOBEC1 C>U editing outside WCW contexts inflated male CAST burden and
#' made the strain and sex contrasts; transcribed G>A stays in as the
#' edit-free estimate of C:G>T:A. Dec 24 2026 (all-tissue QC): sense A>T
#' is excluded as well (exclude_tx: an RNA-strand artefact, A>T 76 vs T>A 17
#' in the clean libraries), and calls below min_vaf 0.07 leave the primary
#' set (an excess of sense G>A at GC sat below that VAF). Both were chosen
#' on GxDiet data. Dec 28 2026: calls whose alt continues a run of at least
#' homopolymer_run identical bases (alt_run) leave the primary set too, as
#' likely artefacts. min_site_tissues (1 = off): a primary call's site must be
#' callable in at least that many tissues of the animal, so that an inherited
#' or early variant would have been seen in another tissue (CC, Jan 2 2027).
#' Calls outside the primary set stay in the calls table.
PRIMARY_DEFAULT <- list(caller = "mutect2", exclude = c("c2u_class", "apobec1_like", "known_c2u"),
                        exclude_tx = "A>T", min_vaf = 0.07, homopolymer_run = 5L, min_site_tissues = 1L)
TX_CLASSES <- c("A>C", "A>G", "A>T", "C>A", "C>G", "C>T", "G>A", "G>C", "G>T", "T>A", "T>C", "T>G")
PRIMARY_CALLERS <- c("mutect2", "both", "either", "shearwater")
PRIMARY_FLAGS <- c("c2u_class", "apobec1_like", "apobec1_wcw", "apobec_tcw", "known_c2u")

primary_cfg <- function(x = NULL) {
  cfg <- PRIMARY_DEFAULT
  if (!is.null(x$caller)) cfg$caller <- x$caller
  if (!is.null(x$exclude)) cfg$exclude <- as.character(unlist(x$exclude))
  # an empty list or 0 in the config switches these three off
  if ("exclude_tx" %in% names(x)) cfg$exclude_tx <- as.character(unlist(x$exclude_tx))
  if ("min_vaf" %in% names(x)) cfg$min_vaf <- if (is.null(x$min_vaf)) 0 else as.numeric(x$min_vaf)
  if ("homopolymer_run" %in% names(x)) cfg$homopolymer_run <- if (is.null(x$homopolymer_run)) 0L else as.integer(x$homopolymer_run)
  if (length(cfg$homopolymer_run) != 1 || !cfg$homopolymer_run %in% 0:10)
    stop("primary_set.homopolymer_run must be a whole number from 0 (off) to 10")
  if ("min_site_tissues" %in% names(x)) cfg$min_site_tissues <- if (is.null(x$min_site_tissues)) 1L else as.numeric(x$min_site_tissues)
  if (length(cfg$min_site_tissues) != 1 || is.na(cfg$min_site_tissues) || cfg$min_site_tissues < 1 ||
      cfg$min_site_tissues != round(cfg$min_site_tissues))
    stop("primary_set.min_site_tissues must be a whole number, 1 (off) or more")
  cfg$min_site_tissues <- as.integer(cfg$min_site_tissues)
  bad <- setdiff(cfg$exclude_tx, TX_CLASSES)
  if (length(bad)) stop(sprintf("primary_set.exclude_tx: not a substitution class: %s", paste(bad, collapse = ", ")))
  if (length(cfg$min_vaf) != 1 || is.na(cfg$min_vaf) || cfg$min_vaf < 0 || cfg$min_vaf >= 1)
    stop("primary_set.min_vaf must be one number in [0, 1)")
  if (!cfg$caller %in% PRIMARY_CALLERS)
    stop(sprintf("primary_set.caller must be one of %s, not %s", paste(PRIMARY_CALLERS, collapse = ", "), cfg$caller))
  bad <- setdiff(cfg$exclude, PRIMARY_FLAGS)
  if (length(bad)) stop(sprintf("primary_set.exclude: unknown flag(s) %s", paste(bad, collapse = ", ")))
  cfg
}

#' A short label of the primary set, written into burden tables.
primary_label <- function(cfg) {
  paste(c(cfg$caller, "-editing_class", if (length(cfg$exclude)) paste0("-", cfg$exclude),
          if (length(cfg$exclude_tx)) paste0("-tx:", cfg$exclude_tx),
          if (isTRUE(cfg$min_vaf > 0)) sprintf("vaf>=%s", format(cfg$min_vaf)),
          if (cfg$homopolymer_run > 0) sprintf("alt_run<%d", cfg$homopolymer_run),
          if (cfg$min_site_tissues > 1) sprintf("site_tissues>=%d", cfg$min_site_tissues)), collapse = ";")
}

#' Six-class label of a transcribed-strand class ("G>A" -> "C>T").
tx_to_class6 <- function(cls) collapsed_class(substr(cls, 1, 1), substr(cls, 3, 3))

#' TRUE for calls of an excluded transcribed-strand class: that class on a
#' known strand, or its six-class pair when the strand is unknown (as for
#' the editing and C-to-U classes, a call that might be the excluded
#' orientation is left out).
tx_excluded <- function(dt, classes) {
  if (!length(classes) || !all(c("class_tx", "class6", "strand") %in% names(dt))) return(rep(FALSE, nrow(dt)))
  (dt$strand != "." & dt$class_tx %chin% classes) | (dt$strand == "." & dt$class6 %chin% tx_to_class6(classes))
}

#' TRUE for calls in a caller set. `caller` is the per-call label
#' (both | mutect2 | shearwater), so the mutect2 set is every call Mutect2
#' made, including those Shearwater also made.
caller_set <- function(caller, set) {
  switch(set,
         both = caller %chin% "both",
         mutect2 = caller %chin% c("both", "mutect2"),
         shearwater = caller %chin% c("both", "shearwater"),
         either = caller %chin% c("both", "mutect2", "shearwater"),
         stop(sprintf("unknown caller set %s", set)))
}

#' TRUE for calls in the primary set, ignoring `pass`: in the caller set,
#' outside the editing class, and carrying none of the excluded flags.
primary_mask <- function(dt, cfg = PRIMARY_DEFAULT) {
  if (!nrow(dt)) return(logical())
  keep <- caller_set(dt$caller, cfg$caller) & !(dt$editing_class %in% TRUE)
  for (f in cfg$exclude) if (f %in% names(dt)) keep <- keep & !(dt[[f]] %in% TRUE)
  keep <- keep & !tx_excluded(dt, cfg$exclude_tx)
  if (isTRUE(cfg$min_vaf > 0) && "vaf" %in% names(dt)) keep <- keep & !is.na(dt$vaf) & dt$vaf >= cfg$min_vaf
  if (isTRUE(cfg$homopolymer_run > 0) && "alt_run" %in% names(dt)) keep <- keep & !(dt$alt_run >= cfg$homopolymer_run)
  if (isTRUE(cfg$min_site_tissues > 1)) {
    if (!"n_tissues_callable" %in% names(dt)) stop("primary_set.min_site_tissues needs the column n_tissues_callable")
    keep <- keep & !is.na(dt$n_tissues_callable) & dt$n_tissues_callable >= cfg$min_site_tissues
  }
  keep
}

#' Which transcript-strand orientations of each six-class substitution the
#' primary set counts. A class is one-strand when one orientation is taken
#' out: sense A>G (editing, strand_aware policy), sense C>T (c2u_class) or
#' any class in primary_set.exclude_tx. Returns class6, tx (the two
#' orientations), kept, and strands (orientations kept, 0-2).
strand_classes <- function(cfg = PRIMARY_DEFAULT, ag_policy = "strand_aware") {
  out <- data.table(tx = TX_CLASSES)[, class6 := tx_to_class6(tx)]
  gone <- c(if (identical(ag_policy, "strand_aware")) "A>G" else c("A>G", "T>C"),
            if ("c2u_class" %in% cfg$exclude) "C>T", cfg$exclude_tx)
  out[, kept := !tx %chin% gone]
  out[, strands := sum(kept), by = class6]
  setorder(out, class6, tx)
  out[]
}

#' Per-sample rate of each six-class substitution in the primary set, on
#' the bases where it can be seen. A two-strand class is counted at every
#' callable base of its reference pair (C and G for C>A). A one-strand class
#' (see strand_classes) is counted only on calls with a known strand, over
#' the callable sense bases of the kept orientation (sense G for sense G>A).
#' `share` is the class's part of the summed rates: a spectrum in which
#' one-strand classes are not halved. It assumes both strands mutate alike;
#' transcription-coupled repair makes that approximate.
#' callable: sample, callable_A..callable_T; strand_trinuc: sample, context
#' (sense-strand trinucleotide), callable.
strand_rate_table <- function(calls, callable, strand_trinuc, primary = NULL, ag_policy = "strand_aware") {
  pcfg <- primary_cfg(primary)
  sc <- strand_classes(pcfg, ag_policy)
  st <- strand_trinuc[context != "unknown", .(opp = sum(as.numeric(callable))),
                      by = .(sample, base = substr(context, 2, 2))]
  both <- melt(callable[, .(sample, A = as.numeric(callable_A), C = as.numeric(callable_C),
                            G = as.numeric(callable_G), T = as.numeric(callable_T))],
               id.vars = "sample", variable.name = "base", value.name = "opp", variable.factor = FALSE)
  pc <- if (nrow(calls)) calls[pass == TRUE] else calls
  if (nrow(pc)) pc <- pc[primary_mask(pc, pcfg)]
  rbindlist(lapply(unique(callable$sample), function(smp) {
    z <- if (nrow(pc)) pc[sample == smp] else pc
    rbindlist(lapply(unique(sc$class6), function(c6) {
      k <- sc[class6 == c6]
      nk <- k$strands[1]
      if (nk == 2L) {
        n <- if (nrow(z)) sum(z$class6 == c6) else 0L
        opp <- both[sample == smp & base %chin% substr(k$tx, 1, 1), sum(opp)]
      } else if (nk == 1L) {
        tx <- k[kept == TRUE, tx]
        n <- if (nrow(z)) sum(z$class_tx == tx & z$strand != ".") else 0L
        opp <- st[sample == smp & base == substr(tx, 1, 1), sum(opp)]
      } else {
        n <- 0L; opp <- 0
      }
      data.table(sample = smp, class6 = c6, strands_counted = nk,
                 counted = paste(k[kept == TRUE, tx], collapse = ","), n = as.integer(n), opportunity = opp)
    }))
  }))[, rate := fifelse(opportunity > 0, n / opportunity, NA_real_)
     ][, share := if (isTRUE(sum(rate, na.rm = TRUE) > 0)) rate / sum(rate, na.rm = TRUE) else NA_real_, by = sample][]
}

#' Calls of a named set for downstream analyses: "primary", or a caller set
#' (both | mutect2 | shearwater | either) outside the editing class.
call_set_mask <- function(dt, set, cfg = PRIMARY_DEFAULT) {
  if (!nrow(dt)) return(logical())
  if (identical(set, "primary")) primary_mask(dt, cfg) else
    caller_set(dt$caller, set) & !(dt$editing_class %in% TRUE)
}

#' Share of callable base-alleles that the foreign_alleles filters block, from
#' the sampled bases of foreign_alleles.py. The alleles are weighted equally:
#' callable bases count the three possible changes of a base alike.
foreign_blocked_share <- function(opp) {
  if (!nrow(opp) || !sum(opp$n)) 0 else sum(opp$n_any) / sum(opp$n)
}

#' Length of the run of the alt base that touches a call: the longer of the two
#' sides, up to 10 (flank = the call and 10 bases on each side, as written by
#' read_support.py). 0 without a full flank.
homopolymer_extension <- function(flank, alt) {
  side <- function(x, a) {  # leading bases of x equal to a
    n <- integer(length(x)); on <- rep(TRUE, length(x))
    for (i in 1:10) { on <- on & substr(x, i, i) == a; n <- n + on }
    n
  }
  ok <- !is.na(flank) & nchar(flank) == 21L
  out <- integer(length(flank))
  f <- toupper(flank[ok])
  left <- vapply(strsplit(substr(f, 1, 10), ""), function(b) paste(rev(b), collapse = ""), "")
  out[ok] <- as.integer(pmax(side(left, alt[ok]), side(substr(f, 12, 21), alt[ok])))
  out
}

#' Callable bases without the share blocked by foreign_alleles. Every callable
#' column shrinks by the same factor; callable_bp_all_alleles keeps the count
#' before. Calls left out by primary_set.homopolymer_run still pass, so that
#' share only leaves callable_bp_primary, the denominator of the primary rates.
shrink_callable <- function(callable, share, homopolymer_share = 0) {
  callable <- copy(callable)
  callable[, `:=`(callable_bp_all_alleles = callable_bp, foreign_blocked_share = share)]
  cols <- grep("^(ibd_)?callable_[ACGT]$|^callable_bp$|^ibd_(callable_bp|[ACGT])$", names(callable), value = TRUE)
  callable[, (cols) := lapply(.SD, function(x) x * (1 - share)), .SDcols = cols]
  callable[, `:=`(homopolymer_blocked_share = homopolymer_share, callable_bp_primary = callable_bp * (1 - homopolymer_share))]
  callable[]
}

#' primary_set.min_site_tissues: one sample per tissue and animal counts once.
#' site_tissue_counts(): number of the animal's tissues whose own callable BED
#' holds each call, the call's sample included. Excluded libraries are no
#' evidence for other samples; their own calls count themselves.
site_tissue_counts <- function(calls, callable_beds, samples, excluded = character()) {
  n <- rep(0L, nrow(calls))
  if (!nrow(calls)) return(n)
  at <- unique(samples[, .(sample, animal, tissue)])
  for (s in unique(calls$sample)) {
    i <- which(calls$sample == s)
    me <- at[sample == s]
    oth <- at[animal == me$animal[1] & tissue != me$tissue[1] & !sample %chin% excluded]
    k <- as.integer(in_bed(calls$chrom[i], calls$pos[i], callable_beds[[s]]))
    for (t in unique(oth$tissue)) {
      hit <- rep(FALSE, length(i))
      for (o in oth[tissue == t, sample]) hit <- hit | in_bed(calls$chrom[i], calls$pos[i], callable_beds[[o]])
      k <- k + hit
    }
    n[i] <- k
  }
  n
}

#' Share of each sample's callable bases that are callable in at least k
#' tissues of its animal: the same rule as site_tissue_counts(), for the
#' denominator. 0 for a sample without callable bases.
site_tissue_share <- function(callable_beds, samples, k, excluded = character()) {
  at <- unique(samples[sample %chin% names(callable_beds), .(sample, animal, tissue)])
  if (k <= 1) return(at[, .(sample, share = 1)])
  ev1 <- function(b, w, tag) {
    if (is.null(b) || !nrow(b)) return(NULL)
    rbind(data.table(chrom = as.character(b$chrom), x = as.numeric(b$start), d = w, tag = tag),
          data.table(chrom = as.character(b$chrom), x = as.numeric(b$end), d = -w, tag = tag))
  }
  rbindlist(lapply(at$sample, function(s) {
    me <- at[sample == s]
    oth <- at[animal == me$animal & tissue != me$tissue & !sample %chin% excluded]
    own <- callable_beds[[s]]
    total <- if (is.null(own)) 0 else sum(as.numeric(own$end - own$start))
    if (!total || uniqueN(oth$tissue) + 1L < k) return(data.table(sample = s, share = 0))
    tis <- paste0("t:", unique(oth$tissue))
    ev <- rbindlist(c(list(ev1(own, 1L, "own ")), lapply(seq_len(nrow(oth)), function(j)
      ev1(callable_beds[[oth$sample[j]]], 1L, paste0("t:", oth$tissue[j])))))
    ev <- ev[, .(d = sum(d)), by = .(chrom, x, tag)]
    # coverage per tag between consecutive breakpoints
    w <- dcast(ev, chrom + x ~ tag, value.var = "d", fill = 0L)
    setorder(w, chrom, x)
    tags <- setdiff(names(w), c("chrom", "x"))
    w[, (tags) := lapply(.SD, cumsum), by = chrom, .SDcols = tags]
    len <- w[, .(len = shift(x, type = "lead") - x), by = chrom]$len
    nt <- rowSums(as.matrix(w[, intersect(tis, tags), with = FALSE]) > 0)
    # outside w[...]: a tissue name is a column there and could mask a variable
    keep <- w[["own "]] > 0 & nt + 1L >= k & !is.na(len)
    data.table(sample = s, share = sum(len[keep]) / total)
  }))
}

#' Callable bases of the primary set under primary_set.min_site_tissues.
#' callable_bp_primary shrinks; callable_bp_primary_any_tissue keeps it as it
#' was, for the same set without the rule (n_primary_any_tissue).
restrict_primary_callable <- function(callable, share) {
  callable <- copy(callable)
  callable[, callable_bp_primary_any_tissue := callable_bp_primary]
  callable[, site_tissue_share := share$share[match(sample, share$sample)]]
  callable[is.na(site_tissue_share), site_tissue_share := 0]
  callable[, callable_bp_primary := callable_bp_primary * site_tissue_share]
  callable[]
}

#' Scale per-context opportunities by each sample's share (approximation: the
#' kept bases are taken to have the sample's own base composition).
scale_opportunity <- function(x, callable, cols = "callable") {
  if (!"site_tissue_share" %in% names(callable)) return(x)
  x <- copy(x)
  f <- callable$site_tissue_share[match(x$sample, callable$sample)]
  f[is.na(f)] <- 0
  x[, (cols) := lapply(.SD, function(v) as.numeric(v) * f), .SDcols = cols]
  x[]
}

# ---------------------------------------------------------------------------
# Final filter table
# ---------------------------------------------------------------------------
#' Join both callers' candidates with counts, read support and annotations,
#' and set one logical column per filter. `pass` is TRUE when no filter fires.
build_calls <- function(mutect, sw, counts, rec, support, samples, mode_cfg, p,
                        genes = NULL, editing = NULL, repeats = NULL, exclude = NULL,
                        ibd = NULL, callable_beds = NULL, utr3 = NULL, germline = NULL,
                        c2u = NULL, coverage = NULL, het_fit = NULL, foreign = NULL) {
  key <- c("sample", "chrom", "pos", "ref", "alt")
  m <- unique(mutect[, ..key])[, mutect := TRUE]
  s <- sw[call == TRUE, c(key, "q"), with = FALSE][, shearwater := TRUE]
  setnames(s, "q", "sw_q")
  calls <- merge(m, s, by = key, all = TRUE)
  if (!nrow(calls)) return(calls)
  calls[is.na(mutect), mutect := FALSE]
  calls[is.na(shearwater), shearwater := FALSE]

  smp <- samples[, .(sample, animal, line, tissue)]
  calls <- merge(calls, smp, by = "sample", all.x = TRUE)

  # pileup counts for the called sample
  cnt <- counts[, .(sample, chrom, pos, ref, alt, depth, alt_n)]
  calls <- merge(calls, cnt, by = key, all.x = TRUE)
  calls[, vaf := fifelse(depth > 0, alt_n / depth, NA_real_)]

  # recurrence across animals of the cohort
  calls <- merge(calls, rec[, .(chrom, pos, ref, alt, n_animals_alt, animals_alt)],
                 by = c("chrom", "pos", "ref", "alt"), all.x = TRUE)
  calls[is.na(n_animals_alt), n_animals_alt := 0L]

  # cross-tissue: alt reads in another sample of the same animal
  ca <- merge(counts[alt_n >= p$cross_min_alt, .(sample, chrom, pos, ref, alt)],
              smp[, .(sample, animal)], by = "sample")
  setnames(ca, "sample", "other_sample")
  xt <- merge(calls[, c(key, "animal"), with = FALSE], ca,
              by = c("chrom", "pos", "ref", "alt", "animal"), allow.cartesian = TRUE)
  xt <- xt[other_sample != sample, .(other_tissues_alt = .N), by = key]
  calls <- merge(calls, xt, by = key, all.x = TRUE)
  calls[is.na(other_tissues_alt), other_tissues_alt := 0L]

  # masked read support
  sup_cols <- intersect(c("sample", "chrom", "pos", "ref", "alt", "depth", "alt_f", "alt_r",
                          "alt_masked_out", "alt_median_dist", "alt_tx_plus", "alt_tx_minus",
                          "context", "flank"), names(support))
  sup <- support[, ..sup_cols]
  setnames(sup, "depth", "sup_depth")
  if (!"flank" %in% names(sup)) sup[, flank := NA_character_]
  calls <- merge(calls, sup, by = key, all.x = TRUE)

  # line size (bxd / cc lines with a single animal)
  per_line <- samples[, .(line_animals = uniqueN(animal)), by = line]
  calls <- merge(calls, per_line, by = "line", all.x = TRUE)

  # annotation. Transcript strand: from the alt-supporting fragments when the
  # library is stranded and >= 90% of >= 3 fragments agree, else from genes.
  calls[, gene_strand := gene_strand(chrom, pos, genes)]
  if (!"alt_tx_plus" %in% names(calls)) calls[, `:=`(alt_tx_plus = NA_integer_, alt_tx_minus = NA_integer_)]
  calls[, `:=`(alt_tx_plus = suppressWarnings(as.integer(alt_tx_plus)),
               alt_tx_minus = suppressWarnings(as.integer(alt_tx_minus)))]
  calls[, lib_n := fifelse(is.na(alt_tx_plus), 0L, alt_tx_plus + alt_tx_minus)]
  calls[, lib_strand := fifelse(lib_n >= 3L & alt_tx_plus >= 0.9 * lib_n, "+",
                        fifelse(lib_n >= 3L & alt_tx_minus >= 0.9 * lib_n, "-", NA_character_))]
  calls[, strand := fifelse(!is.na(lib_strand), lib_strand, gene_strand)]
  calls[, strand_source := fifelse(!is.na(lib_strand), "library",
                           fifelse(gene_strand != ".", "gene", "unknown"))]
  calls[, class_tx := tx_class(ref, alt, strand)]
  calls[, class6 := collapsed_class(ref, alt)]
  calls[, known_editing := in_bed(chrom, pos, editing)]
  calls[, in_repeat := in_bed(chrom, pos, repeats)]
  calls[, excluded_region := in_bed(chrom, pos, exclude)]
  calls[, in_ibd_set := if (is.null(ibd)) FALSE else in_bed(chrom, pos, ibd)]
  # ADAR editing is A>I on the RNA, so it can only appear as A>G on the
  # transcribed strand. strand_aware: sense-strand A>G (and A:T>G:C sites of
  # unknown strand) are the editing-confounded class; sense-strand T>C (the
  # same genomic class in antisense orientation) is kept as the edit-free
  # estimate. all_AT_GC: every A:T>G:C call is put in the class.
  ag <- if (is.null(p$ag_policy)) "strand_aware" else p$ag_policy
  if (ag == "all_AT_GC") {
    calls[, editing_class := class6 == "T>C"]
  } else {
    calls[, editing_class := class_tx == "A>G" | (strand == "." & class6 == "T>C")]
  }
  # C-to-U (APOBEC) editing is C>U on the RNA, so it can only appear as C>T
  # on the transcribed strand: sense C>T (and C:G>T:A sites of unknown
  # strand) are the C-to-U class; sense G>A (the same genomic class in
  # antisense orientation) is the edit-free estimate, as for A>G / T>C
  calls[, c2u_class := class_tx == "C>T" | (strand == "." & class6 == "C>T")]
  calls[, apobec_tcw := !is.na(context) & apobec_context(context, strand, class_tx)]
  calls[, apobec1_wcw := !is.na(context) & apobec1_context(context, strand, class_tx)]
  calls[, in_utr3 := in_bed_stranded(chrom, pos, strand, utr3)]
  calls[, apobec1_mooring := apobec1_mooring(flank, strand, class_tx)]
  # APOBEC1-like: WCW, plus a 3' UTR position or a mooring-like A/U-rich flank
  calls[, apobec1_like := apobec1_wcw & (in_utr3 | apobec1_mooring)]
  calls[, known_c2u := in_bed(chrom, pos, c2u)]
  calls[, n_other_animals_covered := covered_others(chrom, pos, animal, coverage)]
  calls[, sbs96 := sbs96_class(context, ref, alt)]
  # germline variants known for this animal or line (GBRS / BXD haplotypes)
  calls[, known_germline := FALSE]
  if (!is.null(germline) && nrow(germline) && "genome" %in% names(samples)) {
    calls[, genome := samples$genome[match(sample, samples$sample)]]
    g <- unique(germline[, .(genome, chrom, pos = as.integer(pos))])
    calls[g, known_germline := TRUE, on = .(genome, chrom, pos)]
    calls[, genome := NULL]
  }
  # alt allele is germline in another strain (foreign_alleles:), so the reads
  # may be that strain's RNA: strains of the founder catalogue that carry it,
  # and other inbred lines of this run that carry it ("" = none)
  calls[, `:=`(founder_snp = "", other_strain_germline = "")]
  if (!is.null(foreign) && nrow(foreign))
    calls[foreign, `:=`(founder_snp = fcoalesce(i.founder_snp, ""),
                        other_strain_germline = fcoalesce(i.other_strain_germline, "")),
          on = .(chrom, pos, ref, alt)]
  # membership in the sample's own final callable BED (numerator = denominator)
  calls[, in_callable := FALSE]
  if (!is.null(callable_beds)) {
    for (s in unique(calls$sample)) {
      b <- callable_beds[[s]]
      if (!is.null(b)) calls[sample == s, in_callable := in_bed(chrom, pos, b)]
    }
  } else {
    calls[, in_callable := !is.na(depth) & depth >= p$min_depth]
  }

  # germline-het test: p_het is always reported; filters.germline_vaf_test
  # decides whether the cap (f_high_vaf), the test (f_het_like) or both apply
  vtest <- if (!is.null(mode_cfg$germline_vaf_test)) mode_cfg$germline_vaf_test else
    if (!is.null(p$germline_vaf_test)) p$germline_vaf_test else "cap"
  hcfg <- het_cfg(p$het_test)
  if (is.null(het_fit)) het_fit <- het_fit_table(het_site_counts(counts[0], samples, NULL),
                                                 unique(samples$tissue), hcfg)
  calls[, p_het := het_pvalue(alt_n, depth, tissue, het_fit)]
  # single-end stranded library: no two-strand test (p$one_strand = samples)
  calls[, one_strand_lib := sample %chin% as.character(p$one_strand)]
  # filters (TRUE = fails)
  max_vaf <- mode_cfg$max_vaf
  calls[, `:=`(
    f_no_pileup = is.na(depth),
    f_not_callable = !in_callable | is.na(depth) | depth < p$min_depth,
    f_known_germline = known_germline,
    # panel of normals could not see the site: too few other animals covered
    f_pon_uncovered = if (is.null(coverage) || is.null(p$min_covered_animals)) FALSE else
      n_other_animals_covered < p$min_covered_animals,
    f_recurrent = n_animals_alt >= mode_cfg$pon_min_animals,
    f_cross_tissue = other_tissues_alt > 0,
    f_high_vaf = if (vtest %in% c("cap", "both")) germline_vaf_fail(vaf, p_het, "cap", max_vaf) else FALSE,
    f_het_like = if (vtest %in% c("betabinom", "both"))
      germline_vaf_fail(vaf, p_het, "betabinom", alpha = hcfg$alpha) else FALSE,
    f_low_support = is.na(alt_f) | (alt_f + alt_r) < p$min_alt,
    # not applied in one-strand libraries (single-end stranded): there every
    # read of a transcript has the same orientation (one_strand_libraries())
    f_strand = !one_strand_lib & (is.na(alt_f) | alt_f < p$min_alt_strand | alt_r < p$min_alt_strand),
    f_known_editing = known_editing,
    f_founder_snp = founder_snp != "",
    f_other_strain_germline = other_strain_germline != "",
    f_excluded_region = excluded_region,
    f_apobec = if (isTRUE(p$apobec_flag_only)) FALSE else apobec_tcw
  )]
  fcols <- grep("^f_", names(calls), value = TRUE)
  calls[, pass := !Reduce(`|`, .SD), .SDcols = fcols]
  calls[, filters := apply(.SD, 1, function(r) {
    f <- sub("^f_", "", fcols[r]); if (length(f)) paste(f, collapse = ";") else "PASS"
  }), .SDcols = fcols]
  calls[, line_singleton := !is.na(line_animals) & line_animals < 2]
  if (!is.null(p$mosaic) && isTRUE(p$mosaic$enabled)) {
    # excluded libraries (exclude_samples:) neither carry mosaics nor count
    # as evidence in the animal's other tissues
    ex <- as.character(p$excluded)
    calls <- mosaic_annotate(calls, counts[!sample %chin% ex], samples[!sample %chin% ex], p$mosaic, p$min_depth,
                             het_fit = het_fit, test = vtest, alpha = hcfg$alpha)
    calls[sample %chin% ex, mosaic_class := "excluded_library"]
    other <- setdiff(fcols, c("f_cross_tissue", "f_high_vaf", "f_het_like"))
    calls[, mosaic_pass := mosaic_class == "early_embryonic_mosaic" & !Reduce(`|`, .SD), .SDcols = other]
  }
  calls[, caller := fifelse(mutect & shearwater, "both", fifelse(mutect, "mutect2", "shearwater"))]
  calls[, in_ibd_set := in_ibd_set & in_callable]
  # run of the alt base that the call continues: a likely artefact, flagged
  # here and left out of the primary set, but not a filter
  calls[, alt_run := homopolymer_extension(flank, alt)]
  max_run <- primary_cfg(p$primary)$homopolymer_run
  calls[, homopolymer_run := max_run > 0 & alt_run >= max_run]
  # tissues of the animal in which the site is callable (only if the rule is on)
  calls[, n_tissues_callable := NA_integer_]
  if (primary_cfg(p$primary)$min_site_tissues > 1) {
    if (is.null(callable_beds)) stop("primary_set.min_site_tissues needs the callable BEDs")
    calls[, n_tissues_callable := site_tissue_counts(calls, callable_beds, samples, as.character(p$excluded))]
  }
  # primary set: primary_eligible ignores the filters (used for mosaics),
  # primary = PASS and eligible (the default call set of every analysis)
  calls[, primary_eligible := primary_mask(calls, primary_cfg(p$primary))]
  calls[, primary := pass & primary_eligible]
  setcolorder(calls, c(key, "animal", "line", "tissue", "caller", "pass", "primary", "filters", "class_tx",
                       "class6", "sbs96", "editing_class", "c2u_class", "apobec_tcw", "apobec1_wcw", "apobec1_like",
                       "apobec1_mooring", "in_utr3", "known_c2u", "homopolymer_run", "alt_run", "strand", "strand_source", "vaf",
                       "p_het", "depth", "alt_n", "n_animals_alt", "n_other_animals_covered"))
  setorder(calls, sample, chrom, pos)
  calls[]
}

# ---------------------------------------------------------------------------
# Early embryonic mosaic variants (animals with several tissues)
# ---------------------------------------------------------------------------
GERM_LAYERS_DEFAULT <- c(hypothalamus = "ectoderm", dvc = "ectoderm", brain = "ectoderm",
                         hippocampus = "ectoderm", striatum = "ectoderm", cortex = "ectoderm",
                         retina = "ectoderm", skin = "ectoderm",
                         heart = "mesoderm", muscle = "mesoderm", kidney = "mesoderm",
                         adipose = "mesoderm", fat = "mesoderm", testis = "mesoderm",
                         ovary = "mesoderm", gonad = "mesoderm", spleen = "mesoderm", blood = "mesoderm",
                         liver = "endoderm", islet = "endoderm", pancreas = "endoderm",
                         intestine = "endoderm", colon = "endoderm", lung = "endoderm")

#' Germ layer of each tissue: the first key of `map` found in the lower-cased
#' tissue name (so "skeletal_muscle" -> muscle -> mesoderm), else "unknown".
germ_layer <- function(tissue, map = GERM_LAYERS_DEFAULT) {
  tl <- tolower(tissue)
  vapply(tl, function(x) {
    hit <- names(map)[vapply(names(map), function(k) grepl(k, x, fixed = TRUE), TRUE)]
    if (length(hit)) unname(map[[hit[1]]]) else "unknown"
  }, "", USE.NAMES = FALSE)
}

#' Cross-tissue view of each call in animals with >= 2 tissues, from the
#' cohort's joint pileup counts: tissues covered (depth >= min_depth) and
#' carrying the alt (>= min_alt reads), per-tissue VAF, germ layers of the
#' carrying tissues, and a class:
#'   tissue_private          alt in one tissue only (the clonal case)
#'   private_germline        VAF in the het range in >= germline_frac of covered tissues
#'   early_embryonic_mosaic  alt in >= min_tissues tissues and below het VAF (see below)
#'   shared_high_vaf         shared, but not below het VAF and not het-like
#'   single_tissue_animal    the animal has one tissue: not assessable
#' "Below het VAF" follows filters.germline_vaf_test. cap: every carrying
#' tissue at VAF <= max_vaf. betabinom: the alt and depth summed over the
#' carrying tissues reject a germline het (mosaic_p_het < alpha), using the
#' lowest mu and highest rho of those tissues' het models. A single beta-
#' binomial draw for the pooled reads is exact if ASE is the same in every
#' tissue and conservative (wider than the truth) if it varies by tissue, so
#' pooling never makes a het look more mosaic-like than it is. both: both.
mosaic_annotate <- function(calls, counts, samples, m, min_depth, het_fit = NULL,
                            test = "cap", alpha = 0.01) {
  calls[, `:=`(n_tissues_covered = NA_integer_, n_tissues_alt = NA_integer_, tissues_alt = NA_character_,
               tissue_vafs = NA_character_, germ_layers = NA_character_, n_germ_layers = NA_integer_,
               mosaic_p_het = NA_real_, mosaic_class = "single_tissue_animal")]
  if (!nrow(calls)) return(calls)
  layers <- if (length(m$germ_layers)) unlist(m$germ_layers) else GERM_LAYERS_DEFAULT
  at <- unique(samples[, .(sample, animal, tissue)])
  multi <- at[, .(n = uniqueN(tissue)), by = animal][n >= 2, animal]
  if (!length(multi)) return(calls)
  site <- c("animal", "chrom", "pos", "ref", "alt")
  sites <- unique(calls[animal %chin% multi, ..site])
  cc <- merge(counts[, .(sample, chrom, pos, ref, alt, depth, alt_n)], at, by = "sample")
  x <- merge(sites, cc, by = site)
  if (!nrow(x)) return(calls)
  lo <- m$germline_vaf[[1]]; hi <- m$germline_vaf[[2]]
  x[, `:=`(covered = depth >= min_depth, carry = alt_n >= m$min_alt_reads,
           v = fifelse(depth > 0, alt_n / depth, NA_real_), layer = germ_layer(tissue, layers))]
  setorder(x, animal, chrom, pos, tissue)
  s <- x[, .(n_tissues_covered = sum(covered), n_tissues_alt = sum(carry),
             tissues_alt = paste(tissue[carry], collapse = ","),
             tissue_vafs = paste(sprintf("%s:%.3f", tissue, v), collapse = ";"),
             germ_layers = paste(sort(unique(layer[carry])), collapse = "+"),
             n_germ_layers = uniqueN(layer[carry]),
             max_alt_vaf = if (any(carry)) max(v[carry], na.rm = TRUE) else NA_real_,
             germ_frac = if (any(covered)) mean(v[covered] >= lo & v[covered] <= hi) else 0,
             pool_alt = sum(alt_n[carry]), pool_depth = sum(depth[carry]),
             tissues_carry = list(unique(tissue[carry]))),
         by = site]
  if (is.null(het_fit)) het_fit <- het_fit_table(data.table(sample = character(), tissue = character(),
                                                            chrom = character(), pos = integer(),
                                                            alt_n = integer(), depth = integer()),
                                                 unique(samples$tissue), list(alpha = alpha))
  pick <- function(t, col, f, dflt) { v <- het_fit[[col]][het_fit$tissue %in% t]; if (length(v)) f(v) else dflt }
  s[, `:=`(pool_mu = vapply(tissues_carry, pick, 0, col = "mu", f = min, dflt = HET_TEST_DEFAULTS$default_mu),
           pool_rho = vapply(tissues_carry, pick, 0, col = "rho", f = max, dflt = HET_TEST_DEFAULTS$default_rho))]
  s[, mosaic_p_het := fifelse(pool_depth > 0, pbb_lower(pool_alt, pool_depth, pool_mu, pool_rho), NA_real_)]
  below_het <- switch(test,
                      betabinom = !is.na(s$mosaic_p_het) & s$mosaic_p_het < alpha,
                      both = !is.na(s$mosaic_p_het) & s$mosaic_p_het < alpha & s$max_alt_vaf <= m$max_vaf,
                      s$max_alt_vaf <= m$max_vaf)
  s[, below_het := below_het]
  s[, mosaic_class := fifelse(n_tissues_alt < m$min_tissues, "tissue_private",
                      fifelse(n_tissues_covered >= 2 & germ_frac >= m$germline_frac, "private_germline",
                      fifelse(below_het, "early_embryonic_mosaic", "shared_high_vaf")))]
  calls[s, `:=`(n_tissues_covered = i.n_tissues_covered, n_tissues_alt = i.n_tissues_alt,
                tissues_alt = i.tissues_alt, tissue_vafs = i.tissue_vafs, germ_layers = i.germ_layers,
                n_germ_layers = i.n_germ_layers, mosaic_p_het = i.mosaic_p_het,
                mosaic_class = i.mosaic_class), on = site]
  # sites of multi-tissue animals with no pileup rows stay "single_tissue_animal": relabel
  calls[animal %chin% multi & is.na(n_tissues_alt), mosaic_class := "tissue_private"]
  calls[]
}

#' Early embryonic mosaic variants, one row per animal and site, from calls
#' that pass every filter except the cross-tissue one. Caller and VAF are
#' summarised over the tissues in which it was called.
MOSAIC_EMPTY <- data.table(animal = character(), chrom = character(), pos = integer(), ref = character(),
                           alt = character(), line = character(), class_tx = character(),
                           class6 = character(), sbs96 = character(), editing_class = logical(),
                           called_in = character(), callers = character(), n_tissues_alt = integer(),
                           n_tissues_covered = integer(), tissues_alt = character(),
                           tissue_vafs = character(), germ_layers = character(), n_germ_layers = integer(),
                           primary_eligible = logical(), homopolymer_run = logical())
mosaic_table <- function(calls) {
  if (!nrow(calls) || !"mosaic_pass" %in% names(calls)) return(copy(MOSAIC_EMPTY))
  m <- calls[mosaic_pass == TRUE]
  if (!nrow(m)) return(copy(MOSAIC_EMPTY))
  if (!"primary_eligible" %in% names(m)) m[, primary_eligible := NA]
  if (!"homopolymer_run" %in% names(m)) m[, homopolymer_run := NA]
  m[, .(line = line[1], class_tx = class_tx[1], class6 = class6[1], sbs96 = sbs96[1],
        editing_class = editing_class[1], called_in = paste(sort(unique(tissue)), collapse = ","),
        callers = paste(sort(unique(caller)), collapse = ","), n_tissues_alt = n_tissues_alt[1],
        n_tissues_covered = n_tissues_covered[1], tissues_alt = tissues_alt[1],
        tissue_vafs = tissue_vafs[1], germ_layers = germ_layers[1], n_germ_layers = n_germ_layers[1],
        # in the primary set in at least one carrying tissue (caller and flags)
        primary_eligible = any(primary_eligible %in% TRUE), homopolymer_run = homopolymer_run[1]),
    by = .(animal, chrom, pos, ref, alt)]
}

#' Bases callable in at least `k` tissues of each animal (the mosaic
#' denominator), from the per-sample callable BEDs.
animal_shared_callable <- function(callable_beds, samples, k = 2L) {
  at <- unique(samples[, .(sample, animal)])
  out <- list()
  for (a in unique(at$animal)) {
    ss <- intersect(at[animal == a, sample], names(callable_beds))
    if (length(ss) < k) next
    b <- rbindlist(lapply(callable_beds[ss], function(x) x[, .(chrom = as.character(chrom),
                                                              start = as.integer(start), end = as.integer(end))]))
    if (!nrow(b)) { out[[a]] <- data.table(animal = a, shared_callable_bp = 0); next }
    ev <- rbind(b[, .(chrom, x = start, d = 1L)], b[, .(chrom, x = end, d = -1L)])
    setorder(ev, chrom, x, -d)
    ev[, depth := cumsum(d), by = chrom]
    ev[, nx := shift(x, type = "lead"), by = chrom]
    bp <- ev[!is.na(nx) & depth >= k, sum(as.numeric(nx - x))]
    out[[a]] <- data.table(animal = a, shared_callable_bp = bp)
  }
  if (length(out)) rbindlist(out) else data.table(animal = character(), shared_callable_bp = numeric())
}

#' Per-animal mosaic burden (outside the editing class) and spectrum, plus
#' a sharing summary by germ-layer pattern and number of carrying tissues.
#' n_mosaic counts calls of either caller; n_mosaic_primary only those in
#' the primary set (primary_set: caller and excluded flags).
mosaic_summary <- function(mt, shared, samples) {
  an <- samples[, .(n_tissues = uniqueN(tissue)), by = .(animal, line)]
  an <- an[n_tissues >= 2]
  b <- merge(an, shared, by = "animal", all.x = TRUE)
  if (nrow(mt)) {
    cnt <- mt[editing_class == FALSE, .(n_mosaic = .N, n_mosaic_both = sum(grepl("both", callers)),
                                        n_mosaic_primary = sum(primary_eligible %in% TRUE)), by = animal]
    cnt_ed <- mt[, .(n_mosaic_with_editing_class = .N), by = animal]
    b <- merge(b, cnt, by = "animal", all.x = TRUE)
    b <- merge(b, cnt_ed, by = "animal", all.x = TRUE)
  } else b[, `:=`(n_mosaic = 0L, n_mosaic_both = 0L, n_mosaic_primary = 0L, n_mosaic_with_editing_class = 0L)]
  for (c in c("n_mosaic", "n_mosaic_both", "n_mosaic_primary", "n_mosaic_with_editing_class"))
    b[is.na(get(c)), (c) := 0L]
  b[, mosaic_rate := fifelse(shared_callable_bp > 0, n_mosaic / shared_callable_bp, NA_real_)]
  b[, mosaic_rate_primary := fifelse(shared_callable_bp > 0, n_mosaic_primary / shared_callable_bp, NA_real_)]
  spec <- if (nrow(mt)) mt[, .N, by = .(animal, class6, editing_class)] else
    data.table(animal = character(), class6 = character(), editing_class = logical(), N = integer())
  share <- if (nrow(mt)) mt[editing_class == FALSE, .N, by = .(animal, germ_layers, n_germ_layers, n_tissues_alt)] else
    data.table(animal = character(), germ_layers = character(), n_germ_layers = integer(),
               n_tissues_alt = integer(), N = integer())
  list(burden = b, spectrum = spec, sharing = share)
}

#' Per-sample burden on each sample's own callable bases.
#'
#' Headline: n_primary / rate_primary, the primary set (primary_set: in the
#' config; default Mutect2 calls outside the editing class, without
#' APOBEC1-like or known C>U sites). primary_set names the set used.
#' n_primary_no_AT_GC drops every A:T>G:C call; n_primary_ibd /
#' rate_primary_ibd are the IBD-with-B6 set.
#'
#' Robustness columns, for two caller sets, "mutect2" (every Mutect2 call,
#' whether or not Shearwater also made it) and "both" (called by Mutect2 and
#' by the beta-binomial caller): n_<set> outside the editing class (strand-
#' aware by default: sense A>G only), _with_editing_class, _no_AT_GC (every
#' A:T>G:C call removed), _no_apobec (TCW), _no_apobec1 (WCW),
#' _no_apobec_any (TCW or WCW), _no_apobec1_like, _no_known_c2u, _ibd, with
#' a rate_ column for each.
#'
#' The flag counts n_apobec1_wcw, n_apobec1_wcw_utr3, n_apobec1_like,
#' n_known_c2u, n_apobec_tcw (outside the editing class) and n_editing_class
#' are over PASS calls of EITHER caller, not one caller set.
burden_table <- function(calls, callable, samples, primary = NULL) {
  pcfg <- primary_cfg(primary)
  b <- copy(callable)
  if (!"callable_bp_primary" %in% names(b)) b[, `:=`(homopolymer_blocked_share = 0, callable_bp_primary = callable_bp)]
  # without primary_set.min_site_tissues the two primary denominators are equal
  if (!"site_tissue_share" %in% names(b)) b[, `:=`(callable_bp_primary_any_tissue = callable_bp_primary, site_tissue_share = 1)]
  pc <- if (nrow(calls)) calls[pass == TRUE] else calls
  if (nrow(pc)) pc[, in_primary := primary_mask(pc, pcfg)]
  cnt <- function(cond) {
    if (!nrow(pc)) return(data.table(sample = character(), n = integer()))
    keep <- eval(cond, envir = pc)
    pc[keep, .(n = .N), by = sample]
  }
  add <- function(dt, name, cond) {
    z <- cnt(cond); setnames(z, "n", name)
    dt <- merge(dt, z, by = "sample", all.x = TRUE)
    dt[is.na(get(name)), (name) := 0L]
    dt
  }
  b <- add(b, "n_primary", quote(in_primary))
  b <- add(b, "n_primary_no_AT_GC", quote(in_primary & class6 != "T>C"))
  b <- add(b, "n_primary_ibd", quote(in_primary & in_ibd_set))
  # robustness: >= 4 alt fragments (filters.min_alt_reads is 3); the primary
  # set with the C-to-U class put back; the edit-free C:G>T:A estimate
  # (sense G>A) inside the primary set
  if (nrow(pc) && all(c("alt_f", "alt_r") %in% names(pc))) pc[, alt_frags := alt_f + alt_r] else
    if (nrow(pc)) pc[, alt_frags := NA_integer_]
  b <- add(b, "n_primary_alt4", quote(in_primary & !is.na(alt_frags) & alt_frags >= 4L))
  if (nrow(pc)) {
    pc[, in_primary_with_c2u := primary_mask(pc, modifyList(pcfg, list(exclude = setdiff(pcfg$exclude, "c2u_class"))))]
    if (!"c2u_class" %in% names(pc)) pc[, c2u_class := FALSE]
  }
  b <- add(b, "n_primary_with_c2u_class", quote(in_primary_with_c2u))
  b <- add(b, "n_primary_ga_tx", quote(in_primary & class_tx == "G>A" & strand != "."))
  # the primary set without its VAF floor, and with the excluded
  # transcribed-strand classes put back
  if (nrow(pc)) {
    pc[, in_primary_any_vaf := primary_mask(pc, modifyList(pcfg, list(min_vaf = 0)))]
    pc[, in_primary_with_tx := primary_mask(pc, modifyList(pcfg, list(exclude_tx = character())))]
    pc[, in_primary_with_run := primary_mask(pc, modifyList(pcfg, list(homopolymer_run = 0L)))]
    pc[, in_primary_any_tissue := primary_mask(pc, modifyList(pcfg, list(min_site_tissues = 1L)))]
  }
  b <- add(b, "n_primary_any_tissue", quote(in_primary_any_tissue))
  b <- add(b, "n_primary_any_vaf", quote(in_primary_any_vaf))
  b <- add(b, "n_primary_with_excluded_tx", quote(in_primary_with_tx))
  # the calls beside a run of identical bases put back
  b <- add(b, "n_primary_with_homopolymer_run", quote(in_primary_with_run))
  b <- add(b, "n_both", quote(!editing_class & caller == "both"))
  b <- add(b, "n_mutect2", quote(!editing_class & mutect))
  b <- add(b, "n_shearwater", quote(!editing_class & shearwater))
  b <- add(b, "n_either", quote(!editing_class))
  b <- add(b, "n_apobec1_wcw", quote(apobec1_wcw & !editing_class))
  b <- add(b, "n_apobec1_wcw_utr3", quote(apobec1_wcw & in_utr3 & !editing_class))
  b <- add(b, "n_apobec1_like", quote(apobec1_like & !editing_class))
  b <- add(b, "n_known_c2u", quote(known_c2u & !editing_class))
  b <- add(b, "n_editing_class", quote(editing_class))
  b <- add(b, "n_c2u_class", quote(c2u_class & !editing_class))
  b <- add(b, "n_apobec_tcw", quote(apobec_tcw & !editing_class))
  # the same robustness family for each caller set (column names as before
  # for "both")
  sets <- list(both = quote(caller == "both"), mutect2 = quote(mutect))
  fam <- list(
    with_editing_class = function(s) bquote(.(s)),
    no_AT_GC = function(s) bquote(.(s) & class6 != "T>C"),
    no_apobec1 = function(s) bquote(!editing_class & .(s) & !apobec1_wcw),
    no_apobec_any = function(s) bquote(!editing_class & .(s) & !apobec1_wcw & !apobec_tcw),
    no_apobec1_like = function(s) bquote(!editing_class & .(s) & !apobec1_like),
    no_known_c2u = function(s) bquote(!editing_class & .(s) & !known_c2u),
    no_apobec = function(s) bquote(!editing_class & .(s) & !apobec_tcw),
    ibd = function(s) bquote(!editing_class & .(s) & in_ibd_set)
  )
  for (st in names(sets)) for (f in names(fam)) b <- add(b, paste0("n_", st, "_", f), fam[[f]](sets[[st]]))
  r <- function(n, d) fifelse(d > 0, n / d, NA_real_)
  b[, primary_set := primary_label(pcfg)]
  b[, `:=`(
    rate_primary = r(n_primary, callable_bp_primary),
    rate_primary_any_tissue = r(n_primary_any_tissue, callable_bp_primary_any_tissue),
    rate_primary_no_AT_GC = r(n_primary_no_AT_GC, callable_bp_primary),
    rate_primary_ibd = r(n_primary_ibd, ibd_callable_bp * (1 - homopolymer_blocked_share) * site_tissue_share),
    rate_primary_alt4 = r(n_primary_alt4, callable_bp_primary),
    rate_primary_with_c2u_class = r(n_primary_with_c2u_class, callable_bp_primary),
    rate_primary_ga_tx = r(n_primary_ga_tx, callable_bp_primary),
    rate_primary_any_vaf = r(n_primary_any_vaf, callable_bp_primary),
    rate_primary_with_excluded_tx = r(n_primary_with_excluded_tx, callable_bp_primary),
    rate_primary_with_homopolymer_run = r(n_primary_with_homopolymer_run, callable_bp * site_tissue_share),
    rate_both = r(n_both, callable_bp),
    rate_mutect2 = r(n_mutect2, callable_bp),
    rate_shearwater = r(n_shearwater, callable_bp)
  )]
  for (st in names(sets)) for (f in names(fam)) {
    d <- if (f == "ibd") b$ibd_callable_bp else b$callable_bp
    set(b, j = paste0("rate_", st, "_", f), value = r(b[[paste0("n_", st, "_", f)]], d))
  }
  out <- merge(samples[, .(sample, animal, line, mode, tissue, sex, diet)], b, by = "sample")
  # headline first, after the sample and callable columns
  head <- c("primary_set", "n_primary", "rate_primary")
  setcolorder(out, c(setdiff(names(out), grep("^(n|rate)_|^primary_set$", names(out), value = TRUE)),
                     head, setdiff(grep("^n_", names(out), value = TRUE), head),
                     setdiff(grep("^rate_", names(out), value = TRUE), head)))
  out
}

#' Per-sample spectra: 12 transcribed-strand classes and 6 collapsed classes,
#' per call set (primary, primary_with_homopolymer_run, both, mutect2, shearwater), on PASS calls. A>G is
#' reported, never merged into T>C.
spectrum_table <- function(calls, primary = NULL) {
  if (!nrow(calls)) {
    return(data.table(sample = character(), set = character(), scheme = character(),
                      class = character(), n = integer()))
  }
  pc <- calls[pass == TRUE]
  # "primary": the primary set's caller set without its excluded flags; the
  # editing class is kept here and split out by the schemes below
  pcfg <- primary_cfg(primary)
  # (and so is the C-to-U class, so the APOBEC splits stay visible)
  # (and the excluded transcribed-strand classes; the VAF floor applies)
  pc[, in_primary_any_class := primary_mask(copy(pc)[, `:=`(editing_class = FALSE, c2u_class = FALSE)],
                                            modifyList(pcfg, list(exclude_tx = character())))]
  pc[, in_primary_with_run := primary_mask(copy(pc)[, `:=`(editing_class = FALSE, c2u_class = FALSE)],
                                           modifyList(pcfg, list(exclude_tx = character(), homopolymer_run = 0L)))]
  sets <- list(primary = quote(in_primary_any_class), primary_with_homopolymer_run = quote(in_primary_with_run),
               both = quote(caller == "both"),
               mutect2 = quote(mutect), shearwater = quote(shearwater))
  rbindlist(lapply(names(sets), function(nm) {
    keep <- eval(sets[[nm]], envir = pc)
    z <- pc[keep]
    z[, ct_set := class_tx == "C>T" | (strand == "." & class_tx == "G>A")]
    rbind(
      z[strand != ".", .(n = .N), by = .(sample, class = class_tx)][, scheme := "transcribed_12"],
      z[editing_class == FALSE, .(n = .N), by = .(sample, class = class6)][, scheme := "collapsed_6_no_AG"],
      z[editing_class == TRUE, .(n = .N), by = .(sample)][, `:=`(class = "A>G_editing_class",
                                                                 scheme = "editing")],
      # C>T on the transcript, plus G>A of unknown strand (C>T on the other
      # strand), the same set the APOBEC flags and burden counts use
      z[ct_set == TRUE, .(n = .N), by = .(sample, class = fifelse(apobec_tcw, "C>T_TCW", "C>T_other"))
        ][, scheme := "apobec3_split"],
      z[ct_set == TRUE, .(n = .N), by = .(sample, class = fifelse(apobec1_wcw, "C>T_WCW", "C>T_other"))
        ][, scheme := "apobec1_split"],
      z[ct_set == TRUE, .(n = .N), by = .(sample, class = fifelse(apobec1_like, "C>T_APOBEC1_like", "C>T_other"))
        ][, scheme := "apobec1_like_split"],
      z[editing_class == FALSE & !is.na(sbs96), .(n = .N), by = .(sample, class = sbs96)][, scheme := "sbs96_no_AG"]
    )[, set := nm]
  }), use.names = TRUE)[, .(sample, set, scheme, class, n)]
}

# ---------------------------------------------------------------------------
# How much of the A>G class is editing? Three estimators, reported together
# per sample, to serve as a prior for the A>G caveat.
# ---------------------------------------------------------------------------
#' (a) catalog: share of PASS-quality sense A>G calls at known (REDIportal)
#'     sites, divided by catalog completeness. Completeness = share of
#'     high-confidence edits in the catalog, where high-confidence edits are
#'     sense A>G site-alleles in repeats with alt reads in >= 2 animals
#'     (taken before the recurrence filter, which would remove them).
#' (b) strand asymmetry: (sense A>G - sense T>C) / sense A>G. Without
#'     editing the two are the same genomic class and should be equal.
#'     Needs stranded gene assignment; meaningless when counts are small.
#' (c) AEI-style index: A:T>G:C over A+T coverage in repeats, next to the
#'     A:T>C:G noise rate, as a per-sample covariate.
#' Calls used for (a) and (b) pass every filter except the editing ones.
#' Recurrent artifact clusters
#'
#' TRUE for recurrent A:T>G:C calls (class_tx A>G or T>C) that lie within
#' `window` bp of a recurrent call of any other class at another position.
#' Mismapped or paralogous regions give recurrent mismatches of every class;
#' ADAR editing clusters give A>G only.
artifact_cluster <- function(chrom, pos, class_tx, recurrent, window = 2000L) {
  out <- logical(length(chrom))
  if (!length(chrom) || window <= 0) return(out)
  recurrent <- recurrent %in% TRUE
  ag <- recurrent & class_tx %in% c("A>G", "T>C")
  other <- recurrent & !(class_tx %in% c("A>G", "T>C"))
  if (!any(ag) || !any(other)) return(out)
  for (ch in unique(chrom[ag])) {
    op <- sort(unique(pos[other & chrom == ch]))
    if (!length(op)) next
    i <- which(ag & chrom == ch)
    lo <- findInterval(pos[i] - window - 1, op)   # op <= pos - window - 1
    hi <- findInterval(pos[i] + window, op)       # op <= pos + window
    n_near <- hi - lo
    self <- pos[i] %in% op                        # another-class call at the same position
    out[i] <- (n_near - self) > 0
  }
  out
}

editing_estimates <- function(calls, rec, genes, editing, repeats, index, samples,
                              cluster_window = 2000L) {
  out <- copy(samples[, .(sample, animal, line, tissue)])
  if (nrow(calls)) {
    core <- grep("^f_", names(calls), value = TRUE)
    core <- setdiff(core, c("f_known_editing", "f_recurrent"))
    fail <- Reduce(`|`, as.list(calls[, ..core]))
    # Recurrent calls are kept on purpose (recurrent edits count), except
    # A:T>G:C sites inside clusters of recurrent calls of other classes.
    fail <- fail | artifact_cluster(calls$chrom, calls$pos, calls$class_tx,
                                    calls$f_recurrent, cluster_window)
    ok <- calls[!fail]
    a <- ok[, .(n_sense_AG = sum(class_tx == "A>G"),
                n_sense_AG_known = sum(class_tx == "A>G" & known_editing),
                n_sense_TC = sum(class_tx == "T>C")), by = sample]
    out <- merge(out, a, by = "sample", all.x = TRUE)
  } else {
    out[, `:=`(n_sense_AG = 0L, n_sense_AG_known = 0L, n_sense_TC = 0L)]
  }
  for (c in c("n_sense_AG", "n_sense_AG_known", "n_sense_TC")) out[is.na(get(c)), (c) := 0L]

  completeness <- NA_real_
  n_hc <- 0L
  if (!is.null(rec) && nrow(rec) && !is.null(editing) && nrow(editing)) {
    hc <- rec[n_animals_alt >= 2]
    if (nrow(hc)) {
      hc[, strand := gene_strand(chrom, pos, genes)]
      hc <- hc[tx_class(ref, alt, strand) == "A>G" & in_bed(chrom, pos, repeats)]
      n_hc <- nrow(hc)
      if (n_hc) completeness <- mean(in_bed(hc$chrom, hc$pos, editing))
    }
  }
  out[, `:=`(
    catalog_known_share = fifelse(n_sense_AG > 0, n_sense_AG_known / n_sense_AG, NA_real_),
    catalog_completeness = completeness,
    catalog_n_high_conf = n_hc
  )]
  out[, editing_frac_catalog := fifelse(!is.na(catalog_completeness) & catalog_completeness > 0,
                                        pmin(1, catalog_known_share / catalog_completeness), NA_real_)]
  out[, editing_frac_asymmetry := fifelse(n_sense_AG > 0,
                                          pmax(0, (n_sense_AG - n_sense_TC) / n_sense_AG), NA_real_)]
  if (!is.null(index) && nrow(index)) {
    index[, `:=`(aei = fifelse(AT_cov > 0, AT_GC / AT_cov, NA_real_),
                 aei_noise = fifelse(AT_cov > 0, AT_CG / AT_cov, NA_real_))]
    out <- merge(out, index[, .(sample, aei, aei_noise, aei_AT_cov = AT_cov)], by = "sample", all.x = TRUE)
  }
  out[]
}
