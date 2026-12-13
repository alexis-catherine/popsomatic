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

read_counts <- function(path) {
  if (!file.exists(path) || !length(readLines(path, n = 1L, warn = FALSE))) {
    return(empty_counts())
  }
  raw <- fread(path, header = FALSE, col.names = COUNT_COLS, sep = "\t",
               colClasses = list(character = c(1, 3:8), integer = 2), na.strings = NULL)
  if (!nrow(raw)) return(empty_counts())
  complete_alleles(raw, expand_alleles(raw))
}

#' Give every sample piled up at a site a row (alt_n = 0) for every allele
#' seen there in any sample with the same REF base. A joint mpileup does this
#' by itself; pileups split by calling reference (one per genome in the
#' pseudo-reference modes) list only each group's own alleles, and the
#' recurrence panel and beta-binomial background need the zero counts.
complete_alleles <- function(raw, out) {
  if (!nrow(out)) return(out)
  ad <- .split_int(raw$ad); adf <- .split_int(raw$adf); adr <- .split_int(raw$adr)
  site <- data.table(chrom = raw$chrom, pos = raw$pos, ref = toupper(raw$ref), sample = raw$sample,
                     depth = vapply(ad, sum, 0L), depth_f = vapply(adf, sum, 0L),
                     depth_r = vapply(adr, sum, 0L))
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

.split_int <- function(x) {
  lapply(strsplit(x, ",", fixed = TRUE), function(v) {
    v <- suppressWarnings(as.integer(v)); v[is.na(v)] <- 0L; v
  })
}

#' One row per sample x site x non-reference allele (the mpileup '<*>' is dropped).
expand_alleles <- function(raw) {
  alts <- strsplit(raw$alts, ",", fixed = TRUE)
  ad <- .split_int(raw$ad); adf <- .split_int(raw$adf); adr <- .split_int(raw$adr)
  n_alt <- lengths(alts)
  idx <- rep(seq_len(nrow(raw)), n_alt)
  j <- sequence(n_alt)                           # allele index among ALTs
  get_j <- function(lst, k) mapply(function(v, kk) if (length(v) >= kk) v[kk] else 0L,
                                   lst[idx], k, USE.NAMES = FALSE)
  out <- data.table(
    chrom = raw$chrom[idx], pos = raw$pos[idx], ref = toupper(raw$ref[idx]),
    alt = unlist(alts, use.names = FALSE), sample = raw$sample[idx],
    depth = vapply(ad, sum, 0L)[idx],
    alt_n = get_j(ad, j + 1L),
    alt_f = get_j(adf, j + 1L), alt_r = get_j(adr, j + 1L),
    depth_f = vapply(adf, sum, 0L)[idx], depth_r = vapply(adr, sum, 0L)[idx]
  )
  out[alt %chin% c("A", "C", "G", "T") & ref %chin% c("A", "C", "G", "T")]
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

#' Test each sample x site-allele against the other animals of the cohort.
#' Background excludes every sample of the same animal (other tissues are
#' handled by the cross-tissue filter). Both strands must be significant.
shearwater <- function(counts, samples, rho = 1e-4, pseudocount = 0.5, fdr = 0.05,
                       min_alt = 3) {
  x <- merge(counts, samples[, .(sample, animal)], by = "sample")
  if (!nrow(x)) {
    return(data.table(sample = character(), chrom = character(), pos = integer(),
                      ref = character(), alt = character(), alt_n = integer(),
                      depth = integer(), p = numeric(), q = numeric(), call = logical()))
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
  x[, q := 1]
  if (any(test)) x[test, q := p.adjust(p, "BH")]
  x[, call := test & q < fdr]
  x[, .(sample, chrom, pos, ref, alt, alt_n, depth, alt_f, alt_r, mu_f, mu_r, p_f, p_r, p, q, call)]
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
# Final filter table
# ---------------------------------------------------------------------------
#' Join both callers' candidates with counts, read support and annotations,
#' and set one logical column per filter. `pass` is TRUE when no filter fires.
build_calls <- function(mutect, sw, counts, rec, support, samples, mode_cfg, p,
                        genes = NULL, editing = NULL, repeats = NULL, exclude = NULL,
                        ibd = NULL, callable_beds = NULL, utr3 = NULL, germline = NULL,
                        c2u = NULL, coverage = NULL) {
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
    f_high_vaf = if (is.null(max_vaf)) FALSE else (!is.na(vaf) & vaf > max_vaf),
    f_low_support = is.na(alt_f) | (alt_f + alt_r) < p$min_alt,
    f_strand = is.na(alt_f) | alt_f < p$min_alt_strand | alt_r < p$min_alt_strand,
    f_known_editing = known_editing,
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
    calls <- mosaic_annotate(calls, counts, samples, p$mosaic, p$min_depth)
    other <- setdiff(fcols, c("f_cross_tissue", "f_high_vaf"))
    calls[, mosaic_pass := mosaic_class == "early_embryonic_mosaic" & !Reduce(`|`, .SD), .SDcols = other]
  }
  calls[, caller := fifelse(mutect & shearwater, "both", fifelse(mutect, "mutect2", "shearwater"))]
  calls[, in_ibd_set := in_ibd_set & in_callable]
  setcolorder(calls, c(key, "animal", "line", "tissue", "caller", "pass", "filters", "class_tx",
                       "class6", "sbs96", "editing_class", "apobec_tcw", "apobec1_wcw", "apobec1_like",
                       "apobec1_mooring", "in_utr3", "known_c2u", "strand", "strand_source", "vaf",
                       "depth", "alt_n", "n_animals_alt", "n_other_animals_covered"))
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
#'   early_embryonic_mosaic  alt in >= min_tissues tissues, every carrying tissue at VAF <= max_vaf
#'   shared_high_vaf         shared, but above max_vaf somewhere and not het-like
#'   single_tissue_animal    the animal has one tissue: not assessable
mosaic_annotate <- function(calls, counts, samples, m, min_depth) {
  calls[, `:=`(n_tissues_covered = NA_integer_, n_tissues_alt = NA_integer_, tissues_alt = NA_character_,
               tissue_vafs = NA_character_, germ_layers = NA_character_, n_germ_layers = NA_integer_,
               mosaic_class = "single_tissue_animal")]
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
             germ_frac = if (any(covered)) mean(v[covered] >= lo & v[covered] <= hi) else 0),
         by = site]
  s[, mosaic_class := fifelse(n_tissues_alt < m$min_tissues, "tissue_private",
                      fifelse(n_tissues_covered >= 2 & germ_frac >= m$germline_frac, "private_germline",
                      fifelse(max_alt_vaf <= m$max_vaf, "early_embryonic_mosaic", "shared_high_vaf")))]
  calls[s, `:=`(n_tissues_covered = i.n_tissues_covered, n_tissues_alt = i.n_tissues_alt,
                tissues_alt = i.tissues_alt, tissue_vafs = i.tissue_vafs, germ_layers = i.germ_layers,
                n_germ_layers = i.n_germ_layers, mosaic_class = i.mosaic_class), on = site]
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
                           tissue_vafs = character(), germ_layers = character(), n_germ_layers = integer())
mosaic_table <- function(calls) {
  if (!nrow(calls) || !"mosaic_pass" %in% names(calls)) return(copy(MOSAIC_EMPTY))
  m <- calls[mosaic_pass == TRUE]
  if (!nrow(m)) return(copy(MOSAIC_EMPTY))
  m[, .(line = line[1], class_tx = class_tx[1], class6 = class6[1], sbs96 = sbs96[1],
        editing_class = editing_class[1], called_in = paste(sort(unique(tissue)), collapse = ","),
        callers = paste(sort(unique(caller)), collapse = ","), n_tissues_alt = n_tissues_alt[1],
        n_tissues_covered = n_tissues_covered[1], tissues_alt = tissues_alt[1],
        tissue_vafs = tissue_vafs[1], germ_layers = germ_layers[1], n_germ_layers = n_germ_layers[1]),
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
mosaic_summary <- function(mt, shared, samples) {
  an <- samples[, .(n_tissues = uniqueN(tissue)), by = .(animal, line)]
  an <- an[n_tissues >= 2]
  b <- merge(an, shared, by = "animal", all.x = TRUE)
  if (nrow(mt)) {
    cnt <- mt[editing_class == FALSE, .(n_mosaic = .N, n_mosaic_both = sum(grepl("both", callers))), by = animal]
    cnt_ed <- mt[, .(n_mosaic_with_editing_class = .N), by = animal]
    b <- merge(b, cnt, by = "animal", all.x = TRUE)
    b <- merge(b, cnt_ed, by = "animal", all.x = TRUE)
  } else b[, `:=`(n_mosaic = 0L, n_mosaic_both = 0L, n_mosaic_with_editing_class = 0L)]
  for (c in c("n_mosaic", "n_mosaic_both", "n_mosaic_with_editing_class")) b[is.na(get(c)), (c) := 0L]
  b[, mosaic_rate := fifelse(shared_callable_bp > 0, n_mosaic / shared_callable_bp, NA_real_)]
  spec <- if (nrow(mt)) mt[, .N, by = .(animal, class6, editing_class)] else
    data.table(animal = character(), class6 = character(), editing_class = logical(), N = integer())
  share <- if (nrow(mt)) mt[editing_class == FALSE, .N, by = .(animal, germ_layers, n_germ_layers, n_tissues_alt)] else
    data.table(animal = character(), germ_layers = character(), n_germ_layers = integer(),
               n_tissues_alt = integer(), N = integer())
  list(burden = b, spectrum = spec, sharing = share)
}

#' Per-sample burden on each sample's own callable bases. The headline rate
#' (rate_both) excludes the editing class (strand-aware by default: sense
#' A>G only). It is also given with that class included, with every
#' A:T>G:C call removed (rate_both_no_AT_GC), without APOBEC TCW C>T sites,
#' and on the IBD-with-B6 set.
#' "both" = called by Mutect2 and by the beta-binomial model.
burden_table <- function(calls, callable, samples) {
  b <- copy(callable)
  pc <- if (nrow(calls)) calls[pass == TRUE] else calls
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
  b <- add(b, "n_both", quote(!editing_class & caller == "both"))
  b <- add(b, "n_mutect2", quote(!editing_class & mutect))
  b <- add(b, "n_shearwater", quote(!editing_class & shearwater))
  b <- add(b, "n_either", quote(!editing_class))
  b <- add(b, "n_both_with_editing_class", quote(caller == "both"))
  b <- add(b, "n_both_no_AT_GC", quote(caller == "both" & class6 != "T>C"))
  b <- add(b, "n_both_no_apobec1", quote(!editing_class & caller == "both" & !apobec1_wcw))
  b <- add(b, "n_both_no_apobec_any", quote(!editing_class & caller == "both" & !apobec1_wcw & !apobec_tcw))
  b <- add(b, "n_apobec1_wcw", quote(apobec1_wcw & !editing_class))
  b <- add(b, "n_apobec1_wcw_utr3", quote(apobec1_wcw & in_utr3 & !editing_class))
  b <- add(b, "n_apobec1_like", quote(apobec1_like & !editing_class))
  b <- add(b, "n_both_no_apobec1_like", quote(!editing_class & caller == "both" & !apobec1_like))
  b <- add(b, "n_known_c2u", quote(known_c2u & !editing_class))
  b <- add(b, "n_both_no_known_c2u", quote(!editing_class & caller == "both" & !known_c2u))
  b <- add(b, "n_both_no_apobec", quote(!editing_class & caller == "both" & !apobec_tcw))
  b <- add(b, "n_both_ibd", quote(!editing_class & caller == "both" & in_ibd_set))
  b <- add(b, "n_editing_class", quote(editing_class))
  b <- add(b, "n_apobec_tcw", quote(apobec_tcw & !editing_class))
  r <- function(n, d) fifelse(d > 0, n / d, NA_real_)
  b[, `:=`(
    rate_both = r(n_both, callable_bp),
    rate_mutect2 = r(n_mutect2, callable_bp),
    rate_shearwater = r(n_shearwater, callable_bp),
    rate_both_with_editing_class = r(n_both_with_editing_class, callable_bp),
    rate_both_no_AT_GC = r(n_both_no_AT_GC, callable_bp),
    rate_both_no_apobec = r(n_both_no_apobec, callable_bp),
    rate_both_no_apobec1 = r(n_both_no_apobec1, callable_bp),
    rate_both_no_apobec_any = r(n_both_no_apobec_any, callable_bp),
    rate_both_no_apobec1_like = r(n_both_no_apobec1_like, callable_bp),
    rate_both_no_known_c2u = r(n_both_no_known_c2u, callable_bp),
    rate_both_ibd = r(n_both_ibd, ibd_callable_bp)
  )]
  merge(samples[, .(sample, animal, line, mode, tissue, sex, diet)], b, by = "sample")
}

#' Per-sample spectra: 12 transcribed-strand classes and 6 collapsed classes,
#' per caller set, on PASS calls. A>G is reported, never merged into T>C.
spectrum_table <- function(calls) {
  if (!nrow(calls)) {
    return(data.table(sample = character(), set = character(), scheme = character(),
                      class = character(), n = integer()))
  }
  pc <- calls[pass == TRUE]
  sets <- list(both = quote(caller == "both"), mutect2 = quote(mutect),
               shearwater = quote(shearwater))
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
