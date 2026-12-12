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
  expand_alleles(raw)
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
    # one record per position; multiple alleles joined
    v <- pon[, .(ref = ref[1], alt = paste(unique(alt), collapse = ","),
                 n = max(n_animals_alt), ord = ord[1]), by = .(chrom, pos)]
    setorder(v, ord, pos)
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

#' TCW context on the transcribed strand (APOBEC C>U).
apobec_context <- function(context, strand, cls) {
  ctx <- ifelse(strand == "-", revcomp(context), context)
  cls == "C>T" & substr(ctx, 1, 1) == "T" & substr(ctx, 3, 3) %chin% c("A", "T")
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
                        ibd = NULL) {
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
  sup <- support[, .(sample, chrom, pos, ref, alt, sup_depth = depth, alt_f, alt_r,
                     alt_masked_out, alt_median_dist, context)]
  calls <- merge(calls, sup, by = key, all.x = TRUE)

  # line size (bxd / cc lines with a single animal)
  per_line <- samples[, .(line_animals = uniqueN(animal)), by = line]
  calls <- merge(calls, per_line, by = "line", all.x = TRUE)

  # annotation
  calls[, strand := gene_strand(chrom, pos, genes)]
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

  # filters (TRUE = fails)
  max_vaf <- mode_cfg$max_vaf
  calls[, `:=`(
    f_no_pileup = is.na(depth),
    f_not_callable = is.na(depth) | depth < p$min_depth,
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
  calls[, caller := fifelse(mutect & shearwater, "both", fifelse(mutect, "mutect2", "shearwater"))]
  setcolorder(calls, c(key, "animal", "line", "tissue", "caller", "pass", "filters", "class_tx",
                       "class6", "editing_class", "apobec_tcw", "strand", "vaf", "depth", "alt_n"))
  setorder(calls, sample, chrom, pos)
  calls[]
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
    rbind(
      z[strand != ".", .(n = .N), by = .(sample, class = class_tx)][, scheme := "transcribed_12"],
      z[editing_class == FALSE, .(n = .N), by = .(sample, class = class6)][, scheme := "collapsed_6_no_AG"],
      z[editing_class == TRUE, .(n = .N), by = .(sample)][, `:=`(class = "A>G_editing_class",
                                                                 scheme = "editing")],
      z[class_tx == "C>T", .(n = .N), by = .(sample, class = fifelse(apobec_tcw, "C>T_TCW", "C>T_other"))
        ][, scheme := "apobec_split"]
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
editing_estimates <- function(calls, rec, genes, editing, repeats, index, samples) {
  out <- copy(samples[, .(sample, animal, line, tissue)])
  if (nrow(calls)) {
    core <- grep("^f_", names(calls), value = TRUE)
    core <- setdiff(core, c("f_known_editing", "f_recurrent"))
    fail <- Reduce(`|`, as.list(calls[, ..core]))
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
  out[, editing_frac_catalog := pmin(1, catalog_known_share / catalog_completeness)]
  out[, editing_frac_asymmetry := fifelse(n_sense_AG > 0,
                                          pmax(0, (n_sense_AG - n_sense_TC) / n_sense_AG), NA_real_)]
  if (!is.null(index) && nrow(index)) {
    index[, `:=`(aei = fifelse(AT_cov > 0, AT_GC / AT_cov, NA_real_),
                 aei_noise = fifelse(AT_cov > 0, AT_CG / AT_cov, NA_real_))]
    out <- merge(out, index[, .(sample, aei, aei_noise, aei_AT_cov = AT_cov)], by = "sample", all.x = TRUE)
  }
  out[]
}
