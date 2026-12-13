# QTL mapping of somatic burden and signature exposures with r/qtl2.
# Depends on data.table and qtl2. Founder allele probabilities come from
# GBRS (CC/DO, founders A-H) or the BXD genotypes (B, D), one table per
# cohort: unit marker chrom pos cM <founder columns>; unit = line (BXD, CC)
# or animal (DO). Individuals mapped are samples (animal x tissue); their
# genotype is their unit's.

OKABE_ITO <- c(orange = "#E69F00", skyblue = "#56B4E9", green = "#009E73", yellow = "#F0E442",
               blue = "#0072B2", vermillion = "#D55E00", purple = "#CC79A7", black = "#000000")

#' Allele probabilities table -> qtl2 calc_genoprob object (alleleprobs) for
#' the given individuals, plus the physical map in Mb.
build_genoprobs <- function(ap, ind_unit) {
  founders <- setdiff(names(ap), c("unit", "marker", "chrom", "pos", "cM"))
  ap <- ap[unit %chin% unique(ind_unit)]
  # markers present for every unit, in genome order
  keep <- ap[, .(n = uniqueN(unit)), by = .(marker, chrom, pos)][n == uniqueN(ap$unit)]
  chr_order <- function(x) { n <- suppressWarnings(as.integer(x)); ifelse(is.na(n), 1000L + match(x, unique(x)), n) }
  keep <- keep[order(chr_order(chrom), pos)]
  chrs <- unique(keep$chrom)
  probs <- list(); map <- list()
  for (ch in chrs) {
    mk <- keep[chrom == ch]
    sub <- ap[marker %chin% mk$marker]
    arr <- array(0, dim = c(length(ind_unit), length(founders), nrow(mk)),
                 dimnames = list(names(ind_unit), founders, mk$marker))
    for (k in seq_along(founders)) {
      w <- dcast(sub, unit ~ marker, value.var = founders[k])
      m <- as.matrix(w[, -1, with = FALSE]); rownames(m) <- w$unit
      arr[, k, ] <- m[ind_unit, mk$marker, drop = FALSE]
    }
    probs[[ch]] <- arr
    map[[ch]] <- setNames(mk$pos / 1e6, mk$marker)
  }
  is_x <- setNames(names(probs) == "X", names(probs))
  attr(probs, "crosstype") <- if (length(founders) == 8) "do" else "risib"
  attr(probs, "is_x_chr") <- is_x
  attr(probs, "alleles") <- founders
  attr(probs, "alleleprobs") <- TRUE
  class(probs) <- c("calc_genoprob", "list")
  list(probs = probs, map = map, founders = founders)
}

#' Phenotype and covariate matrices from burden, SBS96 and exposures.
#' Returns per-individual (sample) phenotypes with class primary/exploratory.
build_phenotypes <- function(burden, sbs96 = NULL, exposures = NULL, primary, min_muts = 5,
                             count_col = "n_both") {
  b <- copy(burden)
  b[, n_used := get(count_col)]
  b[, log_burden := log10((n_used + 0.5) / pmax(callable_bp, 1))]
  b[, log10_callable := log10(pmax(callable_bp, 1))]
  ph <- b[, .(sample, log_burden)]
  if (!is.null(sbs96) && nrow(sbs96)) {
    f <- sbs96[, .(n_ca = sum(n[substr(channel, 3, 5) == "C>A"]), n = sum(n)), by = sample]
    f[, frac_CA := fifelse(n >= min_muts, n_ca / n, NA_real_)]
    ph <- merge(ph, f[, .(sample, frac_CA)], by = "sample", all.x = TRUE)
  }
  w <- b[, .(sample, weight = pmax(n_used, 1))]
  if (!is.null(exposures) && nrow(exposures)) {
    e <- exposures[kind != "rna_nuisance"]
    m <- dcast(e, sample ~ signature, value.var = "exposure", fill = 0)
    mm <- as.matrix(m[, -1, with = FALSE])
    tot <- rowSums(mm)
    l <- log(mm + 0.5); cl <- l - rowMeans(l)
    cl[tot < min_muts, ] <- NA
    colnames(cl) <- paste0("clr_", colnames(mm))
    ph <- merge(ph, data.table(sample = m$sample, cl), by = "sample", all.x = TRUE)
    w <- merge(w, data.table(sample = m$sample, sig_total = tot), by = "sample", all.x = TRUE)
  }
  cls <- setNames(ifelse(names(ph)[-1] %in% primary, "primary", "exploratory"), names(ph)[-1])
  list(pheno = ph, class = cls, weights = w,
       covar = b[, .(sample, log10_callable)])
}

#' Additive covariate matrix: sex, diet, tissue (when several are pooled) and
#' every numeric column of `callable` (log10 callable bp, RNA-SBS1 fraction).
#' Constant columns are dropped.
build_covar <- function(samples, callable) {
  x <- merge(samples[, .(sample, sex, diet, tissue)], callable, by = "sample")
  extra <- setdiff(names(callable), "sample")
  terms <- c(Filter(function(v) uniqueN(x[[v]]) > 1, c("sex", "diet", "tissue")), extra)
  mm <- model.matrix(reformulate(terms), data = as.data.frame(x)[, terms, drop = FALSE])
  mm <- mm[, -1, drop = FALSE]
  mm <- mm[, apply(mm, 2, function(v) length(unique(v[!is.na(v)])) > 1), drop = FALSE]
  rownames(mm) <- x$sample
  mm
}

founder_colors <- function(founders) {
  if (length(founders) == 8) return(qtl2::CCcolors)
  setNames(unname(OKABE_ITO[c("blue", "orange")][seq_along(founders)]), founders)
}
