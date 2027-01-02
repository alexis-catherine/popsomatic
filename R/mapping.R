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
                             count_col = "n_primary") {
  b <- copy(burden)
  # the denominator of the primary rates: callable_bp_primary when the burden
  # table has it (bases that the primary set leaves out, such as those beside
  # a homopolymer run or, with primary_set rules on covered bases, those not
  # covered in another tissue, are taken out), else callable_bp
  if ("callable_bp_primary" %in% names(b)) b[, callable_bp := as.numeric(callable_bp_primary)]
  b[, n_used := get(count_col)]
  b[, log_burden := log10((n_used + 0.5) / pmax(callable_bp, 1))]
  b[, log10_callable := log10(pmax(callable_bp, 1))]
  ph <- b[, .(sample, log_burden)]
  if (!is.null(sbs96) && nrow(sbs96)) {
    # the C>A share of the strand-corrected counts (one-strand classes such
    # as sense G>A scaled to both strands; R/signatures.R sbs96_table), so
    # that it is not inflated by classes counted on one strand. min_muts is
    # on the raw count.
    sb <- copy(sbs96)
    if (!"n_strand_corrected" %in% names(sb)) sb[, n_strand_corrected := as.numeric(n)]
    f <- sb[, .(n_ca = sum(n_strand_corrected[substr(channel, 3, 5) == "C>A"], na.rm = TRUE),
                n_tot = sum(n_strand_corrected, na.rm = TRUE), n = sum(n)), by = sample]
    f[, frac_CA := fifelse(n >= min_muts & n_tot > 0, n_ca / n_tot, NA_real_)]
    ph <- merge(ph, f[, .(sample, frac_CA)], by = "sample", all.x = TRUE)
  }
  w <- b[, .(sample, weight = pmax(n_used, 1), callable_bp, n_used)]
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

#' Additive covariate matrix: sex, diet, age, tissue (when several are
#' pooled) and every numeric column of `callable` (log10 callable bp, RNA-SBS1
#' fraction, tissue-set indicators). Terms with a single value are dropped,
#' with a message. Attributes `sex_col` and `age_col` name the sex and age
#' columns of the matrix (NA when absent).
build_covar <- function(samples, callable, id_col = "sample", quiet = FALSE) {
  x <- merge(samples, callable, by = id_col)
  has_age <- "age" %in% names(x)
  if (has_age) {
    x[, age := suppressWarnings(as.numeric(age))]
    if (anyNA(x$age)) {
      if (!quiet) message("age missing or not numeric for some individuals: age not used")
      has_age <- FALSE
    }
  }
  cand <- c("sex", "diet", if (has_age) "age", "tissue")
  cand <- cand[cand %in% names(x)]
  single <- Filter(function(v) uniqueN(x[[v]]) <= 1, cand)
  if (!quiet) for (v in intersect(single, c("sex", "age")))
    message(sprintf("%s: one value in this set (%s), not used as a covariate", v, x[[v]][1]))
  extra <- setdiff(names(callable), id_col)
  terms <- c(setdiff(cand, single), extra)
  if (!length(terms)) {
    mm <- matrix(numeric(0), nrow(x), 0, dimnames = list(x[[id_col]], NULL))
    attr(mm, "sex_col") <- NA_character_; attr(mm, "age_col") <- NA_character_
    return(mm)
  }
  df <- as.data.frame(x)[, terms, drop = FALSE]
  for (v in intersect(c("sex", "diet", "tissue"), terms)) df[[v]] <- factor(df[[v]])
  mm <- model.matrix(reformulate(terms), data = df)
  mm <- mm[, -1, drop = FALSE]
  mm <- mm[, apply(mm, 2, function(v) length(unique(v[!is.na(v)])) > 1), drop = FALSE]
  rownames(mm) <- x[[id_col]]
  sc <- grep("^sex", colnames(mm), value = TRUE)
  attr(mm, "sex_col") <- if (length(sc) == 1) sc else NA_character_
  attr(mm, "age_col") <- if ("age" %in% colnames(mm)) "age" else NA_character_
  mm
}

#' Combined (all-tissue) phenotypes, one row per animal. Tissues of one
#' animal are repeated measures, so each phenotype is first centred on its
#' tissue mean (removing tissue main effects), then averaged over the
#' animal's tissues with weights (callable bp for burden-type phenotypes,
#' mutation counts for signature CLRs). Returns the animal-level phenotype
#' table, weights, and covariates: log10 total callable bp, number of
#' tissues and one indicator per tissue (which tissues the animal has).
combined_phenotypes <- function(pheno, samples, weights) {
  x <- merge(samples[, .(sample, animal, tissue)], pheno, by = "sample")
  x <- merge(x, weights, by = "sample", all.x = TRUE)
  cols <- setdiff(names(pheno), "sample")
  out <- unique(x[, .(animal)])
  for (col in cols) {
    wcol <- if (startsWith(col, "clr_") && "sig_total" %in% names(x)) "sig_total" else "callable_bp"
    d <- x[!is.na(get(col)), .(animal, tissue, v = get(col), w = pmax(get(wcol), 1))]
    if (!nrow(d)) next
    d[, v := v - weighted.mean(v, w), by = tissue]
    a <- d[, .(v = weighted.mean(v, w)), by = animal]
    setnames(a, "v", col)
    out <- merge(out, a, by = "animal", all.x = TRUE)
  }
  tis <- sort(unique(x$tissue))
  cv <- x[, c(list(log10_callable = log10(sum(pmax(callable_bp, 1))), n_tissues = uniqueN(tissue)),
              setNames(lapply(tis, function(t) as.numeric(t %in% tissue)), paste0("has_", tis))),
          by = animal]
  w <- x[, .(callable_bp = sum(callable_bp), n_used = sum(n_used),
             sig_total = if ("sig_total" %in% names(x)) sum(sig_total, na.rm = TRUE) else NA_real_),
         by = animal]
  list(pheno = out, covar = cv, weights = w)
}

#' Founder allele effects at one marker, as contrasts with the first founder
#' (which is 0), from a linear model y ~ covariates + allele probabilities
#' (no kinship term). Returns effect and SE vectors named by founder; NA for
#' alleles absent at the marker.
marker_effects <- function(probs_mk, y, cv) {
  f <- colnames(probs_mk)
  X <- probs_mk[, -1, drop = FALSE]
  d <- data.frame(y = y, X, check.names = FALSE)
  if (!is.null(cv) && ncol(cv)) d <- cbind(d, cv)
  names(d) <- make.names(names(d), unique = TRUE)
  fit <- lm(y ~ ., data = d)
  co <- summary(fit)$coefficients
  nm <- make.names(f[-1])
  eff <- setNames(c(0, rep(NA_real_, length(f) - 1)), f)
  se <- setNames(c(0, rep(NA_real_, length(f) - 1)), f)
  hit <- nm %in% rownames(co)
  eff[-1][hit] <- co[nm[hit], 1]; se[-1][hit] <- co[nm[hit], 2]
  list(eff = eff, se = se)
}

#' Cochran-style heterogeneity of founder allele effects across tissues at
#' one locus. `eff` and `se`: tissue x founder matrices of contrasts with the
#' first founder (column 1 is the reference and ignored). Q sums over the
#' contrasts estimated in >= 2 tissues; df = sum of (tissues - 1). Tissues
#' measured on the same animals are positively correlated, so the test is
#' conservative.
tissue_heterogeneity <- function(eff, se) {
  Q <- 0; df <- 0L
  for (j in seq_len(ncol(eff))[-1]) {
    ok <- is.finite(eff[, j]) & is.finite(se[, j]) & se[, j] > 0
    if (sum(ok) < 2) next
    w <- 1 / se[ok, j]^2
    b <- eff[ok, j]
    Q <- Q + sum(w * (b - sum(w * b) / sum(w))^2)
    df <- df + sum(ok) - 1L
  }
  if (df == 0) return(list(Q = NA_real_, df = NA_integer_, p = NA_real_))
  list(Q = Q, df = df, p = pchisq(Q, df, lower.tail = FALSE))
}

#' Genome-wide significance thresholds for an interaction LOD (full model
#' with `intcovar` minus additive model), by permuting individuals'
#' phenotype, covariates and weights together. With perm_Xsp, separate
#' autosome and X thresholds as in qtl2::scan1perm (alpha split by length).
perm_interaction <- function(pr, y, k, cv, intc, w, n_perm, alpha, map, xsp, cores = 1) {
  is_x <- attr(pr, "is_x_chr")
  chr_of <- rep(names(map), lengths(map))
  n <- nrow(y)
  mA <- mX <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    o <- sample.int(n)
    yy <- y[o, , drop = FALSE]; rownames(yy) <- rownames(y)
    cc <- cv[o, , drop = FALSE]; rownames(cc) <- rownames(cv)
    ii <- intc[o, , drop = FALSE]; rownames(ii) <- rownames(intc)
    ww <- if (is.null(w)) NULL else setNames(w[o], names(w))
    a <- qtl2::scan1(pr, yy, k, addcovar = cc, weights = ww, cores = cores)
    f <- qtl2::scan1(pr, yy, k, addcovar = cc, intcovar = ii, weights = ww, cores = cores)
    d <- f[, 1] - a[, 1]
    xm <- chr_of[match(names(d), unlist(lapply(map, names)))] %in% names(is_x)[is_x]
    mA[i] <- max(d[!xm], 0, na.rm = TRUE)
    mX[i] <- if (any(xm)) max(d[xm], 0, na.rm = TRUE) else NA_real_
  }
  if (xsp && any(is_x)) {
    len <- vapply(map, function(m) diff(range(m)), 0)
    LX <- sum(len[names(is_x)[is_x]]); LA <- sum(len[names(is_x)[!is_x]])
    aA <- 1 - (1 - alpha)^(LA / (LA + LX)); aX <- 1 - (1 - alpha)^(LX / (LA + LX))
    c(A = unname(quantile(mA, 1 - aA)), X = unname(quantile(mX, 1 - aX)))
  } else {
    m <- pmax(mA, mX, na.rm = TRUE)
    t <- unname(quantile(m, 1 - alpha)); c(A = t, X = t)
  }
}

founder_colors <- function(founders) {
  if (length(founders) == 8) return(qtl2::CCcolors)
  setNames(unname(OKABE_ITO[c("blue", "orange")][seq_along(founders)]), founders)
}
