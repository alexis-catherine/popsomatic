# r/qtl2 scans of somatic burden and signature exposures for one cohort.
#
# Scopes: one scan per tissue (individuals = samples of that tissue), and,
# when the cohort has several tissues, a combined scan with one row per
# animal (tissue-centred phenotypes averaged over the animal's tissues; see
# combined_phenotypes() and notes.txt).
#
# Models, each with its own permutation threshold (X-specific for DO/CC):
#   additive        : sex, diet, age, callable bp (+ RNA-SBS1) as additive covariates
#   sex_interactive : LOD(full with intcovar = sex) - LOD(additive); peaks get
#                     sex-stratified allele effects. Skipped for single-sex sets.
#   age_interactive : the same with age (optional, qtl2.age_interaction).
# Every significant peak gets a LOD plot, allele effects (BLUPs) and SNP
# association over the support interval. Combined peaks also get the
# tissue-specific allele effects side by side with a heterogeneity test.
suppressPackageStartupMessages({ library(data.table); library(qtl2) })
source(file.path(snakemake@scriptdir, "_common.R"))
source(file.path(snakemake@scriptdir, "..", "..", "R", "mapping.R"))
log <- file(snakemake@log[[1]], open = "wt"); sink(log, type = "message"); sink(log)
p <- snakemake@params
# scan1 / scan1perm run in parallel over the job's threads (genome scans with
# a LOCO kinship on an 8-founder grid take hours per phenotype single-threaded)
cores <- max(1L, tryCatch(as.integer(snakemake@threads), error = function(e) 1L), na.rm = TRUE)
set.seed(1)
notes <- character()
note <- function(...) { s <- sprintf(...); message(s); notes <<- c(notes, s) }

samples <- read_samples(snakemake@input$samples)
samples <- samples[cohort == p$cohort & !sample %chin% excluded_samples(p)]
if (!"age" %in% names(samples)) samples[, age := NA_character_]
burden <- fread(snakemake@input$burden, colClasses = list(character = "sample"))
sbs96 <- if (length(snakemake@input$sbs96)) fread(snakemake@input$sbs96, colClasses = list(character = c("sample", "channel"))) else NULL
exposures <- if (length(snakemake@input$exposures)) fread(snakemake@input$exposures, colClasses = list(character = c("sample", "signature"))) else NULL
ap <- fread(snakemake@input$alleleprobs, colClasses = list(character = c("unit", "marker", "chrom")))
fsnp <- if (length(snakemake@input$founder_snps) && file.size(snakemake@input$founder_snps) > 0)
  fread(snakemake@input$founder_snps, colClasses = list(character = "chrom")) else NULL
genes_bed <- fread(snakemake@input$genes, header = FALSE, sep = "\t",
                   col.names = c("chr", "start", "end", "gene_id", "Name", "strand", "biotype"),
                   colClasses = list(character = c(1, 4:7)))
outdir <- snakemake@output$plots
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

samples <- samples[genome %chin% ap$unit & sample %chin% burden$sample]
ind_unit <- setNames(samples$genome, samples$sample)
gp <- build_genoprobs(ap, ind_unit)
ph <- build_phenotypes(burden[sample %chin% samples$sample],
                       if (!is.null(sbs96)) sbs96[sample %chin% samples$sample] else NULL,
                       if (!is.null(exposures)) exposures[sample %chin% samples$sample] else NULL,
                       primary = unlist(p$primary), count_col = paste0("n_", p$burden_caller))
cv_extra <- ph$covar
for (ph_name in setdiff(unlist(p$primary), names(ph$pheno))) {
  why <- if (startsWith(ph_name, "clr_")) {
    if (is.null(exposures)) "no signature exposures (signatures.enabled: false)"
    else "signature not among the assigned exposures"
  } else if (ph_name == "frac_CA") {
    "no SBS96 matrix (signatures.enabled: false)"
  } else "not a phenotype this workflow builds"
  note("primary phenotype %s not scanned: %s", ph_name, why)
}
if (length(snakemake@input$rna_sbs)) {
  rs <- fread(snakemake@input$rna_sbs, colClasses = list(character = c("sample", "signature")))
  r1 <- rs[signature %in% c("RNA-SBS1", "1"), .(sample, rna_sbs1_frac = frac)]
  cv_extra <- merge(cv_extra, r1, by = "sample", all.x = TRUE)
  cv_extra[is.na(rna_sbs1_frac), rna_sbs1_frac := 0]
}
is_x <- attr(gp$probs, "is_x_chr")
xsp <- any(is_x) && attr(gp$probs, "crosstype") == "do"
cols <- founder_colors(gp$founders)
gene_query <- if (nzchar(p$mgi_genes)) create_gene_query_func(p$mgi_genes) else NULL
variant_query <- if (nzchar(p$cc_variants) && length(gp$founders) == 8) create_variant_query_func(p$cc_variants) else NULL
tis_cols <- setNames(unname(OKABE_ITO[c("blue", "orange", "green", "vermillion", "purple", "skyblue",
                                        "yellow", "black")]), NULL)

snpinfo_from_founders <- function(chr, lo, hi) {
  if (is.null(fsnp)) return(NULL)
  s <- fsnp[chrom == chr & pos / 1e6 >= lo & pos / 1e6 <= hi]
  if (!nrow(s)) return(NULL)
  bits <- 2^(seq_along(gp$founders) - 1)
  alt <- as.matrix(s[, gp$founders[gp$founders %in% names(s)], with = FALSE])
  full <- matrix(0, nrow(s), length(gp$founders), dimnames = list(NULL, gp$founders))
  full[, colnames(alt)] <- alt
  sdp <- as.integer(full %*% bits)
  ok <- sdp > 0 & sdp < sum(bits)
  if (!any(ok)) return(NULL)
  data.frame(snp_id = sprintf("%s_%d", chr, s$pos[ok]), chr = chr, pos = s$pos[ok] / 1e6,
             alleles = paste0(s$ref[ok], "|", s$alt[ok]), sdp = sdp[ok], stringsAsFactors = FALSE)
}
gene_table <- function(ch, lo, hi) {
  if (!is.null(gene_query)) return(gene_query(ch, lo, hi))
  g <- genes_bed[chr == ch & end / 1e6 >= lo & start / 1e6 <= hi]
  if (!nrow(g)) return(NULL)
  # qtl2's plot_genes() needs `stop`; `end` is kept for the BXD plot
  data.frame(chr = g$chr, start = g$start / 1e6, end = g$end / 1e6, stop = g$end / 1e6,
             strand = g$strand, Name = g$Name, stringsAsFactors = FALSE)
}
nz <- function(cv) if (ncol(cv)) cv else NULL
plot_effects <- function(blup, chr, out = NULL, main = "") {
  if (length(gp$founders) == 8) {
    if (is.null(out)) plot_coefCC(blup, gp$map[chr], main = main)
    else plot_coefCC(blup, gp$map[chr], scan1_output = subset(out, gp$map, chr = chr), main = main)
  } else {
    if (is.null(out)) plot_coef(blup, gp$map[chr], columns = seq_along(gp$founders), col = cols,
                                main = main, legend = "topleft")
    else plot_coef(blup, gp$map[chr], columns = seq_along(gp$founders), col = cols,
                   scan1_output = subset(out, gp$map, chr = chr), main = main, legend = "topleft")
  }
}

#' SNP association over a support interval; returns plot file, top SNP, LOD.
snp_assoc <- function(pr, y, k, cv, w, out, chr, lo, hi, stem, main) {
  f_snp <- NA_character_; top_snp <- NA_character_; top_lod <- NA_real_
  if (length(gp$founders) == 2) {
    # Two-founder RI (BXD): every D-allele SNP has the same strain
    # distribution, so its association equals the LOD interpolated between
    # flanking markers (scan1snps needs >= 3 strains).
    si <- snpinfo_from_founders(chr, lo, hi)
    if (!is.null(si)) {
      o <- subset(out, gp$map, chr = chr)
      si$lod <- approx(gp$map[[chr]][rownames(o)], o[, 1], xout = si$pos, rule = 2)$y
      f_snp <- file.path(outdir, paste0(stem, "_snps.png"))
      genes <- tryCatch(gene_table(chr, lo, hi), error = function(e) NULL)
      png(f_snp, width = 1800, height = 1400, res = 200)
      layout(matrix(1:2, ncol = 1), heights = c(3, 1.4)); par(mar = c(1, 4, 3, 1))
      plot(si$pos, si$lod, pch = 16, cex = 0.6, col = OKABE_ITO[["blue"]], xlab = "",
           ylab = "LOD", main = paste(main, "- DBA/2J SNPs in the support interval"), xlim = c(lo, hi))
      abline(h = max(si$lod) - p$drop, lty = 2, col = OKABE_ITO[["vermillion"]])
      par(mar = c(4, 4, 0.5, 1))
      plot(NA, xlim = c(lo, hi), ylim = c(0, 1), yaxt = "n", ylab = "",
           xlab = sprintf("Chr %s position (Mb)", chr))
      if (!is.null(genes) && nrow(genes)) {
        gy <- seq(0.15, 0.85, length.out = max(2, nrow(genes)))[seq_len(nrow(genes))]
        segments(genes$start, gy, genes$end, gy, lwd = 3, col = OKABE_ITO[["black"]])
        text((genes$start + genes$end) / 2, gy + 0.07, genes$Name, cex = 0.6)
      }
      dev.off()
      j <- which.max(si$lod); top_snp <- si$snp_id[j]; top_lod <- si$lod[j]
    }
    return(list(f = f_snp, top = top_snp, lod = top_lod))
  }
  s_out <- tryCatch({
    if (!is.null(variant_query)) {
      scan1snps(pr, gp$map, y, k[[chr]], addcovar = nz(cv), weights = w, query_func = variant_query,
                chr = chr, start = lo, end = hi, keep_all_snps = TRUE)
    } else {
      si <- snpinfo_from_founders(chr, lo, hi)
      if (is.null(si)) NULL else
        scan1snps(pr, gp$map, y, k[[chr]], addcovar = nz(cv), weights = w, snpinfo = si,
                  keep_all_snps = TRUE)
    }
  }, error = function(e) { message("scan1snps failed: ", conditionMessage(e)); NULL })
  if (!is.null(s_out) && nrow(s_out$lod)) {
    f_snp <- file.path(outdir, paste0(stem, "_snps.png"))
    genes <- tryCatch(gene_table(chr, lo, hi), error = function(e) NULL)
    png(f_snp, width = 1800, height = 1400, res = 200)
    # a plotting error must not lose the scans before it (hours for DO / CC)
    ok <- tryCatch({
      if (!is.null(genes) && nrow(genes)) {
        plot_snpasso(s_out$lod, s_out$snpinfo, genes = genes, drop_hilit = p$drop, main = main)
      } else plot_snpasso(s_out$lod, s_out$snpinfo, drop_hilit = p$drop, main = main)
      TRUE
    }, error = function(e) { message("SNP association plot failed: ", conditionMessage(e)); FALSE })
    dev.off()
    if (!ok) f_snp <- NA_character_
    j <- which.max(s_out$lod[, 1]); top_snp <- rownames(s_out$lod)[j]; top_lod <- s_out$lod[j, 1]
  }
  list(f = f_snp, top = top_snp, lod = top_lod)
}

find_all_peaks <- function(out, thr) {
  rbind(
    find_peaks(subset(out, gp$map, chr = names(is_x)[!is_x]), gp$map, threshold = thr[["A"]], drop = p$drop),
    if (any(is_x)) find_peaks(subset(out, gp$map, chr = names(is_x)[is_x]), gp$map, threshold = thr[["X"]], drop = p$drop)
  )
}

# ---------------------------------------------------------------------------
# Scopes
# ---------------------------------------------------------------------------
cov_cols <- c("sample", "sex", "diet", "tissue", "age")
scopes <- list()
tissues <- sort(unique(samples$tissue))
for (t in tissues) {
  ids <- samples[tissue == t, sample]
  cv <- build_covar(samples[sample %chin% ids, ..cov_cols], cv_extra[sample %chin% ids], quiet = TRUE)
  pm <- as.matrix(ph$pheno[match(ids, sample), -1, with = FALSE]); rownames(pm) <- ids
  w <- ph$weights[match(ids, sample)]
  scopes[[t]] <- list(ids = ids, pr = subset(gp$probs, ind = ids), cv = cv, pm = pm,
                      w_sig = if ("sig_total" %in% names(w)) setNames(pmax(w$sig_total, 1), ids) else NULL,
                      strata = samples[match(ids, sample), .(id = sample, sex, age)])
}
if (length(tissues) > 1) {
  # Combined scope: one row per animal.
  cp <- combined_phenotypes(ph$pheno, samples, ph$weights)
  an <- unique(samples[, .(animal, genome, sex, diet, age)], by = "animal")
  an <- an[animal %chin% cp$pheno$animal]
  ids <- an$animal
  cv_an <- copy(cp$covar)
  if ("rna_sbs1_frac" %in% names(cv_extra)) {
    r <- merge(samples[, .(sample, animal)], cv_extra[, .(sample, rna_sbs1_frac)], by = "sample")
    cv_an <- merge(cv_an, r[, .(rna_sbs1_frac = mean(rna_sbs1_frac)), by = animal], by = "animal")
  }
  cv <- build_covar(an[, .(animal, sex, diet, age)], cv_an, id_col = "animal", quiet = TRUE)
  pm <- as.matrix(cp$pheno[match(ids, animal), -1, with = FALSE]); rownames(pm) <- ids
  gp_an <- build_genoprobs(ap, setNames(an$genome, an$animal))
  scopes[["combined"]] <- list(ids = ids, pr = gp_an$probs, cv = cv, pm = pm,
                               w_sig = if (!all(is.na(cp$weights$sig_total)))
                                 setNames(pmax(cp$weights[match(ids, animal), sig_total], 1), ids) else NULL,
                               strata = an[, .(id = animal, sex, age)])
  notes <- c(notes, paste(
    "Combined scope: one row per animal. Each phenotype is centred on its tissue mean",
    "(weighted by callable bp, or by mutation count for signature CLRs), then averaged over",
    "the animal's tissues with the same weights. Covariates add log10 total callable bp, the",
    "number of tissues and one indicator per tissue present. At each combined peak, the",
    "founder allele effects in each tissue (linear model at the peak marker, same covariates,",
    "no kinship; contrasts with the first founder) are shown side by side. Heterogeneity is",
    "Cochran's Q over those contrasts (df = sum of tissues - 1 per contrast); it treats tissues",
    "as independent, which is conservative because tissues of one animal are positively correlated."))
}

peaks_all <- list(); lod_all <- list(); thr_all <- list(); inputs <- list()

for (scope in names(scopes)) {
  S <- scopes[[scope]]
  if (length(S$ids) < p$min_individuals) {
    note("%s: %d individuals < %d, skipped", scope, length(S$ids), p$min_individuals); next
  }
  pr <- S$pr
  k <- calc_kinship(pr, "loco")
  cv <- S$cv
  pm <- S$pm[, colSums(!is.na(S$pm)) >= p$min_individuals &
               apply(S$pm, 2, function(v) length(unique(na.omit(v))) > 1), drop = FALSE]
  for (col in setdiff(colnames(S$pm), colnames(pm))) {
    note("%s: %s not scanned (fewer than %d non-missing values or constant)",
         scope, col, p$min_individuals)
  }
  sex_col <- attr(cv, "sex_col"); age_col <- attr(cv, "age_col")
  # interaction models need both groups well represented
  sex_ok <- FALSE
  if (isTRUE(p$sex_interaction)) {
    tab <- table(S$strata$sex)
    if (is.na(sex_col) || length(tab) < 2) {
      note("%s: single-sex set (%s), sex terms skipped", scope, paste(names(tab), collapse = ","))
    } else if (min(tab) < p$min_per_stratum) {
      note("%s: fewer than %d individuals of one sex, sex interaction skipped", scope, p$min_per_stratum)
    } else sex_ok <- TRUE
  }
  age_ok <- FALSE
  if (isTRUE(p$age_interaction)) {
    if (is.na(age_col)) note("%s: one age or no age column, age interaction skipped", scope)
    else age_ok <- TRUE
  }
  if (is.na(age_col)) note("%s: age not used as a covariate (single age or not given)", scope)
  inputs[[scope]] <- list(genoprobs = pr, map = gp$map, pheno = pm, covar = cv, kinship_loco = k,
                          class = ph$class[colnames(pm)])
  for (col in colnames(pm)) {
    w <- if (startsWith(col, "clr_")) S$w_sig else NULL
    y <- pm[, col, drop = FALSE]
    keep <- !is.na(y[, 1]); ids_c <- rownames(y)[keep]
    y <- y[keep, , drop = FALSE]
    cvc <- cv[ids_c, , drop = FALSE]; prc <- subset(pr, ind = ids_c)
    kc <- lapply(k, function(m) m[ids_c, ids_c]); attributes(kc) <- attributes(k)
    wc <- if (is.null(w)) NULL else w[ids_c]
    t0 <- Sys.time()
    out <- scan1(prc, y, kc, addcovar = nz(cvc), weights = wc, cores = cores)
    perm <- scan1perm(prc, y, kc, addcovar = nz(cvc), weights = wc, n_perm = p$n_perm,
                      perm_Xsp = xsp, chr_lengths = if (xsp) chr_lengths(gp$map) else NULL, cores = cores)
    message(sprintf("%s %s: additive scan + %d permutations, n = %d, %.1f min", scope, col, p$n_perm,
                    nrow(y), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    ts <- summary(perm, alpha = p$alpha)
    thr <- c(A = if (xsp) ts$A[1] else ts[1], X = if (xsp) ts$X[1] else ts[1])
    models <- list(additive = list(lod = out, thr = thr, int = NULL))
    for (m in c(if (sex_ok) "sex", if (age_ok) "age")) {
      icol <- if (m == "sex") sex_col else age_col
      intc <- cvc[, icol, drop = FALSE]
      t0 <- Sys.time()
      full <- scan1(prc, y, kc, addcovar = nz(cvc), intcovar = intc, weights = wc, cores = cores)
      d <- full - out
      ti <- perm_interaction(prc, y, kc, cvc, intc, wc, p$n_perm_int, p$alpha, gp$map, xsp, cores = cores)
      message(sprintf("%s %s: %s interaction + %d permutations, %.1f min", scope, col, m, p$n_perm_int,
                      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      models[[paste0(m, "_interactive")]] <- list(lod = d, thr = ti, int = m, full = full)
    }
    for (mname in names(models)) {
      M <- models[[mname]]
      thr_all[[length(thr_all) + 1]] <- data.table(scope = scope, phenotype = col, model = mname,
                                                   class = ph$class[[col]], threshold_A = M$thr[["A"]],
                                                   threshold_X = M$thr[["X"]], n = nrow(y))
      lod_all[[length(lod_all) + 1]] <- data.table(scope = scope, phenotype = col, model = mname,
                                                   marker = rownames(M$lod), lod = M$lod[, 1])
      # genome-wide scan, written whether or not anything is significant
      f_gw <- file.path(outdir, sprintf("%s_%s_%s_genome_lod.png", scope, col, mname))
      png(f_gw, width = 2000, height = 900, res = 200)
      ymax <- max(c(M$lod[, 1], M$thr), na.rm = TRUE)
      plot_scan1(M$lod, gp$map, lodcolumn = 1, col = OKABE_ITO[["blue"]],
                 ylim = c(0, if (is.finite(ymax) && ymax > 0) ymax * 1.05 else 1),
                 main = sprintf("%s %s (%s), n = %d", scope, col, mname, nrow(y)),
                 ylab = if (is.null(M$int)) "LOD" else "LOD (full - additive)")
      abline(h = M$thr[["A"]], lty = 2, col = OKABE_ITO[["vermillion"]])
      if (xsp) abline(h = M$thr[["X"]], lty = 3, col = OKABE_ITO[["vermillion"]])
      legend("topright", bty = "n", lty = c(2, if (xsp) 3), col = OKABE_ITO[["vermillion"]],
             legend = c(sprintf("alpha = %.2f threshold%s", p$alpha, if (xsp) " (autosomes)" else ""),
                        if (xsp) "X threshold"), cex = 0.8)
      dev.off()
      thr_all[[length(thr_all)]][, `:=`(max_lod = max(M$lod[, 1], na.rm = TRUE),
                                        genome_plot = basename(f_gw))]
      pk <- find_all_peaks(M$lod, M$thr)
      if (is.null(pk) || !nrow(pk)) next
      for (i in seq_len(nrow(pk))) {
        chr <- as.character(pk$chr[i])
        stem <- sprintf("%s_%s_%s_chr%s_%.2f", scope, col, mname, chr, pk$pos[i])
        main <- sprintf("%s %s (%s)", scope, col, mname)
        f_lod <- file.path(outdir, paste0(stem, "_lod.png"))
        png(f_lod, width = 1800, height = 900, res = 200)
        plot_scan1(M$lod, gp$map, lodcolumn = 1, col = OKABE_ITO[["blue"]], main = main,
                   ylab = if (is.null(M$int)) "LOD" else "LOD (full - additive)")
        abline(h = if (chr == "X") M$thr[["X"]] else M$thr[["A"]], lty = 2, col = OKABE_ITO[["vermillion"]])
        dev.off()
        f_eff <- file.path(outdir, paste0(stem, "_effects.png"))
        if (is.null(M$int)) {
          blup <- scan1blup(prc[, chr], y, kc[[chr]], addcovar = nz(cvc))
          png(f_eff, width = 1800, height = 1400, res = 200)
          plot_effects(blup, chr, out, main)
          dev.off()
        } else {
          # stratified allele effects: one panel per sex (or per age group)
          icol <- if (M$int == "sex") sex_col else age_col
          grp <- S$strata[match(ids_c, id)][[M$int]]
          if (M$int == "age" && length(unique(grp)) > 4)
            grp <- as.character(cut(as.numeric(grp), breaks = unique(quantile(as.numeric(grp), c(0, .5, 1))),
                                    include.lowest = TRUE))
          lv <- sort(unique(grp))
          bl <- list()
          for (g in lv) {
            gi <- ids_c[grp == g]
            if (length(gi) < p$min_per_stratum) next
            cg <- cvc[gi, setdiff(colnames(cvc), icol), drop = FALSE]
            cg <- cg[, apply(cg, 2, function(v) length(unique(v)) > 1), drop = FALSE]
            bl[[g]] <- tryCatch(scan1blup(prc[gi, chr], y[gi, , drop = FALSE], kc[[chr]][gi, gi],
                                          addcovar = nz(cg)), error = function(e) NULL)
          }
          yv <- unlist(lapply(bl, function(b) if (is.null(b)) NULL else b[, gp$founders]))
          yl <- if (any(is.finite(yv))) range(yv[is.finite(yv)]) else NULL
          png(f_eff, width = 1400 * length(lv), height = 1100, res = 200)
          par(mfrow = c(1, length(lv)))
          for (g in lv) {
            n_g <- sum(grp == g)
            if (is.null(bl[[g]])) { plot.new(); title(sprintf("%s = %s: n = %d, not fitted", M$int, g, n_g)); next }
            if (length(gp$founders) == 8) plot_coefCC(bl[[g]], gp$map[chr], ylim = yl,
                                                      main = sprintf("%s = %s (n = %d)", M$int, g, n_g))
            else plot_coef(bl[[g]], gp$map[chr], columns = seq_along(gp$founders), col = cols, ylim = yl,
                           main = sprintf("%s = %s (n = %d)", M$int, g, n_g), legend = "topleft")
          }
          dev.off()
        }
        sa <- snp_assoc(prc, y, kc, cvc, wc, if (is.null(M$int)) out else M$full, chr,
                        pk$ci_lo[i], pk$ci_hi[i], stem, main)
        het <- list(Q = NA_real_, df = NA_integer_, p = NA_real_); f_tis <- NA_character_
        tis_lod <- NA_character_
        if (scope == "combined" && is.null(M$int)) {
          # tissue-specific allele effects at the combined peak
          mk <- names(gp$map[[chr]])[which.min(abs(gp$map[[chr]] - pk$pos[i]))]
          eff <- se <- NULL; lods <- c()
          for (t in tissues) {
            T_ <- scopes[[t]]
            if (!col %in% colnames(T_$pm)) next
            yt <- T_$pm[, col, drop = FALSE]; yt <- yt[!is.na(yt[, 1]), , drop = FALSE]
            if (nrow(yt) < p$min_per_stratum) next
            ct <- T_$cv[rownames(yt), , drop = FALSE]
            ct <- ct[, apply(ct, 2, function(v) length(unique(v)) > 1), drop = FALSE]
            prt <- subset(T_$pr, ind = rownames(yt))[, chr]
            ktt <- calc_kinship(subset(T_$pr, ind = rownames(yt)), "loco")[[chr]]
            lods[t] <- tryCatch(scan1(prt, yt, ktt, addcovar = nz(ct))[mk, 1], error = function(e) NA_real_)
            me <- tryCatch(marker_effects(prt[[chr]][rownames(yt), , mk], yt[, 1], ct),
                           error = function(e) NULL)
            if (is.null(me)) next
            eff <- rbind(eff, me$eff); se <- rbind(se, me$se)
            rownames(eff)[nrow(eff)] <- t; rownames(se)[nrow(se)] <- t
          }
          tis_lod <- paste(sprintf("%s:%.2f", names(lods), lods), collapse = ";")
          if (!is.null(eff) && nrow(eff) >= 2) {
            het <- tissue_heterogeneity(eff, se)
            f_tis <- file.path(outdir, paste0(stem, "_tissue_effects.png"))
            png(f_tis, width = 1800, height = 1100, res = 200)
            nf <- length(gp$founders); nt <- nrow(eff)
            off <- seq(-0.25, 0.25, length.out = nt)
            yv <- c(eff, eff - se, eff + se); yv <- yv[is.finite(yv)]
            plot(NA, xlim = c(0.5, nf + 0.5), ylim = if (length(yv)) range(yv) else c(-1, 1),
                 xaxt = "n", xlab = "Founder allele", ylab = paste("Effect vs", gp$founders[1], "(+/- SE)"),
                 main = sprintf("%s chr%s %.2f Mb by tissue: Q = %.1f, df = %s, p = %.2g",
                                col, chr, pk$pos[i], het$Q, het$df, het$p))
            axis(1, at = seq_len(nf), labels = gp$founders)
            abline(h = 0, col = "grey70")
            for (j in seq_len(nt)) {
              x <- seq_len(nf) + off[j]
              s_ok <- is.finite(se[j, ]) & se[j, ] > 0
              if (any(s_ok)) arrows(x[s_ok], eff[j, s_ok] - se[j, s_ok], x[s_ok], eff[j, s_ok] + se[j, s_ok],
                                    angle = 90, code = 3, length = 0.02, col = tis_cols[j])
              points(x, eff[j, ], pch = 16, col = tis_cols[j])
            }
            legend("topleft", legend = rownames(eff), col = tis_cols[seq_len(nt)], pch = 16, bty = "n", cex = 0.8)
            dev.off()
          }
        }
        peaks_all[[length(peaks_all) + 1]] <- data.table(
          scope = scope, phenotype = col, model = mname, class = ph$class[[col]], chr = chr,
          pos_mb = pk$pos[i], lod = pk$lod[i], ci_lo_mb = pk$ci_lo[i], ci_hi_mb = pk$ci_hi[i],
          threshold = if (chr == "X") M$thr[["X"]] else M$thr[["A"]], alpha = p$alpha,
          n_perm = if (is.null(M$int)) p$n_perm else p$n_perm_int, n = nrow(y),
          top_snp = sa$top, top_snp_lod = sa$lod,
          tissue_lods = tis_lod, het_Q = het$Q, het_df = het$df, het_p = het$p,
          lod_plot = basename(f_lod), effects_plot = basename(f_eff),
          snp_plot = if (is.na(sa$f)) NA_character_ else basename(sa$f),
          tissue_effects_plot = if (is.na(f_tis)) NA_character_ else basename(f_tis))
      }
    }
  }
}

empty_peaks <- data.table(scope = character(), phenotype = character(), model = character(),
                          class = character(), chr = character(), pos_mb = numeric(), lod = numeric(),
                          ci_lo_mb = numeric(), ci_hi_mb = numeric(), threshold = numeric(),
                          alpha = numeric(), n_perm = integer(), n = integer(), top_snp = character(),
                          top_snp_lod = numeric(), tissue_lods = character(), het_Q = numeric(),
                          het_df = integer(), het_p = numeric(), lod_plot = character(),
                          effects_plot = character(), snp_plot = character(),
                          tissue_effects_plot = character())
peaks <- if (length(peaks_all)) rbindlist(peaks_all) else empty_peaks
fwrite(peaks, snakemake@output$peaks, sep = "\t")
fwrite(if (length(thr_all)) rbindlist(thr_all) else data.table(), snakemake@output$thresholds, sep = "\t")
fwrite(if (length(lod_all)) rbindlist(lod_all) else data.table(), snakemake@output$lod, sep = "\t")
saveRDS(inputs, snakemake@output$inputs)
writeLines(c(sprintf("qtl2 mapping notes for %s", p$cohort), "", unique(notes)), snakemake@output$notes)
message(sprintf("%d significant peaks (%d primary)", nrow(peaks), sum(peaks$class == "primary")))
sink(type = "message"); sink()
