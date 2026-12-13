# r/qtl2 scans of somatic burden and signature exposures for one cohort.
# For every tissue (and all tissues pooled, with tissue as a covariate):
# scan1 with LOCO kinship, scan1perm thresholds (X-specific for DO/CC),
# 1.5-LOD support intervals, and for every significant peak: LOD curve,
# allele effects (BLUPs) and SNP association over the support interval.
suppressPackageStartupMessages({ library(data.table); library(qtl2) })
source(file.path(snakemake@scriptdir, "_common.R"))
source(file.path(snakemake@scriptdir, "..", "..", "R", "mapping.R"))
log <- file(snakemake@log[[1]], open = "wt"); sink(log, type = "message"); sink(log)
p <- snakemake@params
set.seed(1)

samples <- read_samples(snakemake@input$samples)
samples <- samples[cohort == p$cohort]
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

ind_unit <- setNames(samples$genome, samples$sample)
ind_unit <- ind_unit[ind_unit %chin% ap$unit & names(ind_unit) %chin% burden$sample]
gp <- build_genoprobs(ap, ind_unit)
ph <- build_phenotypes(burden[sample %chin% names(ind_unit)],
                       if (!is.null(sbs96)) sbs96[sample %chin% names(ind_unit)] else NULL,
                       if (!is.null(exposures)) exposures[sample %chin% names(ind_unit)] else NULL,
                       primary = unlist(p$primary), count_col = paste0("n_", p$burden_caller))
cv_extra <- ph$covar
if (length(snakemake@input$rna_sbs)) {
  rs <- fread(snakemake@input$rna_sbs, colClasses = list(character = c("sample", "signature")))
  r1 <- rs[signature %in% c("RNA-SBS1", "1"), .(sample, rna_sbs1_frac = frac)]
  cv_extra <- merge(cv_extra, r1, by = "sample", all.x = TRUE)
  cv_extra[is.na(rna_sbs1_frac), rna_sbs1_frac := 0]
}
covar_all <- build_covar(samples[sample %chin% names(ind_unit)], cv_extra)
is_x <- attr(gp$probs, "is_x_chr")
xsp <- any(is_x) && attr(gp$probs, "crosstype") == "do"

tissues <- sort(unique(samples[sample %chin% names(ind_unit), tissue]))
sets <- c(setNames(as.list(tissues), tissues), if (length(tissues) > 1) list(all = tissues))
peaks_all <- list(); lod_all <- list(); thr_all <- list(); inputs <- list()
cols <- founder_colors(gp$founders)
gene_query <- if (nzchar(p$mgi_genes)) create_gene_query_func(p$mgi_genes) else NULL
variant_query <- if (nzchar(p$cc_variants) && length(gp$founders) == 8) create_variant_query_func(p$cc_variants) else NULL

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
  data.frame(chr = g$chr, start = g$start / 1e6, end = g$end / 1e6, strand = g$strand,
             Name = g$Name, stringsAsFactors = FALSE)
}

for (set in names(sets)) {
  ids <- samples[sample %chin% names(ind_unit) & tissue %chin% sets[[set]], sample]
  if (length(ids) < p$min_individuals) {
    message(sprintf("%s: %d individuals < %d, skipped", set, length(ids), p$min_individuals)); next
  }
  pr <- subset(gp$probs, ind = ids)
  k <- calc_kinship(pr, "loco")
  cv <- covar_all[ids, , drop = FALSE]
  cv <- cv[, apply(cv, 2, function(v) length(unique(v)) > 1), drop = FALSE]
  pm <- as.matrix(ph$pheno[match(ids, sample), -1, with = FALSE]); rownames(pm) <- ids
  pm <- pm[, colSums(!is.na(pm)) >= p$min_individuals & apply(pm, 2, function(v) length(unique(na.omit(v))) > 1), drop = FALSE]
  inputs[[set]] <- list(genoprobs = pr, map = gp$map, pheno = pm, covar = cv, kinship_loco = k,
                        weights = ph$weights[match(ids, sample)], class = ph$class[colnames(pm)])
  for (col in colnames(pm)) {
    w <- NULL
    if (startsWith(col, "clr_") && "sig_total" %in% names(ph$weights))
      w <- setNames(pmax(ph$weights[match(ids, sample), sig_total], 1), ids)
    y <- pm[, col, drop = FALSE]
    out <- scan1(pr, y, k, addcovar = if (ncol(cv)) cv else NULL, weights = w)
    perm <- scan1perm(pr, y, k, addcovar = if (ncol(cv)) cv else NULL, weights = w,
                      n_perm = p$n_perm, perm_Xsp = xsp,
                      chr_lengths = if (xsp) chr_lengths(gp$map) else NULL)
    thr <- summary(perm, alpha = p$alpha)
    thrA <- if (xsp) thr$A[1] else thr[1]
    thrX <- if (xsp) thr$X[1] else thrA
    thr_all[[length(thr_all) + 1]] <- data.table(set = set, phenotype = col, class = ph$class[[col]],
                                                 threshold_A = thrA, threshold_X = thrX, n = sum(!is.na(y)))
    lod_all[[length(lod_all) + 1]] <- data.table(set = set, phenotype = col, marker = rownames(out),
                                                 lod = out[, 1])
    pk <- rbind(
      find_peaks(subset(out, gp$map, chr = names(is_x)[!is_x]), gp$map, threshold = thrA, drop = p$drop),
      if (any(is_x)) find_peaks(subset(out, gp$map, chr = names(is_x)[is_x]), gp$map, threshold = thrX, drop = p$drop)
    )
    if (is.null(pk) || !nrow(pk)) next
    for (i in seq_len(nrow(pk))) {
      chr <- as.character(pk$chr[i]); stem <- sprintf("%s_%s_chr%s_%.2f", set, col, chr, pk$pos[i])
      f_lod <- file.path(outdir, paste0(stem, "_lod.png"))
      png(f_lod, width = 1800, height = 900, res = 200)
      plot_scan1(out, gp$map, lodcolumn = 1, col = OKABE_ITO[["blue"]], main = paste(set, col))
      abline(h = thrA, lty = 2, col = OKABE_ITO[["vermillion"]])
      dev.off()
      f_eff <- file.path(outdir, paste0(stem, "_effects.png"))
      blup <- scan1blup(pr[, chr], y, k[[chr]], addcovar = if (ncol(cv)) cv else NULL)
      png(f_eff, width = 1800, height = 1400, res = 200)
      if (length(gp$founders) == 8) {
        plot_coefCC(blup, gp$map[chr], scan1_output = subset(out, gp$map, chr = chr), main = paste(set, col))
      } else {
        plot_coef(blup, gp$map[chr], columns = seq_along(gp$founders), col = cols,
                  scan1_output = subset(out, gp$map, chr = chr), main = paste(set, col),
                  legend = "topleft")
      }
      dev.off()
      f_snp <- NA_character_; top_snp <- NA_character_; top_snp_lod <- NA_real_
      if (length(gp$founders) == 2) {
        # Two-founder RI (BXD): every D-allele SNP has the same strain
        # distribution, so its association equals the LOD interpolated
        # between flanking markers (scan1snps needs >= 3 strains).
        si <- snpinfo_from_founders(chr, pk$ci_lo[i], pk$ci_hi[i])
        if (!is.null(si)) {
          o <- subset(out, gp$map, chr = chr)
          si$lod <- approx(gp$map[[chr]][rownames(o)], o[, 1], xout = si$pos, rule = 2)$y
          f_snp <- file.path(outdir, paste0(stem, "_snps.png"))
          genes <- tryCatch(gene_table(chr, pk$ci_lo[i], pk$ci_hi[i]), error = function(e) NULL)
          png(f_snp, width = 1800, height = 1400, res = 200)
          layout(matrix(1:2, ncol = 1), heights = c(3, 1.4)); par(mar = c(1, 4, 3, 1))
          plot(si$pos, si$lod, pch = 16, cex = 0.6, col = OKABE_ITO[["blue"]], xlab = "",
               ylab = "LOD", main = paste(set, col, "- DBA/2J SNPs in the support interval"),
               xlim = c(pk$ci_lo[i], pk$ci_hi[i]))
          abline(h = max(si$lod) - p$drop, lty = 2, col = OKABE_ITO[["vermillion"]])
          par(mar = c(4, 4, 0.5, 1))
          plot(NA, xlim = c(pk$ci_lo[i], pk$ci_hi[i]), ylim = c(0, 1), yaxt = "n", ylab = "",
               xlab = sprintf("Chr %s position (Mb)", chr))
          if (!is.null(genes) && nrow(genes)) {
            gy <- seq(0.15, 0.85, length.out = max(2, nrow(genes)))[seq_len(nrow(genes))]
            segments(genes$start, gy, genes$end, gy, lwd = 3, col = OKABE_ITO[["black"]])
            text((genes$start + genes$end) / 2, gy + 0.07, genes$Name, cex = 0.6)
          }
          dev.off()
          j <- which.max(si$lod); top_snp <- si$snp_id[j]; top_snp_lod <- si$lod[j]
        }
        s_out <- NULL
      } else s_out <- tryCatch({
        if (!is.null(variant_query)) {
          scan1snps(pr, gp$map, y, k[[chr]], addcovar = if (ncol(cv)) cv else NULL, weights = w,
                    query_func = variant_query, chr = chr, start = pk$ci_lo[i], end = pk$ci_hi[i],
                    keep_all_snps = TRUE)
        } else {
          si <- snpinfo_from_founders(chr, pk$ci_lo[i], pk$ci_hi[i])
          if (is.null(si)) NULL else
            scan1snps(pr, gp$map, y, k[[chr]], addcovar = if (ncol(cv)) cv else NULL, weights = w,
                      snpinfo = si, keep_all_snps = TRUE)
        }
      }, error = function(e) { message("scan1snps failed: ", conditionMessage(e)); NULL })
      if (!is.null(s_out) && nrow(s_out$lod)) {
        f_snp <- file.path(outdir, paste0(stem, "_snps.png"))
        genes <- tryCatch(gene_table(chr, pk$ci_lo[i], pk$ci_hi[i]), error = function(e) NULL)
        png(f_snp, width = 1800, height = 1400, res = 200)
        if (!is.null(genes) && nrow(genes)) {
          plot_snpasso(s_out$lod, s_out$snpinfo, genes = genes, drop_hilit = p$drop,
                       main = paste(set, col))
        } else {
          plot_snpasso(s_out$lod, s_out$snpinfo, drop_hilit = p$drop, main = paste(set, col))
        }
        dev.off()
        j <- which.max(s_out$lod[, 1])
        top_snp <- rownames(s_out$lod)[j]; top_snp_lod <- s_out$lod[j, 1]
      }
      peaks_all[[length(peaks_all) + 1]] <- data.table(
        set = set, phenotype = col, class = ph$class[[col]], chr = chr, pos_mb = pk$pos[i],
        lod = pk$lod[i], ci_lo_mb = pk$ci_lo[i], ci_hi_mb = pk$ci_hi[i],
        threshold = if (chr == "X") thrX else thrA, alpha = p$alpha, n_perm = p$n_perm,
        top_snp = top_snp, top_snp_lod = top_snp_lod,
        lod_plot = basename(f_lod), effects_plot = basename(f_eff),
        snp_plot = if (is.na(f_snp)) NA_character_ else basename(f_snp))
    }
  }
}

empty_peaks <- data.table(set = character(), phenotype = character(), class = character(), chr = character(),
                          pos_mb = numeric(), lod = numeric(), ci_lo_mb = numeric(), ci_hi_mb = numeric(),
                          threshold = numeric(), alpha = numeric(), n_perm = integer(), top_snp = character(),
                          top_snp_lod = numeric(), lod_plot = character(), effects_plot = character(),
                          snp_plot = character())
peaks <- if (length(peaks_all)) rbindlist(peaks_all) else empty_peaks
fwrite(peaks, snakemake@output$peaks, sep = "\t")
fwrite(if (length(thr_all)) rbindlist(thr_all) else data.table(), snakemake@output$thresholds, sep = "\t")
fwrite(if (length(lod_all)) rbindlist(lod_all) else data.table(), snakemake@output$lod, sep = "\t")
saveRDS(inputs, snakemake@output$inputs)
message(sprintf("%d significant peaks (%d primary)", nrow(peaks), sum(peaks$class == "primary")))
sink(type = "message"); sink()
