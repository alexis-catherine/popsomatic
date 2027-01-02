# Unit tests for R/popsomatic.R. Run: Rscript tests/r/test_popsomatic.R
source("R/popsomatic.R")
ok <- 0L
check <- function(cond, msg) {
  if (!isTRUE(cond)) stop("FAILED: ", msg, call. = FALSE)
  ok <<- ok + 1L
}

# beta-binomial tail: matches brute force, and approaches binomial as rho -> 0
bb_brute <- function(x, n, mu, rho) {
  a <- mu * (1 - rho) / rho; b <- (1 - mu) * (1 - rho) / rho
  k <- x:n
  sum(exp(lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)))
}
for (case in list(c(3, 100, 0.01), c(60, 100, 0.3), c(0, 10, 0.1), c(10, 10, 0.5))) {
  got <- pbb_upper(case[1], case[2], case[3], 1e-3)
  want <- if (case[1] == 0) 1 else bb_brute(case[1], case[2], case[3], 1e-3)
  check(abs(got - want) < 1e-9, sprintf("pbb_upper(%s)", paste(case, collapse = ",")))
}
check(abs(pbb_upper(5, 200, 0.01, 1e-8) - pbinom(4, 200, 0.01, lower.tail = FALSE)) < 1e-6,
      "binomial limit")

# allele expansion from bcftools query output
raw <- data.table(chrom = "1", pos = 10L, ref = "A", alts = "G,T,<*>", sample = "s1",
                  ad = "90,8,2,0", adf = "45,4,1,0", adr = "45,4,1,0")
ex <- expand_alleles(raw)
check(nrow(ex) == 2 && all(ex$alt == c("G", "T")), "expand drops <*>")
check(ex[alt == "G", alt_n] == 8 && ex[alt == "G", depth] == 100, "AD parsed")
check(ex[alt == "T", alt_f] == 1 && ex[alt == "T", depth_r] == 50, "ADF/ADR parsed")

# per-genome pileups (pseudo-reference modes): zero rows filled per REF base
raw2 <- data.table(chrom = "1", pos = 10L, ref = c("A", "A", "G"), alts = c("C,<*>", "<*>", "<*>"),
                   sample = c("b1", "b2", "d1"), ad = c("40,5,0", "50,0", "60,0"),
                   adf = c("20,3,0", "25,0", "30,0"), adr = c("20,2,0", "25,0", "30,0"))
ca <- complete_alleles(raw2, expand_alleles(raw2))
check(nrow(ca) == 2 && setequal(ca$sample, c("b1", "b2")), "zero row only for same-REF samples")
check(ca[sample == "b2", alt_n] == 0 && ca[sample == "b2", depth] == 50, "zero row keeps depth")
rec2 <- data.table(chrom = "1", pos = 10L, ref = c("A", "G"), alt = c("C", "T"),
                   n_animals_alt = 3L)
pf <- tempfile(fileext = ".vcf"); ff <- tempfile()
writeLines("1\t100\t0\t60\t61", ff)
write_pon_vcf(rec2, 2L, ff, pf)
body <- grep("^#", readLines(pf), invert = TRUE, value = TRUE)
check(length(body) == 2 && all(grepl("A\tC|G\tT", body)), "PoN: one record per position and REF")

# synthetic cohort: 4 animals, site 1 private to a1, site 2 in every animal
samples <- data.table(sample = c("a1_liv", "a1_kid", "a2_liv", "a3_liv", "a4_liv"),
                      animal = c("a1", "a1", "a2", "a3", "a4"), line = "L", mode = "inbred",
                      tissue = c("liver", "kidney", "liver", "liver", "liver"),
                      sex = "M", diet = "c")
mk <- function(s, pos, alt_f, alt_r, dep = 100L) {
  data.table(chrom = "1", pos = pos, ref = "C", alt = "T", sample = s, depth = dep,
             alt_n = alt_f + alt_r, alt_f = alt_f, alt_r = alt_r,
             depth_f = dep %/% 2L, depth_r = dep - dep %/% 2L)
}
counts <- rbindlist(c(
  list(mk("a1_liv", 100L, 6L, 6L), mk("a1_kid", 100L, 0L, 0L)),
  lapply(c("a2_liv", "a3_liv", "a4_liv"), mk, pos = 100L, alt_f = 0L, alt_r = 0L),
  lapply(samples$sample, mk, pos = 200L, alt_f = 5L, alt_r = 5L)
))
rec <- recurrence_table(counts, samples, min_alt = 2)
check(rec[pos == 100, n_animals_alt] == 1, "private site in one animal")
check(rec[pos == 200, n_animals_alt] == 4, "shared site in all animals")

sw <- shearwater(counts, samples, rho = 1e-4, fdr = 0.05, min_alt = 3)
check(sw[sample == "a1_liv" & pos == 100, call], "shearwater calls the private site")
check(!any(sw[pos == 200, call]), "shearwater rejects the shared site")
check(!any(sw[sample != "a1_liv" & pos == 100, call]), "no call in samples without alt")

# single-end stranded libraries: measured pairing wins over the sheet; the
# sheet's layout is only used for tables without paired_frac
sdir <- tempfile(); dir.create(sdir)
wr <- function(s, frac, paired = NULL) {
  d <- data.table(sample = s, frac_r1_sense = frac, n_reads = 1000L, strandedness = "x")
  if (!is.null(paired)) d[, paired_frac := paired]
  f <- file.path(sdir, paste0(s, ".tsv")); fwrite(d, f, sep = "\t"); f
}
osl <- one_strand_libraries(c(wr("se_rev", 0.03, 0), wr("se_unstr", 0.5, 0), wr("pe_rev", 0.04, 1),
                              wr("old_se_fwd", 0.95), wr("old_pe_fwd", 0.95), wr("sheet_says_se", 0.02, 1)),
                            layout = list(old_se_fwd = "SE", old_pe_fwd = "PE", sheet_says_se = "SE"))
check(identical(osl[one_strand == TRUE, sample], c("se_rev", "old_se_fwd")),
      "one-strand libraries = single-end AND stranded")
check(nrow(one_strand_libraries(character())) == 0, "no strandedness tables")
# Shearwater in a one-strand library: all reads on the forward strand, so the
# per-strand test (reverse has no reads) can never call; pooled strands can
os_counts <- rbindlist(c(list(mk("a1_liv", 300L, 12L, 0L)),
                         lapply(c("a2_liv", "a3_liv", "a4_liv"), mk, pos = 300L, alt_f = 0L, alt_r = 0L)))
os_counts[, `:=`(depth_f = depth_f + depth_r, depth_r = 0L)]
check(!any(shearwater(os_counts, samples, min_alt = 3)$call), "two-strand Shearwater misses one-strand site")
check(shearwater(os_counts, samples, min_alt = 3, one_strand = "a1_liv")[sample == "a1_liv", call],
      "pooled-strand Shearwater calls it")

# count matrix read in genomic bins / at kept positions: same rows as whole.
# Two pileup groups per chunk (pseudo-reference modes) are written one after
# the other, so a position's rows are not adjacent in the file.
cq <- data.table(
  chrom = c("1", "1", "2", "1", "1", "2"), pos = c(10L, 3000010L, 5L, 10L, 3000010L, 5L),
  ref = c("A", "C", "G", "A", "T", "G"), alts = c("C,<*>", "T,<*>", "<*>", "<*>", "<*>", "A,<*>"),
  sample = c("b1", "b1", "b1", "d1", "d1", "d1"),
  ad = c("40,5,0", "30,3,0", "20,0", "50,0", "33,0", "18,4,0"),
  adf = c("20,3,0", "15,2,0", "10,0", "25,0", "16,0", "9,2,0"),
  adr = c("20,2,0", "15,1,0", "10,0", "25,0", "17,0", "9,2,0"))
cf <- tempfile(fileext = ".tsv.gz")
fwrite(cq, cf, sep = "\t", col.names = FALSE, quote = FALSE)
whole <- read_counts(cf)
srt <- function(x) { x <- copy(x); setkey(x, NULL); setorderv(x, names(x)) }
check(nrow(whole) == 5 && whole[sample == "d1" & pos == 10L, alt_n] == 0, "read_counts whole")
binned <- counts_by_bin(cf, function(x) x, tmpdir = tempdir(), bin_bp = 1e6, block_lines = 2)
check(isTRUE(all.equal(srt(whole), srt(binned))), "counts_by_bin = whole matrix")
kept <- read_counts(cf, keep = data.table(chrom = "1", pos = 10L), block_lines = 1)
check(isTRUE(all.equal(srt(whole[chrom == "1" & pos == 10L]), srt(kept))), "read_counts keep")
sw_bin <- shearwater_q(counts_by_bin(cf, function(x) {
  z <- shearwater_p(x, data.table(sample = c("b1", "d1"), animal = c("b", "d")), min_alt = 3)
  z[alt_n >= 3]
}, tmpdir = tempdir(), bin_bp = 1e6), min_alt = 3)
sw_all <- shearwater(whole, data.table(sample = c("b1", "d1"), animal = c("b", "d")), min_alt = 3)
check(isTRUE(all.equal(srt(sw_bin), srt(sw_all[alt_n >= 3]))), "shearwater by bin = whole")

# strand and class helpers
check(tx_class("T", "C", "-") == "A>G", "minus-strand T>C is sense A>G")
check(collapsed_class("A", "G") == "T>C", "collapse A>G to T>C")
check(apobec_context("TCA", "+", "C>T"), "TCA is APOBEC TCW")
check(!apobec_context("GCA", "+", "C>T"), "GCA is not")
check(apobec_context("TGA", "-", "C>T"), "minus strand revcomp TGA -> TCA")
genes <- data.table(chrom = c("1", "1"), start = c(0L, 150L), end = c(120L, 300L),
                    gene_id = c("g1", "g2"), gene_name = c("A", "B"), strand = c("+", "-"),
                    biotype = "protein_coding")
check(identical(gene_strand(c("1", "1", "1"), c(50L, 160L, 110L + 50L), genes), c("+", "-", "-")),
      "gene strand lookup")
check(gene_strand("1", 115L, rbind(genes, data.table(chrom = "1", start = 100L, end = 130L,
      gene_id = "g3", gene_name = "C", strand = "-", biotype = "x"))) == ".", "ambiguous strand")
check(identical(in_bed(c("1", "1", "2"), c(1L, 121L, 5L), genes[, .(chrom, start, end)]),
                c(TRUE, FALSE, FALSE)), "in_bed half-open")

# build_calls: cross-tissue and recurrence filters fire on read evidence
mut <- data.table(sample = c("a1_liv", "a2_liv"), chrom = "1", pos = c(100L, 200L),
                  ref = "C", alt = "T")
counts2 <- copy(counts)
counts2[sample == "a1_kid" & pos == 100, `:=`(alt_n = 2L, alt_f = 1L, alt_r = 1L)]
support <- data.table(sample = c("a1_liv", "a2_liv"), chrom = "1", pos = c(100L, 200L),
                      ref = "C", alt = "T", depth = 100L, alt_f = c(6L, 5L), alt_r = c(6L, 5L),
                      alt_masked_out = 0L, alt_median_dist = 30, context = "TCA")
calls <- build_calls(mut, sw, counts2, recurrence_table(counts2, samples), support, samples,
                     mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
                     p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L,
                              min_alt_strand = 1L, apobec_flag_only = TRUE), genes = genes)
check(calls[sample == "a1_liv", f_cross_tissue], "cross-tissue read evidence filters")
check(calls[sample == "a2_liv", f_recurrent], "recurrence filters shared site")
check(!any(calls$pass), "nothing passes")
# f_strand: applied in two-strand libraries, skipped in one-strand ones
os_sup <- copy(support)[, `:=`(alt_f = c(12L, 5L), alt_r = c(0L, 5L))]
os_p <- list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L, apobec_flag_only = TRUE)
fs <- function(one) build_calls(mut[1], sw, counts2, recurrence_table(counts2, samples), os_sup, samples,
                                mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35), genes = genes,
                                p = c(os_p, list(one_strand = one)))
check(fs(character())[sample == "a1_liv", f_strand], "one-strand alt fails the strand test")
check(!fs("a1_liv")[sample == "a1_liv", f_strand] && fs("a1_liv")[sample == "a1_liv", one_strand_lib],
      "strand test skipped in a one-strand library")
# het sites for the germline-het fit: capped by a seeded subsample
germ <- data.table(chrom = "1", pos = 1:50, gt = rep(c("het", "hom"), 25))
check(nrow(het_fit_positions(germ, 100)) == 25, "all het positions under the cap")
check(nrow(het_fit_positions(germ, 10)) == 10 && identical(het_fit_positions(germ, 10), het_fit_positions(germ, 10)),
      "het positions subsampled, reproducibly")
check(nrow(het_fit_positions(NULL)) == 0, "no germline table")
# streaming readers: same rows as loading the whole table
gdir <- tempfile(); dir.create(gdir)
gs_tab <- data.table(genome = rep(c("g1", "g2"), each = 30), chrom = "1", pos = rep(1:30, 2),
                     alt = "A", gt = rep(c("het", "het", "hom"), 20))
gs_tab <- rbind(gs_tab, data.table(genome = "g1", chrom = "2", pos = 5L, alt = "T", gt = "hom"))
gs_f <- file.path(gdir, "germline_sites.tsv.gz"); fwrite(gs_tab, gs_f, sep = "\t")
gs <- read_germline_sites(gs_f, data.table(genome = c("g1", "g2", "g1"), chrom = c("2", "2", "1"), pos = c(5L, 5L, 3L)),
                          max_het = 7)
hp <- het_fit_positions(gs_tab, 7)
check(identical(unique(gs$het[, .(chrom, pos)])[order(chrom, pos)], hp[order(chrom, pos)]) &&
        all(gs$het$gt == "het") && nrow(gs$het) == 14, "germline reader: het rows at the same sampled positions")
check(identical(gs$calls[order(genome, chrom, pos)], data.table(genome = c("g1", "g1"), chrom = c("1", "2"), pos = c(3L, 5L))),
      "germline reader: rows at the calls' genome x position")
check(nrow(read_germline_sites(file.path(gdir, "none.tsv.gz"))$het) == 0, "germline reader: no file")
cov_tab <- data.table(chrom = c("1", "1", "1", "2", "2"), start = c(0L, 10L, 20L, 0L, 50L), end = c(10L, 20L, 40L, 50L, 60L),
                      n = 1:5, names = c("a", "a,b", "b", "a,c", "c"))
cov_f <- file.path(gdir, "cov.bed"); fwrite(cov_tab, cov_f, sep = "\t", col.names = FALSE)
qc <- c("2", "1", "1", "1", "3"); qp <- c(50L, 10L, 11L, 21L, 5L)
sub_cov <- read_coverage_at(cov_f, qc, qp)
check(identical(sub_cov$n, c(1L, 2L, 3L, 4L)), "coverage reader keeps the intervals holding a position")
check(identical(covered_others(qc, qp, rep("b", 5), sub_cov), covered_others(qc, qp, rep("b", 5), cov_tab)),
      "covered_others is the same on the subset")
# exclude_samples: the excluded library neither carries mosaics nor counts as a tissue
mos_calls <- function(excluded) build_calls(mut[1], sw, counts2, recurrence_table(counts2[pos == 100], samples), support, samples,
  mode_cfg = list(pon_min_animals = 9L, max_vaf = 0.35), genes = genes,
  p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L, apobec_flag_only = TRUE, excluded = excluded,
           mosaic = list(enabled = TRUE, min_alt_reads = 2, min_tissues = 2, max_vaf = 0.35,
                         germline_vaf = c(0.35, 0.65), germline_frac = 0.8, germ_layers = NULL)))
check(mos_calls(character())$n_tissues_alt == 2, "both tissues count without an exclusion")
check(mos_calls("a1_kid")$mosaic_class == "single_tissue_animal", "excluded tissue is no mosaic evidence")
xc <- mos_calls("a1_liv")
check(xc$mosaic_class == "excluded_library" && !xc$mosaic_pass, "calls of an excluded library are not mosaic")
check(identical(xc$pass, mos_calls(character())$pass), "exclusion leaves the per-library filters alone")
frg <- build_calls(mut, sw, counts2, recurrence_table(counts2, samples), support, samples,
                   mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35), genes = genes,
                   p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L, apobec_flag_only = TRUE),
                   foreign = data.table(chrom = "1", pos = c(100L, 200L), ref = "C", alt = c("T", "G"), founder_snp = c("CAST_EiJ", "NZO_HlLtJ"),
                                        other_strain_germline = c(NA, "CAST")))
check(frg[pos == 100, all(f_founder_snp & !f_other_strain_germline & grepl("founder_snp", filters))],
      "a founder allele is filtered")
check(!any(frg[pos == 200]$f_founder_snp) && !any(calls$f_founder_snp | calls$f_other_strain_germline),
      "only the matching allele is filtered")
opp <- data.table(n = c(100, 300), n_any = c(4, 0))
sc <- shrink_callable(data.table(sample = "s", callable_bp = 1000, callable_A = 400, ibd_callable_bp = 100, ibd_A = 50),
                      foreign_blocked_share(opp))
check(isTRUE(all.equal(unlist(sc[, .(callable_bp, callable_A, ibd_callable_bp, ibd_A, callable_bp_all_alleles)],
                              use.names = FALSE), c(990, 396, 99, 49.5, 1000))), "blocked alleles leave the callable bases")
check(foreign_blocked_share(opp[0]) == 0, "no sampled bases, nothing removed")
sh <- shrink_callable(data.table(sample = "s", callable_bp = 1000), 0.1, 0.2)
check(isTRUE(all.equal(c(sh$callable_bp, sh$callable_bp_primary, sh$callable_bp_all_alleles), c(900, 720, 1000))),
      "calls beside a run leave the primary set's callable bases only")
# primary_set.min_site_tissues: same rule for calls and callable bases
st_s <- data.table(sample = c("x_l", "x_k", "x_h", "y_l"), animal = c("x", "x", "x", "y"), tissue = c("l", "k", "h", "l"))
bd <- function(s, e) data.table(chrom = "1", start = as.integer(s), end = as.integer(e))
st_b <- list(x_l = bd(c(0, 200), c(100, 300)), x_k = bd(c(50, 250), c(210, 260)), x_h = bd(90, 120), y_l = bd(0, 100))
st_share <- function(k, ex = character()) { z <- site_tissue_share(st_b, st_s, k, ex); setNames(z$share, z$sample) }
# x_l: 50-100, 200-210 and 250-260 are also in the kidney (70 of 200); heart adds nothing new
check(isTRUE(all.equal(unname(st_share(2)[c("x_l", "y_l")]), c(70 / 200, 0))), "share of bases callable in a second tissue")
check(isTRUE(all.equal(st_share(3)[["x_l"]], 10 / 200)) && all(st_share(1) == 1), "three tissues, and the rule switched off")
check(isTRUE(all.equal(unname(st_share(2, "x_k")[c("x_l", "x_k")]), c(10 / 200, 90 / 170))), "an excluded library is no evidence for the others")
st_c <- data.table(sample = c("x_l", "x_l", "x_l", "y_l"), chrom = "1", pos = c(95L, 60L, 20L, 20L))
check(identical(site_tissue_counts(st_c, st_b, st_s), c(3L, 2L, 1L, 1L)) &&
      identical(site_tissue_counts(st_c, st_b, st_s, "x_k"), c(2L, 1L, 1L, 1L)), "tissues in which a call's site is callable")
all_pos <- data.table(sample = "x_l", chrom = "1", pos = c(1:100, 201:300))
check(isTRUE(all.equal(mean(site_tissue_counts(all_pos, st_b, st_s) >= 2), st_share(2)[["x_l"]])), "calls and bases follow one rule")
pt <- data.table(caller = "mutect2", editing_class = FALSE, n_tissues_callable = c(1L, 2L, 3L))
check(identical(primary_mask(pt, primary_cfg(list(min_site_tissues = 2))), c(FALSE, TRUE, TRUE)) && all(primary_mask(pt)), "the rule and its default")
check(inherits(try(primary_mask(pt[, .(caller, editing_class)], primary_cfg(list(min_site_tissues = 2))), silent = TRUE), "try-error") &&
      inherits(try(primary_cfg(list(min_site_tissues = 0)), silent = TRUE), "try-error") &&
      grepl("site_tissues>=2$", primary_label(primary_cfg(list(min_site_tissues = 2)))) &&
      !grepl("site_tissues", primary_label(primary_cfg())), "min_site_tissues validated and labelled")
st_call <- function(k, kid) build_calls(mut[1], sw, counts, recurrence_table(counts, samples), support, samples, genes = genes,
  mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
  callable_beds = list(a1_liv = data.table(chrom = "1", start = 0L, end = 1000L), a1_kid = data.table(chrom = "1", start = 0L, end = kid)),
  p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L, apobec_flag_only = TRUE,
           primary = list(exclude = list(), min_site_tissues = k)))
check(st_call(2L, 500L)$primary && !st_call(2L, 50L)$primary && st_call(2L, 50L)$pass && st_call(1L, 50L)$primary,
      "a call at a site no other tissue covers passes but is not primary")
st_cal <- restrict_primary_callable(data.table(sample = samples$sample, callable_bp = 1000, ibd_callable_bp = 100, homopolymer_blocked_share = 0.1,
                                               callable_bp_primary = 900, callable_A = 400), data.table(sample = "a1_liv", share = 0.5))
st_bt <- burden_table(st_call(2L, 50L), st_cal, samples, list(exclude = list(), min_site_tissues = 2L))[sample == "a1_liv"]
check(st_bt$n_primary == 0 && st_bt$n_primary_any_tissue == 1 && st_bt$callable_bp_primary == 450 &&
      isTRUE(all.equal(st_bt$rate_primary_any_tissue, 1 / 900)), "burden table keeps the set without the rule")
check(scale_opportunity(data.table(sample = "a1_liv", callable = 10), st_cal)$callable == 5 &&
      scale_opportunity(data.table(sample = "a1_liv", callable = 10), st_cal[, .(sample)])$callable == 10, "opportunity scaled by the kept share")
# calls that continue a run of the alt base
fl <- c("CTCTCTCTCTGAAAAACTCTC", "CTCTCTTTTTGCACACACACA", "CTCTCTCTCTGCAAAAAAAAA", "GAAAAA", NA)
check(identical(homopolymer_extension(fl, c("A", "T", "A", "A", "A")), c(5L, 5L, 0L, 0L, 0L)), "run of the alt base touching the site")
check(homopolymer_extension(fl[1], "T") == 1L && !length(homopolymer_extension(character(), character())), "only the alt base counts")
hp <- function(run) build_calls(mut[1], sw, counts, recurrence_table(counts, samples),
  copy(support)[, flank := "CTCTCTCTCTCTTTTTACTCT"], samples, genes = genes,
  mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
  p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L, apobec_flag_only = TRUE,
           primary = list(exclude = list(), homopolymer_run = run)))
h5 <- hp(5L)
check(h5$pass && h5$homopolymer_run && h5$alt_run == 5L && !h5$primary, "a call beside a run passes, is flagged, and is not primary")
check(hp(6L)$primary && hp(0L)$primary && !hp(0L)$homopolymer_run && hp(0L)$alt_run == 5L, "a shorter run stays primary, 0 switches it off")
hb <- burden_table(h5, data.table(sample = samples$sample, callable_bp = 900, ibd_callable_bp = 0, homopolymer_blocked_share = 0.2,
                                  callable_bp_primary = 720), samples, list(exclude = list(), homopolymer_run = 5L))[sample == "a1_liv"]
check(hb$n_primary == 0 && hb$n_primary_with_homopolymer_run == 1 && isTRUE(all.equal(hb$rate_primary_with_homopolymer_run, 1 / 900)),
      "burden counts with the flagged calls put back")
hs <- spectrum_table(h5, list(exclude = list(), homopolymer_run = 5L))
check(!"primary" %in% hs$set && "primary_with_homopolymer_run" %in% hs$set, "spectrum with and without the flagged calls")
check(inherits(try(primary_cfg(list(homopolymer_run = 11)), silent = TRUE), "try-error"), "homopolymer_run validated")
calls3 <- build_calls(mut[1], sw, counts, recurrence_table(counts, samples), support, samples,
                      mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
                      p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L,
                               min_alt_strand = 1L, apobec_flag_only = TRUE), genes = genes)
check(calls3$pass && calls3$caller == "both", "private site passes with both callers")
check(calls3$apobec_tcw, "TCA C>T on + strand flagged APOBEC")
callable <- data.table(sample = samples$sample, ref = "r", callable_bp = 1000L,
                       ibd_callable_bp = 0L)
b <- burden_table(calls3, callable, samples)
check(b[sample == "a1_liv", n_both] == 1 && b[sample == "a1_liv", n_both_no_apobec] == 0,
      "burden with and without APOBEC")
check(is.na(b[sample == "a1_liv", rate_both_ibd]), "IBD rate NA without IBD bases")

# primary call set: Mutect2 calls outside the editing class, minus flags.
# By default the C-to-U class (sense C>T) is out, like A>G.
check(calls3$c2u_class && calls3$pass && !calls3$primary && !calls3$primary_eligible,
      "sense C>T is the C-to-U class and out of the default primary set")
check(b[sample == "a1_liv", n_primary] == 0 && b[sample == "a1_liv", n_primary_with_c2u_class] == 1 &&
      b[sample == "a1_liv", n_c2u_class] == 1 && b[sample == "a1_liv", n_primary_ga_tx] == 0 &&
      b[sample == "a1_liv", primary_set] == "mutect2;-editing_class;-c2u_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5",
      "default primary set drops the C-to-U class and reports it")
calls3o <- build_calls(mut[1], sw, counts, recurrence_table(counts, samples), support, samples,
                       mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
                       p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L, min_alt_strand = 1L,
                                apobec_flag_only = TRUE, primary = list(exclude = list("apobec1_like", "known_c2u"))),
                       genes = genes)
check(calls3o$primary && calls3o$primary_eligible, "PASS Mutect2 call is in the primary set (C-to-U class kept)")
bo <- burden_table(calls3, callable, samples, list(exclude = list("apobec1_like", "known_c2u")))
check(bo[sample == "a1_liv", n_primary] == 1 && abs(bo[sample == "a1_liv", rate_primary] - 1e-3) < 1e-15 &&
      bo[sample == "a1_liv", primary_set] == "mutect2;-editing_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5" &&
      bo[sample == "a2_liv", n_primary] == 0, "primary burden and its label")
a4 <- calls3$alt_f + calls3$alt_r
check(bo[sample == "a1_liv", n_primary_alt4] == as.integer(a4 >= 4), "n_primary_alt4 counts >= 4 alt fragments")
ga <- copy(calls3)[, `:=`(class_tx = "G>A", c2u_class = FALSE, apobec1_wcw = FALSE, apobec_tcw = FALSE)]
bg <- burden_table(ga, callable, samples)
check(bg[sample == "a1_liv", n_primary] == 1 && bg[sample == "a1_liv", n_primary_ga_tx] == 1 &&
      bg[sample == "a1_liv", n_c2u_class] == 0, "sense G>A stays in the primary set as the edit-free estimate")
check(b[sample == "a1_liv", n_mutect2_with_editing_class] == 1 && b[sample == "a1_liv", n_mutect2_no_apobec1] == 0 &&
      b[sample == "a1_liv", n_mutect2_no_apobec] == 0 && b[sample == "a1_liv", n_mutect2_no_apobec1_like] == 1,
      "Mutect2 robustness family (TCA is TCW and WCW, not APOBEC1-like)")
check(identical(names(b)[match("primary_set", names(b)) + 0:2], c("primary_set", "n_primary", "rate_primary")),
      "headline columns first")
bw <- burden_table(calls3, callable, samples, list(caller = "mutect2", exclude = list("apobec1_wcw")))
check(bw[sample == "a1_liv", n_primary] == 0 && bw[sample == "a1_liv", n_mutect2] == 1,
      "primary_set.exclude removes flagged calls")
check(identical(caller_set(c("both", "mutect2", "shearwater"), "mutect2"), c(TRUE, TRUE, FALSE)) &&
      identical(caller_set(c("both", "mutect2", "shearwater"), "both"), c(TRUE, FALSE, FALSE)) &&
      identical(caller_set(c("both", "mutect2", "shearwater"), "either"), c(TRUE, TRUE, TRUE)),
      "caller sets nest: mutect2 includes both-caller calls")
pm <- data.table(caller = c("mutect2", "shearwater", "mutect2", "mutect2"), editing_class = c(FALSE, FALSE, TRUE, FALSE),
                 apobec1_like = c(FALSE, FALSE, FALSE, TRUE), known_c2u = FALSE)
check(identical(primary_mask(pm), c(TRUE, FALSE, FALSE, FALSE)) &&
      identical(call_set_mask(pm, "either"), c(TRUE, TRUE, FALSE, TRUE)), "primary and named call-set masks")
check(inherits(try(primary_cfg(list(exclude = "tcw")), silent = TRUE), "try-error") &&
      inherits(try(primary_cfg(list(caller = "any")), silent = TRUE), "try-error"), "primary_set validated")
# primary_set.exclude_tx and min_vaf: sense A>T out (and T:A>A:T of unknown
# strand), sense T>A kept; calls under the VAF floor out; both switchable
px <- data.table(caller = "mutect2", editing_class = FALSE, c2u_class = FALSE,
                 class_tx = c("A>T", "T>A", "T>A", "A>T", "C>A", "C>A"),
                 class6 = c("T>A", "T>A", "T>A", "T>A", "C>A", "C>A"),
                 strand = c("+", "-", ".", ".", "+", "+"), vaf = c(0.2, 0.2, 0.2, 0.2, 0.2, 0.05))
check(identical(primary_mask(px), c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)), "sense A>T and VAF < 0.07 leave the primary set")
check(identical(primary_mask(px, primary_cfg(list(exclude_tx = list(), min_vaf = 0))), rep(TRUE, 6)),
      "exclude_tx and min_vaf can be switched off")
check(inherits(try(primary_cfg(list(exclude_tx = "A>U")), silent = TRUE), "try-error") &&
      inherits(try(primary_cfg(list(min_vaf = 1.5)), silent = TRUE), "try-error"), "exclude_tx and min_vaf validated")
sc <- strand_classes()
check(identical(sc[, .(strands = strands[1]), by = class6][order(class6), strands], c(2L, 2L, 1L, 1L, 1L, 2L)) &&
      identical(sort(sc[strands == 1L & kept == TRUE, tx]), c("G>A", "T>A", "T>C")),
      "default one-strand classes: C>T (sense G>A), T>A (sense T>A), T>C (sense T>C)")
check(strand_classes(primary_cfg(list(exclude = list(), exclude_tx = list())), "all")[class6 == "T>C", strands[1]] == 0L &&
      all(strand_classes(primary_cfg(list(exclude = list(), exclude_tx = list())))[class6 != "T>C", strands] == 2L),
      "strand classes follow the config")
# one-strand rates: 5 sense G>A over 500 sense G and 10 C>A over 1000 C+G
# sites are the same per-site rate, so the two classes get equal shares
sr_calls <- data.table(sample = "s", pass = TRUE, caller = "mutect2", editing_class = FALSE, c2u_class = FALSE,
                       class_tx = rep(c("G>A", "C>A", "C>T"), c(5, 10, 7)), class6 = rep(c("C>T", "C>A", "C>T"), c(5, 10, 7)),
                       strand = "+", vaf = 0.2)
sr_calls[class_tx == "C>T", c2u_class := TRUE]
sr_callable <- data.table(sample = "s", callable_A = 1000L, callable_C = 500L, callable_G = 500L, callable_T = 1000L)
sr_st <- data.table(sample = "s", context = c("AGA", "ACA", "ATA", "AAA", "unknown"), callable = c(500L, 400L, 800L, 900L, 300L))
sr <- strand_rate_table(sr_calls, sr_callable, sr_st)
check(sr[class6 == "C>T", n] == 5 && sr[class6 == "C>T", opportunity] == 500 && sr[class6 == "C>T", strands_counted] == 1 &&
      sr[class6 == "C>A", opportunity] == 1000 && abs(sr[class6 == "C>T", share] - 0.5) < 1e-12 &&
      abs(sr[class6 == "C>A", share] - 0.5) < 1e-12 && sr[class6 == "T>C", opportunity] == 800,
      "one-strand class rate uses the kept strand's own sense bases")
source("R/signatures.R")
sb_calls <- data.table(sample = "s", sbs96 = rep(c("A[C>T]A", "A[C>A]A", "A[T>C]A"), c(4, 3, 2)))
sb_tri <- data.table(sample = "s", context = c("ACA", "ATA"), callable = c(1000L, 600L))
sb_st <- data.table(sample = "s", context = c("TGT", "ACA", "ATA", "TAT"), callable = c(400L, 450L, 250L, 300L))
sb <- sbs96_table(sb_calls, sb_tri, sb_st, sc)
check(sb[channel == "A[C>T]A", opportunity_counted] == 400 && sb[channel == "A[C>T]A", n_strand_corrected] == 10 &&
      sb[channel == "A[C>A]A", n_strand_corrected] == 3 && sb[channel == "A[C>A]A", strands_counted] == 2 &&
      sb[channel == "A[T>C]A", opportunity_counted] == 250 && abs(sb[channel == "A[T>C]A", n_strand_corrected] - 4.8) < 1e-9 &&
      sb[channel == "A[C>T]A", n] == 4,
      "SBS96 one-strand channels scaled by the kept orientation's context (revcomp for sense G>A)")
check(all(sbs96_table(sb_calls, sb_tri)[, n_strand_corrected == n]), "without strand opportunity the corrected count is the raw count")
source("R/mapping.R")
ph <- build_phenotypes(data.table(sample = "s", n_primary = 9L, callable_bp = 1e6), sb, primary = "log_burden")
check(abs(ph$pheno$frac_CA - 3 / 17.8) < 1e-9, "frac_CA uses strand-corrected counts")
ph2 <- build_phenotypes(data.table(sample = "s", n_primary = 9L, callable_bp = 1e6, callable_bp_primary = 5e5),
                        primary = "log_burden")
check(abs(ph2$pheno$log_burden - log10(9.5 / 5e5)) < 1e-12 && ph2$weights$callable_bp == 5e5 &&
      abs(ph2$covar$log10_callable - log10(5e5)) < 1e-12,
      "qtl2 burden uses callable_bp_primary, the primary rates' denominator, when present")
check(abs(ph$pheno$log_burden - log10(9.5 / 1e6)) < 1e-12, "qtl2 burden falls back to callable_bp")
sp3 <- spectrum_table(calls3)
check(sp3[set == "primary" & scheme == "collapsed_6_no_AG", sum(n)] == 1 &&
      nrow(spectrum_table(calls3, list(exclude = "apobec1_wcw"))[set == "primary"]) == 0, "primary spectrum set")

# APOBEC contexts: unknown strand tests both orientations (G>A at TGA / AGA)
check(apobec_context("TCA", ".", "C>T") && apobec_context("TGA", ".", "G>A") &&
      apobec_context("AGA", ".", "G>A") && !apobec_context("CGA", ".", "G>A"),
      "TCW on both strands when strand unknown")
check(apobec1_context("ACA", "+", "C>T") && !apobec1_context("GCA", "+", "C>T") &&
      apobec1_context("TGT", ".", "G>A"), "APOBEC1 WCW context")
fl_plus <- paste0("GGGGGGGGGG", "C", "ATATTTAAAT")    # A/U-rich 3' of the C on +
check(apobec1_mooring(fl_plus, "+", "C>T") && !apobec1_mooring(fl_plus, "-", "C>T"),
      "mooring-like flank on the transcript strand")
check(apobec1_mooring(revcomp(fl_plus), ".", "G>A"), "mooring-like flank, unknown strand, G>A")
check(!apobec1_mooring(NA_character_, "+", "C>T"), "no flank, no mooring flag")
cov <- data.table(chrom = "1", start = c(0L, 150L), end = c(150L, 300L), n = c(3L, 1L),
                  names = c("a1,a2,a3", "a1"))
check(identical(covered_others(c("1", "1", "2"), c(100L, 200L, 5L), c("a1", "a1", "a1"), cov),
                c(2L, 0L, 0L)), "other animals covered, own animal excluded")
calls4 <- build_calls(mut[1], sw, counts, recurrence_table(counts, samples), support, samples,
                      mode_cfg = list(pon_min_animals = 2L, max_vaf = 0.35),
                      p = list(cross_min_alt = 2L, min_depth = 10L, min_alt = 3L,
                               min_alt_strand = 1L, apobec_flag_only = TRUE, min_covered_animals = 5L),
                      genes = genes, coverage = cov,
                      callable_beds = list(a1_liv = data.table(chrom = "1", start = 0L, end = 50L)))
check(calls4$f_pon_uncovered && calls4$f_not_callable && !calls4$pass,
      "uncovered panel of normals and outside own callable BED both fail")

# stranded 3' UTR membership; spectrum APOBEC sets include unknown-strand G>A
u3 <- data.table(chrom = "1", start = 0L, end = 100L, name = "utr3", score = 0L, strand = "-")
check(identical(in_bed_stranded(c("1", "1", "1"), c(50L, 50L, 50L), c("+", "-", "."), u3),
                c(FALSE, TRUE, TRUE)), "3' UTR must match a known strand")
cu <- data.table(sample = "a1_liv", pass = TRUE, mutect = TRUE, shearwater = TRUE, caller = "both",
                 class_tx = c("C>T", "G>A", "G>A"), class6 = "C>T", strand = c("+", ".", "+"),
                 editing_class = FALSE, apobec_tcw = c(TRUE, TRUE, FALSE), apobec1_wcw = FALSE,
                 apobec1_like = FALSE, sbs96 = NA_character_)
sp <- spectrum_table(cu)
check(sp[set == "both" & scheme == "apobec3_split" & class == "C>T_TCW", n] == 2 &&
      sp[set == "both" & scheme == "apobec3_split", sum(n)] == 2, "APOBEC split counts unknown-strand G>A only")
# signatures: SBS96 / RNA192 channels, folding, expansion, EM fit, QC
# recurrent artifact clusters: A>G next to a recurrent C>T is excluded; a lone
# recurrent A>G cluster, a non-recurrent neighbour, or a far one is not
ac <- artifact_cluster(chrom = c("19", "19", "19", "19", "19", "2"),
                       pos = c(1000L, 1500L, 5000L, 5100L, 20000L, 1200L),
                       class_tx = c("A>G", "C>T", "A>G", "A>G", "T>C", "A>G"),
                       recurrent = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE), window = 2000L)
check(identical(ac, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)), "artifact cluster: mixed-class neighbour")
check(!any(artifact_cluster("19", c(1000L, 1500L), c("A>G", "C>T"), c(TRUE, FALSE), 2000L)),
      "artifact cluster: needs recurrent neighbour")
check(!any(artifact_cluster("19", c(1000L, 1500L), c("A>G", "C>T"), c(TRUE, TRUE), 0L)),
      "artifact cluster: window 0 turns it off")

# early embryonic mosaic classification
check(identical(germ_layer(c("Liver", "skeletal_muscle", "DVC", "islets", "eye")),
                c("endoderm", "mesoderm", "ectoderm", "endoderm", "unknown")), "germ layers")
ms <- data.table(sample = c("A1_l", "A1_h", "A1_hy", "A2_l"), animal = c("A1", "A1", "A1", "A2"),
                 line = "B6", tissue = c("liver", "heart", "hypothalamus", "liver"))
site <- function(pos, alt_l, alt_h, alt_hy) data.table(
  sample = c("A1_l", "A1_h", "A1_hy"), chrom = "1", pos = pos, ref = "C", alt = "T",
  depth = 100L, alt_n = as.integer(c(alt_l, alt_h, alt_hy)))
cnt <- rbind(site(10L, 10, 8, 0), site(20L, 50, 45, 52), site(30L, 10, 0, 0), site(40L, 10, 60, 0),
             data.table(sample = "A2_l", chrom = "1", pos = 50L, ref = "C", alt = "T", depth = 100L, alt_n = 9L))
cl <- data.table(sample = c("A1_l", "A1_l", "A1_l", "A1_l", "A1_h", "A2_l"), animal = c(rep("A1", 5), "A2"),
                 chrom = "1", pos = c(10L, 20L, 30L, 40L, 10L, 50L), ref = "C", alt = "T")
mcfg <- list(min_alt_reads = 2, min_tissues = 2, max_vaf = 0.35, germline_vaf = c(0.35, 0.65),
             germline_frac = 0.8, germ_layers = NULL)
ma <- mosaic_annotate(copy(cl), cnt, ms, mcfg, min_depth = 10)
check(identical(ma$mosaic_class, c("early_embryonic_mosaic", "private_germline", "tissue_private",
                                   "shared_high_vaf", "early_embryonic_mosaic", "single_tissue_animal")),
      "mosaic classes")
check(ma$germ_layers[1] == "endoderm+mesoderm" && ma$n_tissues_alt[1] == 2 && ma$n_tissues_covered[1] == 3,
      "mosaic sharing pattern")
check(ma$tissue_vafs[1] == "heart:0.080;hypothalamus:0.000;liver:0.100", "per-tissue VAF string")
ma[, `:=`(mosaic_pass = mosaic_class == "early_embryonic_mosaic", line = "B6", class_tx = "C>T",
          class6 = "C>T", sbs96 = "A[C>T]A", editing_class = FALSE, caller = c(rep("both", 4), "shearwater", "both"),
          tissue = ms$tissue[match(sample, ms$sample)])]
mt <- mosaic_table(ma)
check(nrow(mt) == 1 && mt$called_in == "heart,liver" && mt$callers == "both,shearwater",
      "one mosaic row per animal and site")
beds <- list(A1_l = data.table(chrom = "1", start = 0L, end = 100L), A1_h = data.table(chrom = "1", start = 50L, end = 150L),
             A1_hy = data.table(chrom = "1", start = 90L, end = 200L), A2_l = data.table(chrom = "1", start = 0L, end = 100L))
sh <- animal_shared_callable(beds, ms, 2L)
check(nrow(sh) == 1 && sh$shared_callable_bp == 100, "bases callable in >= 2 tissues")
sm <- mosaic_summary(mt, sh, ms)
check(sm$burden$n_mosaic == 1 && abs(sm$burden$mosaic_rate - 0.01) < 1e-12 && nrow(sm$sharing) == 1,
      "mosaic burden and sharing summary")
check(sm$burden$n_mosaic_primary == 0 && !mt$primary_eligible, "mosaic without primary flags is not primary")
ma[, primary_eligible := caller != "shearwater"]
mt2 <- mosaic_table(ma)
sm2 <- mosaic_summary(mt2, sh, ms)
check(mt2$primary_eligible && sm2$burden$n_mosaic_primary == 1 && abs(sm2$burden$mosaic_rate_primary - 0.01) < 1e-12,
      "mosaic primary count: eligible in at least one carrying tissue")

# germline-het test
bbl_brute <- function(x, n, mu, rho) {
  a <- mu * (1 - rho) / rho; b <- (1 - mu) * (1 - rho) / rho
  k <- 0:x
  sum(exp(lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)))
}
check(abs(pbb_lower(11, 38, 0.5, 0.05) - bbl_brute(11, 38, 0.5, 0.05)) < 1e-12, "pbb_lower brute force")
check(abs(pbb_lower(11, 38, 0.5, 1e-8) - pbinom(11, 38, 0.5)) < 1e-6, "pbb_lower binomial limit")
check(identical(pbb_lower(c(5, 12, NA), c(10, 12, 10), 0.5, 0.05)[2:3], c(1, NA_real_)), "pbb_lower edges")
set.seed(3)
sim_het <- function(n_sites, mu, rho, depth) {
  a <- mu * (1 - rho) / rho; b <- (1 - mu) * (1 - rho) / rho
  d <- rep_len(depth, n_sites)
  data.table(alt_n = rbinom(n_sites, d, rbeta(n_sites, a, b)), depth = d)
}
h <- sim_het(4000, 0.46, 0.04, c(30, 60, 120, 300))
f <- fit_betabinom(h$alt_n, h$depth)
check(abs(f$mu - 0.46) < 0.01 && abs(f$rho - 0.04) < 0.01, sprintf("beta-binomial fit (mu %.3f rho %.4f)", f$mu, f$rho))
hc <- rbind(h[, .(sample = "s1", tissue = "liver", chrom = "1", pos = .I, alt_n, depth)],
            sim_het(50, 0.5, 0.1, 40)[, .(sample = "s2", tissue = "heart", chrom = "1", pos = .I, alt_n, depth)])
ft <- het_fit_table(hc, c("heart", "liver", "islet"), list(alpha = 0.01, min_fit_sites = 200))
check(identical(ft$source, c("fitted_cohort", "fitted_cohort", "fitted_tissue")) &&
      ft[tissue == "liver", n_tissue_sites] == 4000, "het fit: tissue fit, cohort fallback")
check(abs(ft[tissue == "liver", leak_rate] - 0.01) < 0.01, "het fit: leak rate near alpha on its own hets")
fd <- het_fit_table(hc[0], c("liver"), list(default_rho = 0.03))
check(fd$source == "default" && fd$rho == 0.03 && fd$mu == 0.5 && is.na(fd$leak_rate), "het fit: default")
fx <- het_fit_table(hc, c("liver"), list(rho = 0.02))
check(fx$source == "fixed" && fx$rho == 0.02, "het fit: fixed rho")
# depth matters: 4/12 passes the cap but a het gives <= 4/12 often; 150/400
# (0.375) fails the cap but a het (rho 0.005) rarely gives it
fit1 <- data.table(tissue = "liver", mu = 0.5, rho = 0.005)
ph <- het_pvalue(c(4, 150, 3), c(12, 400, 40), rep("liver", 3), fit1)
check(ph[1] > 0.05 && ph[2] < 0.01 && ph[3] < 1e-6, "p_het by depth")
v <- c(4 / 12, 150 / 400, 3 / 40)
check(identical(germline_vaf_fail(v, ph, "cap", 0.35), c(FALSE, TRUE, FALSE)), "cap rule")
check(identical(germline_vaf_fail(v, ph, "betabinom", alpha = 0.01), c(TRUE, FALSE, FALSE)), "het-test rule")
check(identical(germline_vaf_fail(v, ph, "both", 0.35, 0.01), c(TRUE, TRUE, FALSE)), "cap and het test")
# known het sites: matched by genome and alt allele
gl <- data.table(genome = c("G1", "G1", "G2"), chrom = "1", pos = c(10L, 20L, 10L), alt = c("T", "A", "T"),
                 gt = c("het", "hom", "het"))
sm2 <- data.table(sample = c("x", "y"), genome = c("G1", "G3"), tissue = "liver", animal = c("x", "y"), line = "DO")
cn2 <- data.table(sample = c("x", "x", "x", "y"), chrom = "1", pos = c(10L, 10L, 20L, 10L), ref = "C",
                  alt = c("T", "G", "A", "T"), depth = 50L, alt_n = c(24L, 1L, 50L, 25L))
hs <- het_site_counts(cn2, sm2, gl)
check(nrow(hs) == 1 && hs$sample == "x" && hs$alt_n == 24, "het site counts")
check(nrow(het_site_counts(cn2, sm2, gl[, .(genome, chrom, pos)])) == 0, "het site counts need gt")
# mosaic with the het test: site 10 (10/100 + 8/100) rejects het; a 3+3 of
# 10+10 site cannot, so it is not called a mosaic at low depth
cnt_lo <- rbind(cnt, data.table(sample = c("A1_l", "A1_h", "A1_hy"), chrom = "1", pos = 60L, ref = "C",
                                alt = "T", depth = c(10L, 10L, 100L), alt_n = c(3L, 3L, 0L)))
cl_lo <- rbind(cl, data.table(sample = "A1_l", animal = "A1", chrom = "1", pos = 60L, ref = "C", alt = "T"))
fit_m <- data.table(tissue = c("liver", "heart", "hypothalamus"), mu = 0.5, rho = 0.02)
mb <- mosaic_annotate(copy(cl_lo), cnt_lo, ms, mcfg, min_depth = 10, het_fit = fit_m, test = "betabinom", alpha = 0.01)
check(identical(mb$mosaic_class, c("early_embryonic_mosaic", "private_germline", "tissue_private",
                                   "shared_high_vaf", "early_embryonic_mosaic", "single_tissue_animal",
                                   "shared_high_vaf")), "mosaic classes with het test")
check(mb$mosaic_p_het[1] < 1e-6 && mb$mosaic_p_het[7] > 0.01, "mosaic pooled p_het")
mc <- mosaic_annotate(copy(cl_lo), cnt_lo, ms, mcfg, min_depth = 10)
check(mc$mosaic_class[7] == "early_embryonic_mosaic", "cap alone calls the low-depth shared site mosaic")

source("R/signatures.R")
check(length(SBS96) == 96 && length(RNA192) == 192 && !anyDuplicated(RNA192), "channel sets")
# genome rescaling and pooling on samples with real calls (96 rows per group)
ctx <- unique(sbs96_context(SBS96))
gfq <- data.table(context = ctx, count = seq_along(ctx))
sb <- rbindlist(lapply(c("s1", "s2", "s3"), function(x) data.table(
  sample = x, channel = SBS96, n = if (x == "s3") 0L else as.integer(seq_along(SBS96) %% 3),
  opportunity = 100 + seq_along(SBS96))))
sb[, context := sbs96_context(channel)]
rs2 <- rescale_to_genome(copy(sb)[, group := sample], gfq)
check(rs2[group == "s1", abs(sum(n_adj) - sum(n)) < 1e-9] && rs2[group == "s3", all(n_adj == 0)],
      "genome rescaling keeps each group's total; empty group stays 0")
pm <- pooled_matrix(sb[, .(sample, channel, n, opportunity, context)],
                    data.table(sample = c("s1", "s2", "s3"), line = c("A", "A", "B")), "line", gfq)
check(nrow(pm) == 96 && identical(names(pm), c("MutationType", "A", "B")) && sum(pm$A) > 0 && sum(pm$B) == 0,
      "pooled SBS96 matrix")
check(identical(rna192_class(c("TCA", "TGA", "TCA"), c("C", "G", "C"), c("T", "A", "T"), c("+", "-", ".")),
                c("T[C>T]A", "T[C>T]A", NA_character_)), "RNA channel on the transcript strand")
rs <- data.table(MutationType = RNA192, s1 = as.numeric(RNA192 == "A[A>G]A"), s2 = 1 / 192)
f96 <- rna_to_sbs96(rs)
check(f96[MutationType == "T[T>C]T", s1] == 1 && abs(sum(f96$s2) - 1) < 1e-12, "fold RNA-SBS to SBS96")
e <- sbs96_to_rna192(setNames(as.numeric(SBS96 == "A[C>T]G"), SBS96))
check(e[["A[C>T]G"]] == 0.5 && e[["C[G>A]T"]] == 0.5, "strand-symmetric expansion of a DNA signature")
S <- cbind(a = c(0.5, 0.5, 0, 0), b = c(0, 0, 0.5, 0.5))
check(all(abs(fit_exposures(c(10, 10, 30, 30), S) - c(20, 60)) < 1e-6), "EM exposures")
qc <- signature_qc(data.table(MutationType = SBS96, ed = as.numeric(grepl("T>C", SBS96)) / 16))
check(grepl("editing_like", qc$qc_flags), "editing-like signature flagged")

cat(sprintf("all %d R checks passed\n", ok))
