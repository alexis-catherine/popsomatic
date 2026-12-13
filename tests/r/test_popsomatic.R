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

source("R/signatures.R")
check(length(SBS96) == 96 && length(RNA192) == 192 && !anyDuplicated(RNA192), "channel sets")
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
