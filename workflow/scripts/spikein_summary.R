# Recall per sample, line and target VAF, and burden corrected by each
# sample's recall: n_primary / recall_primary (headline) and n_both /
# recall_both. recall_primary uses the primary set's caller
# (primary_set.caller) plus the read filters and primary_set.min_vaf. The
# primary set's flag and class exclusions (APOBEC1-like, known C>U, sense
# A>T) are not applied to planted sites.
# Recall is measured on planted
# SNVs at the sample's own callable sites, so it covers caller and filter
# sensitivity, not alignment bias.
source(file.path(snakemake@scriptdir, "_common.R"))
ev <- rbindlist(lapply(snakemake@input$evals, fread, sep = "\t",
                       colClasses = list(character = c("sample", "chrom"))), fill = TRUE)
pcaller <- if (is.null(snakemake@params$primary_caller)) "mutect2" else snakemake@params$primary_caller
# primary_set.min_vaf applies to planted sites too (on their observed VAF),
# so that recall_primary is the recall of the set n_primary counts
pvaf <- snakemake@params$primary_min_vaf
pvaf <- if (is.null(pvaf)) 0 else as.numeric(pvaf)
if (nrow(ev)) ev[, primary := read_filters & switch(pcaller,
  mutect2 = mutect2, both = mutect2 & shearwater, either = mutect2 | shearwater, shearwater = shearwater) &
  (pvaf <= 0 | (!is.na(obs_vaf) & obs_vaf >= pvaf))]
burden <- fread(snakemake@input$burden, sep = "\t", colClasses = list(character = "sample"))

rec <- function(dt, by) {
  if (!nrow(dt)) return(data.table())
  dt[, .(n_sites = .N, recall_mutect2 = mean(mutect2), recall_shearwater = mean(shearwater),
         recall_read_filters = mean(read_filters), recall_primary = mean(primary), recall_both = mean(both),
         median_depth = as.numeric(median(depth))), by = by]
}
meta <- unique(burden[, .(sample, line, tissue)])
ev <- merge(ev, meta, by = "sample", all.x = TRUE)
# check VAFs (spikein.check_vafs, default 0.3) are reported per VAF only: the
# "all" recall used for the burden correction covers spikein.vafs
chk <- as.numeric(unlist(snakemake@params$check_vafs))
if (nrow(ev)) ev[, check_vaf := round(as.numeric(vaf_target), 6) %in% round(chk, 6)]
est <- if (nrow(ev)) ev[check_vaf == FALSE] else ev
out <- rbindlist(list(
  rec(est, c("sample", "line", "tissue"))[, vaf_target := "all"],
  rec(ev, c("sample", "line", "tissue", "vaf_target"))[, vaf_target := as.character(vaf_target)],
  rec(est, c("line"))[, `:=`(sample = "all", tissue = "all", vaf_target = "all")],
  rec(ev, c("line", "vaf_target"))[, `:=`(sample = "all", tissue = "all",
                                         vaf_target = as.character(vaf_target))]
), fill = TRUE, use.names = TRUE)
if (nrow(out)) {
  out[, check_vaf := vaf_target != "all" & round(suppressWarnings(as.numeric(vaf_target)), 6) %in% round(chk, 6)]
  setcolorder(out, c("sample", "line", "tissue", "vaf_target", "check_vaf"))
  setorder(out, line, sample, vaf_target)
}
fwrite(out, snakemake@output$recall, sep = "\t")

# Recall by founder haplotype (BXD, CC, DO): each planted site gets its
# genome's haplotype at that position ("B/B", "D/D", "B/D", ... or "gap" in a
# breakpoint gap). Equal recall across haplotypes is what a contrast between
# haplotypes (e.g. BXD B vs D lines at a locus) needs (issue #20). Cohorts
# without founder haplotypes get one row per line with haplotype "none".
hap_of_sites <- function(ev, hfile, genomes) {
  if (!length(hfile) || !nrow(ev)) return(rep("none", nrow(ev)))
  h <- fread(hfile, sep = "\t", colClasses = list(character = c("unit", "chrom")))
  g <- unlist(genomes)
  x <- data.table(i = seq_len(nrow(ev)), unit = unname(g[ev$sample]), chrom = ev$chrom,
                  s = as.integer(ev$pos), e = as.integer(ev$pos))
  h <- h[, .(unit, chrom, s = as.integer(start) + 1L, e = as.integer(end),
             haplotype = paste(pmin(hap1, hap2), pmax(hap1, hap2), sep = "/"))]
  setkey(h, unit, chrom, s, e)
  o <- foverlaps(x, h, by.x = c("unit", "chrom", "s", "e"), type = "within", mult = "first", nomatch = NA)
  setorder(o, i)
  fifelse(is.na(o$haplotype), "gap", o$haplotype)
}
if (nrow(ev)) ev[, haplotype := hap_of_sites(ev, unlist(snakemake@input$haplotypes), snakemake@params$genomes)]
fwrite(ev, snakemake@output$sites, sep = "\t")
est <- if (nrow(ev)) ev[check_vaf == FALSE] else ev
bh <- rbindlist(list(
  rec(est, c("line", "haplotype"))[, vaf_target := "all"],
  rec(est, c("haplotype"))[, `:=`(line = "all", vaf_target = "all")],
  rec(ev, c("haplotype", "vaf_target"))[, `:=`(line = "all", vaf_target = as.character(vaf_target))]
), fill = TRUE, use.names = TRUE)
if (nrow(bh)) {
  setcolorder(bh, c("line", "haplotype", "vaf_target"))
  setorder(bh, line, haplotype, vaf_target)
} else bh <- data.table(line = character(), haplotype = character(), vaf_target = character(), n_sites = integer())
fwrite(bh, snakemake@output$by_haplotype, sep = "\t")

ps <- if (nrow(out)) out[sample != "all" & vaf_target == "all", .(sample, n_sites, recall_primary, recall_both)] else
  data.table(sample = character(), n_sites = integer(), recall_primary = numeric(), recall_both = numeric())
b <- merge(burden[, .(sample, line, tissue, callable_bp, primary_set, n_primary, rate_primary, n_both, rate_both)],
           ps, by = "sample", all.x = TRUE)
b[, `:=`(n_primary_corrected = fifelse(recall_primary > 0, n_primary / recall_primary, NA_real_),
         rate_primary_corrected = fifelse(recall_primary > 0, rate_primary / recall_primary, NA_real_),
         n_both_corrected = fifelse(recall_both > 0, n_both / recall_both, NA_real_),
         rate_both_corrected = fifelse(recall_both > 0, rate_both / recall_both, NA_real_))]
fwrite(b, snakemake@output$burden, sep = "\t")
message(sprintf("%d samples, %d sites", uniqueN(ev$sample), nrow(ev)))
