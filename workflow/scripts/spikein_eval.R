# Score one sample's planted SNVs: was each found by Mutect2 (PASS), by the
# beta-binomial caller, and does it pass the final read filters (alt reads,
# both strands, VAF cap or germline-het test)? "both" mirrors the burden
# numerator n_both; spikein_summary derives the primary set's recall
# (primary_set.caller) from these columns. With shearwater.enabled false the
# beta-binomial caller is not run and shearwater is FALSE.
source(file.path(snakemake@scriptdir, "_common.R"))
p <- snakemake@params
smp <- snakemake@wildcards$sample
samples <- read_samples(snakemake@input$samples)
truth <- fread(snakemake@input$truth, sep = "\t", colClasses = list(character = c("sample", "chrom")))
key <- c("chrom", "pos", "ref", "alt")

if (!nrow(truth)) {
  message("no sites planted")
  fwrite(truth[, c(names(truth), "obs_depth", "obs_alt", "obs_alt_f", "obs_alt_r",
                   "obs_vaf", "p_het", "mutect2", "shearwater", "read_filters", "both") := NA][0],
         snakemake@output[[1]], sep = "\t")
  quit(save = "no")
}

mt <- fread(snakemake@input$mutect, sep = "\t",
            colClasses = list(character = c("sample", "chrom", "ref", "alt"), integer = "pos"))
mt <- unique(mt[sample == smp, ..key])[, mutect2 := TRUE]

counts <- read_counts(snakemake@input$counts)
# single-end stranded library: no two-strand test, as in filter_calls
one_strand <- one_strand_libraries(snakemake@input$strandedness, p$layout)[one_strand == TRUE, sample]
is_one_strand <- smp %chin% one_strand
sw <- if (isFALSE(p$sw_enabled)) data.table(chrom = character(), pos = integer(), ref = character(),
                                            alt = character(), shearwater = logical()) else {
  z <- shearwater(counts, samples, rho = p$rho, pseudocount = p$pseudocount,
                  fdr = p$fdr, min_alt = p$sw_min_alt, one_strand = one_strand)
  z[sample == smp & call == TRUE, ..key][, shearwater := TRUE]
}
obs <- counts[sample == smp, .(chrom, pos, ref, alt, obs_depth = depth, obs_alt = alt_n,
                               obs_alt_f = alt_f, obs_alt_r = alt_r)]

ev <- merge(truth, obs, by = key, all.x = TRUE)
ev <- merge(ev, mt, by = key, all.x = TRUE)
ev <- merge(ev, sw, by = key, all.x = TRUE)
for (k in c("mutect2", "shearwater")) set(ev, which(is.na(ev[[k]])), k, FALSE)
for (k in c("obs_alt", "obs_alt_f", "obs_alt_r")) set(ev, which(is.na(ev[[k]])), k, 0L)
max_vaf <- if (is.null(p$max_vaf) || identical(p$max_vaf, "None")) NULL else p$max_vaf
# same germline-VAF rule as filter_calls: cap, het test or both
vtest <- if (is.null(p$germline_vaf_test)) "cap" else p$germline_vaf_test
hcfg <- het_cfg(p$het_test)
fit_path <- unlist(snakemake@input$het_fit)
tissue <- samples$tissue[match(smp, samples$sample)]
het_fit <- if (length(fit_path)) fread(fit_path[1], sep = "\t", colClasses = list(character = "tissue")) else
  het_fit_table(data.table(sample = character(), tissue = character(), chrom = character(), pos = integer(),
                           alt_n = integer(), depth = integer()), tissue, hcfg)
ev[, obs_vaf := fifelse(!is.na(obs_depth) & obs_depth > 0, obs_alt / obs_depth, NA_real_)]
ev[, p_het := het_pvalue(obs_alt, obs_depth, rep(tissue, .N), het_fit)]
ev[, read_filters := (obs_alt_f + obs_alt_r) >= p$min_alt &
       (is_one_strand | (obs_alt_f >= p$min_alt_strand & obs_alt_r >= p$min_alt_strand)) &
       !is.na(obs_vaf) & !germline_vaf_fail(obs_vaf, p_het, vtest, max_vaf, hcfg$alpha)]
ev[, both := mutect2 & shearwater & read_filters]
setcolorder(ev, c("sample", key))
message(sprintf("%d sites: mutect2 %d, shearwater %d, both (+filters) %d",
                nrow(ev), sum(ev$mutect2), sum(ev$shearwater), sum(ev$both)))
fwrite(ev, snakemake@output[[1]], sep = "\t")
