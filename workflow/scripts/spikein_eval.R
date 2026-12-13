# Score one sample's planted SNVs: was each found by Mutect2 (PASS), by the
# beta-binomial caller, and does it pass the final read filters (alt reads,
# both strands, VAF ceiling)? "both" mirrors the burden numerator n_both.
source(file.path(snakemake@scriptdir, "_common.R"))
p <- snakemake@params
smp <- snakemake@wildcards$sample
samples <- read_samples(snakemake@input$samples)
truth <- fread(snakemake@input$truth, sep = "\t", colClasses = list(character = c("sample", "chrom")))
key <- c("chrom", "pos", "ref", "alt")

if (!nrow(truth)) {
  message("no sites planted")
  fwrite(truth[, c(names(truth), "obs_depth", "obs_alt", "obs_alt_f", "obs_alt_r",
                   "mutect2", "shearwater", "read_filters", "both") := NA][0],
         snakemake@output[[1]], sep = "\t")
  quit(save = "no")
}

mt <- fread(snakemake@input$mutect, sep = "\t",
            colClasses = list(character = c("sample", "chrom", "ref", "alt"), integer = "pos"))
mt <- unique(mt[sample == smp, ..key])[, mutect2 := TRUE]

counts <- read_counts(snakemake@input$counts)
sw <- shearwater(counts, samples, rho = p$rho, pseudocount = p$pseudocount,
                 fdr = p$fdr, min_alt = p$sw_min_alt)
sw <- sw[sample == smp & call == TRUE, ..key][, shearwater := TRUE]
obs <- counts[sample == smp, .(chrom, pos, ref, alt, obs_depth = depth, obs_alt = alt_n,
                               obs_alt_f = alt_f, obs_alt_r = alt_r)]

ev <- merge(truth, obs, by = key, all.x = TRUE)
ev <- merge(ev, mt, by = key, all.x = TRUE)
ev <- merge(ev, sw, by = key, all.x = TRUE)
for (k in c("mutect2", "shearwater")) set(ev, which(is.na(ev[[k]])), k, FALSE)
for (k in c("obs_alt", "obs_alt_f", "obs_alt_r")) set(ev, which(is.na(ev[[k]])), k, 0L)
max_vaf <- if (is.null(p$max_vaf)) Inf else p$max_vaf
ev[, read_filters := (obs_alt_f + obs_alt_r) >= p$min_alt &
       obs_alt_f >= p$min_alt_strand & obs_alt_r >= p$min_alt_strand &
       !is.na(obs_depth) & obs_depth > 0 & obs_alt / pmax(obs_depth, 1) <= max_vaf]
ev[, both := mutect2 & shearwater & read_filters]
setcolorder(ev, c("sample", key))
message(sprintf("%d sites: mutect2 %d, shearwater %d, both (+filters) %d",
                nrow(ev), sum(ev$mutect2), sum(ev$shearwater), sum(ev$both)))
fwrite(ev, snakemake@output[[1]], sep = "\t")
