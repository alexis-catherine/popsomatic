# Per-sample and pooled SBS96 matrices for SigProfiler, rescaled from each
# sample's callable-territory trinucleotide opportunity to genome context.
source(file.path(snakemake@scriptdir, "_common.R"))
source(file.path(snakemake@scriptdir, "..", "..", "R", "signatures.R"))
samples <- read_samples(snakemake@input$samples)
sbs <- rbindlist(lapply(snakemake@input$sbs96, fread, sep = "\t",
                        colClasses = list(character = c("sample", "channel"))))
sbs <- sbs[sample %chin% setdiff(samples$sample, excluded_samples(snakemake@params))]
gf <- fread(snakemake@input$genome_trinuc)
# signatures.strand_corrected: fit the catalogs in which channels counted on
# one transcript strand are scaled to both strands (sbs96_table)
if (isTRUE(snakemake@params$strand_corrected) && "n_strand_corrected" %in% names(sbs))
  sbs[, n := fifelse(is.na(n_strand_corrected), 0, n_strand_corrected)]
sbs[, context := sbs96_context(channel)]
pool_by <- unlist(snakemake@params$pool_by)
pooled <- pooled_matrix(sbs[, .(sample, channel, n, opportunity, context)], samples, pool_by, gf)
fwrite(pooled, snakemake@output$pooled, sep = "\t")
per <- copy(sbs)[, group := sample]
per <- rescale_to_genome(per, gf)
m <- dcast(per, channel ~ group, value.var = "n_adj", fill = 0)
for (j in names(m)[-1]) set(m, j = j, value = round(m[[j]]))
setnames(m, "channel", "MutationType")
fwrite(m[match(SBS96, MutationType)], snakemake@output$per_sample, sep = "\t")
message(sprintf("pooled groups: %d; samples: %d; mutations: %d",
                ncol(pooled) - 1, ncol(m) - 1, sum(sbs$n)))
