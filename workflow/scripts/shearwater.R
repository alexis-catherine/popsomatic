source(file.path(snakemake@scriptdir, "_common.R"))
samples <- read_samples(snakemake@input$samples)
counts <- read_counts(snakemake@input$counts)
sw <- shearwater(counts, samples, rho = snakemake@params$rho,
                 pseudocount = snakemake@params$pseudocount, fdr = snakemake@params$fdr,
                 min_alt = snakemake@params$min_alt)
message(sprintf("%d tests, %d calls", sum(sw$p < 1), sum(sw$call)))
# Keep tested rows only; untested rows (alt < min_alt) carry no information.
fwrite(sw[p < 1 | call == TRUE], snakemake@output[[1]], sep = "\t")
