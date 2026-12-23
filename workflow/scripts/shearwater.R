source(file.path(snakemake@scriptdir, "_common.R"))
samples <- read_samples(snakemake@input$samples)
p <- snakemake@params
# One genomic bin at a time (memory follows the largest bin, not the cohort
# matrix); multiple testing once over all bins' tested rows.
tested <- counts_by_bin(snakemake@input$counts, function(counts) {
  z <- shearwater_p(counts, samples, rho = p$rho, pseudocount = p$pseudocount, min_alt = p$min_alt)
  z[alt_n >= p$min_alt]
}, tmpdir = job_tmpdir())
sw <- shearwater_q(tested, fdr = p$fdr, min_alt = p$min_alt)
message(sprintf("%d tests, %d calls", sum(sw$p < 1), sum(sw$call)))
# Keep tested rows only; untested rows (alt < min_alt) carry no information.
fwrite(sw[p < 1 | call == TRUE], snakemake@output[[1]], sep = "\t")
