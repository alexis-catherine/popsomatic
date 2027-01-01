source(file.path(snakemake@scriptdir, "_common.R"))
samples <- read_samples(snakemake@input$samples)
# Plain variables: inside data.table [ ], a name like `p` would mean the
# p-value column, not the params list.
rho <- snakemake@params$rho
pseudocount <- snakemake@params$pseudocount
fdr <- snakemake@params$fdr
min_alt <- snakemake@params$min_alt
# single-end stranded libraries: both strands pooled (no reads on the other)
one_strand <- one_strand_libraries(snakemake@input$strandedness, snakemake@params$layout)[one_strand == TRUE, sample]
message(sprintf("%d single-end stranded libraries tested on pooled strands", length(one_strand)))
# One genomic bin at a time (memory follows the largest bin, not the cohort
# matrix); multiple testing once over all bins' tested rows.
tested <- counts_by_bin(snakemake@input$counts, function(counts) {
  z <- shearwater_p(counts, samples, rho = rho, pseudocount = pseudocount, min_alt = min_alt,
                    one_strand = one_strand)
  z[z$alt_n >= min_alt]
}, tmpdir = job_tmpdir())
sw <- shearwater_q(tested, fdr = fdr, min_alt = min_alt)
message(sprintf("%d tests, %d calls", sum(sw$p < 1), sum(sw$call)))
# Keep tested rows only; untested rows (alt < min_alt) carry no information.
fwrite(sw[p < 1 | call == TRUE], snakemake@output[[1]], sep = "\t")
