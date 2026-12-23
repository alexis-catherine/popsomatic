source(file.path(snakemake@scriptdir, "_common.R"))
samples <- read_samples(snakemake@input$samples)
n_rows <- 0
# One genomic bin at a time: recurrence is per site, so this gives the same
# table as the whole matrix, in a fraction of the memory.
rec <- counts_by_bin(snakemake@input$counts, function(counts) {
  n_rows <<- n_rows + nrow(counts)
  recurrence_table(counts, samples, min_alt = snakemake@params$min_alt,
                   min_vaf = snakemake@params$min_vaf)
}, tmpdir = job_tmpdir())
message(sprintf("%.0f sample x site-allele rows", n_rows))
fwrite(rec, snakemake@output$table, sep = "\t")
n <- write_pon_vcf(rec, snakemake@params$min_animals, snakemake@input$fai, snakemake@output$vcf)
message(sprintf("panel of normals: %d site-alleles in >= %d animals", n, snakemake@params$min_animals))
