source(file.path(snakemake@scriptdir, "_common.R"))
samples <- read_samples(snakemake@input$samples)
counts <- read_counts(snakemake@input$counts)
message(sprintf("%d sample x site-allele rows", nrow(counts)))
rec <- recurrence_table(counts, samples, min_alt = snakemake@params$min_alt,
                        min_vaf = snakemake@params$min_vaf)
fwrite(rec, snakemake@output$table, sep = "\t")
n <- write_pon_vcf(rec, snakemake@params$min_animals, snakemake@input$fai, snakemake@output$vcf)
message(sprintf("panel of normals: %d site-alleles in >= %d animals", n, snakemake@params$min_animals))
