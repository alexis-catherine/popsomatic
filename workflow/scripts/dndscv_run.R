# dN/dS for a cohort's PASS calls (outside the RNA-editing class), with the
# reference built from the same assembly the calls are in. No covariates
# (dndscv's covariates are human-only), so cv = NULL.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages({library(dndscv); library(data.table)})
p <- snakemake@params
calls <- fread(snakemake@input$calls, sep = "\t", colClasses = list(character = c("sample", "chrom")))
keep <- calls$pass == TRUE & calls$editing_class == FALSE &
  !calls$sample %in% as.character(unlist(p$excluded))  # exclude_samples:
# primary: the primary set (calls$primary, written by filter_calls)
if (p$caller == "primary") keep <- keep & calls$primary %in% TRUE
if (p$caller == "either") keep <- keep & calls$caller %in% c("both", "mutect2", "shearwater")
if (p$caller == "both") keep <- keep & calls$caller == "both"
if (p$caller == "mutect2") keep <- keep & calls$caller %in% c("both", "mutect2")
if (p$caller == "shearwater") keep <- keep & calls$caller %in% c("both", "shearwater")
mut <- calls[keep, .(sampleID = sample, chr = chrom, pos, ref, mut = alt)]
empty <- function(msg) {
  fwrite(data.table(name = character(), mle = numeric(), cilow = numeric(), cihigh = numeric(),
                    note = msg), snakemake@output$global_, sep = "\t")
  fwrite(data.table(gene_name = character()), snakemake@output$genes, sep = "\t")
}
if (nrow(mut) < p$min_mutations) {
  empty(sprintf("%d mutations, fewer than dndscv.min_mutations (%d)", nrow(mut), p$min_mutations))
} else {
  res <- dndscv(as.data.frame(mut), refdb = snakemake@input$refdb, cv = NULL,
                max_muts_per_gene_per_sample = p$max_per_gene,
                max_coding_muts_per_sample = p$max_per_sample, outmats = FALSE)
  g <- as.data.table(res$globaldnds)
  g[, note := sprintf("%d mutations, %d samples", nrow(mut), uniqueN(mut$sampleID))]
  fwrite(g, snakemake@output$global_, sep = "\t")
  fwrite(as.data.table(res$sel_cv), snakemake@output$genes, sep = "\t")
}
