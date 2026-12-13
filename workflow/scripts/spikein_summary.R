# Recall per sample, line and target VAF, and burden corrected by each
# sample's recall (n_both / recall_both). Recall is measured on planted
# SNVs at the sample's own callable sites, so it covers caller and filter
# sensitivity, not alignment bias.
source(file.path(snakemake@scriptdir, "_common.R"))
ev <- rbindlist(lapply(snakemake@input$evals, fread, sep = "\t",
                       colClasses = list(character = c("sample", "chrom"))), fill = TRUE)
burden <- fread(snakemake@input$burden, sep = "\t", colClasses = list(character = "sample"))
fwrite(ev, snakemake@output$sites, sep = "\t")

rec <- function(dt, by) {
  if (!nrow(dt)) return(data.table())
  dt[, .(n_sites = .N, recall_mutect2 = mean(mutect2), recall_shearwater = mean(shearwater),
         recall_read_filters = mean(read_filters), recall_both = mean(both),
         median_depth = as.numeric(median(depth))), by = by]
}
meta <- unique(burden[, .(sample, line, tissue)])
ev <- merge(ev, meta, by = "sample", all.x = TRUE)
out <- rbindlist(list(
  rec(ev, c("sample", "line", "tissue"))[, vaf_target := "all"],
  rec(ev, c("sample", "line", "tissue", "vaf_target"))[, vaf_target := as.character(vaf_target)],
  rec(ev, c("line"))[, `:=`(sample = "all", tissue = "all", vaf_target = "all")],
  rec(ev, c("line", "vaf_target"))[, `:=`(sample = "all", tissue = "all",
                                         vaf_target = as.character(vaf_target))]
), fill = TRUE, use.names = TRUE)
if (nrow(out)) {
  setcolorder(out, c("sample", "line", "tissue", "vaf_target"))
  setorder(out, line, sample, vaf_target)
}
fwrite(out, snakemake@output$recall, sep = "\t")

ps <- if (nrow(out)) out[sample != "all" & vaf_target == "all", .(sample, n_sites, recall_both)] else
  data.table(sample = character(), n_sites = integer(), recall_both = numeric())
b <- merge(burden[, .(sample, line, tissue, callable_bp, n_both, rate_both)], ps,
           by = "sample", all.x = TRUE)
b[, `:=`(n_both_corrected = fifelse(recall_both > 0, n_both / recall_both, NA_real_),
         rate_both_corrected = fifelse(recall_both > 0, rate_both / recall_both, NA_real_))]
fwrite(b, snakemake@output$burden, sep = "\t")
message(sprintf("%d samples, %d sites", uniqueN(ev$sample), nrow(ev)))
