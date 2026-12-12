# Per sample: own-reference PASS calls, how many lift to the common reference,
# and how many of those are PASS / any candidate there.
source(file.path(snakemake@scriptdir, "_common.R"))
own <- fread(snakemake@input$own, sep = "\t", colClasses = list(character = c("sample", "chrom", "ref", "alt")))
lifted <- fread(snakemake@input$lifted, sep = "\t",
                colClasses = list(character = c("sample", "chrom", "src_chrom", "ref", "alt")))
common <- fread(snakemake@input$common_calls, sep = "\t",
                colClasses = list(character = c("sample", "chrom", "ref", "alt")))
key <- c("sample", "chrom", "pos", "alt")
if (nrow(lifted) && nrow(common)) {
  m <- merge(lifted, common[, .(sample, chrom, pos, alt, common_pass = pass, common_filters = filters)],
             by = key, all.x = TRUE)
} else {
  m <- copy(lifted)[, `:=`(common_pass = NA, common_filters = NA_character_)]
}
s <- own[, .(own_pass = .N), by = sample]
l <- if (nrow(m)) {
  m[, .(lifted = .N, common_pass = sum(common_pass %in% TRUE),
        common_candidate = sum(!is.na(common_filters))), by = sample]
} else {
  data.table(sample = character(), lifted = integer(), common_pass = integer(), common_candidate = integer())
}
out <- merge(s, l, by = "sample", all.x = TRUE)
for (c in c("lifted", "common_pass", "common_candidate")) out[is.na(get(c)), (c) := 0L]
out[, frac_common_pass := fifelse(lifted > 0, common_pass / lifted, NA_real_)]
fwrite(out, snakemake@output[[1]], sep = "\t")
