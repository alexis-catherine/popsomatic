# Cohort summary of APOBEC1 (C-to-U) editing per library.
#
# Per library (<cohort>.apobec1.tsv):
#   site_*            known sites: n_sites, n_covered (depth >= min_depth with
#                     the expected reference base), pooled edited fraction
#                     (sum edited / sum depth over covered sites; weighted to
#                     the most-read sites), and the mean of per-site fractions
#   apob_c6666_*      the canonical Apob site alone
#   utr3_c2u_index    sense C-to-U reads per sense C read in callable 3' UTRs
#   utr3_g2a_index    the same for sense G-to-A (noise baseline)
#   utr3_c2u_excess   c2u minus g2a: the part above sequencing/RT noise
#   apobec1_cpm       Apobec1 fragments per million uniquely mapped fragments
#   apobec1_fpkm      the same per kb of merged Apobec1 exons
# By tissue (<cohort>.apobec1_by_tissue.tsv): medians and ranges across
# libraries, for a first look at tissue differences.
suppressPackageStartupMessages(library(data.table))
# Read totals summed over deep libraries can pass 2^31 and come back from
# fread as integer64, which fifelse() below rejects without bit64: read them
# as doubles.
options(datatable.integer64 = "double")
log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "message")

min_depth <- as.integer(snakemake@params$min_depth)
meta <- fread(snakemake@input$samples, sep = "\t", colClasses = "character")
read_all <- function(paths) {
  rbindlist(lapply(paths, fread, sep = "\t", colClasses = list(character = "sample")), fill = TRUE)
}
idx <- read_all(unlist(snakemake@input$index))
sites <- read_all(unlist(snakemake@input$sites))
if (nrow(sites)) {
  sites[, chrom := as.character(chrom)]
  sites[, frac := fifelse(depth > 0 & ref_ok %in% c(1, "1", TRUE), edited / depth, NA_real_)]
  sites[, covered := depth >= min_depth & ref_ok %in% c(1, "1", TRUE)]
}

per <- copy(idx)
if (nrow(sites)) {
  s <- sites[, .(
    site_n = .N,
    site_n_covered = sum(covered),
    site_depth = sum(depth[covered]),
    site_edited = sum(edited[covered]),
    site_mean_frac = if (any(covered)) mean(frac[covered]) else NA_real_,
    site_n_edited = sum(covered & edited > 0)
  ), by = sample]
  s[, site_index := fifelse(site_depth > 0, site_edited / site_depth, NA_real_)]
  apob <- sites[name == "Apob_C6666", .(sample, apob_c6666_depth = depth, apob_c6666_edited = edited,
                                        apob_c6666_frac = frac)]
  per <- merge(per, s, by = "sample", all.x = TRUE)
  per <- merge(per, apob, by = "sample", all.x = TRUE)
}
ratio <- function(a, b) {
  a <- as.numeric(a); b <- as.numeric(b)
  fifelse(b > 0, a / b, NA_real_)
}
per[, `:=`(
  utr3_c2u_index = ratio(utr3_c2u, utr3_c_cov),
  utr3_g2a_index = ratio(utr3_g2a, utr3_g_cov)
)]
per[, utr3_c2u_excess := utr3_c2u_index - utr3_g2a_index]
per[, apobec1_frags := suppressWarnings(as.numeric(apobec1_frags))]
per[, apobec1_cpm := ratio(apobec1_frags * 1e6, unique_frags)]
per[, apobec1_fpkm := ratio(apobec1_cpm * 1e3, apobec1_exon_bp)]

keep <- intersect(c("sample", "animal", "line", "tissue", "sex", "diet"), names(meta))
per <- merge(meta[, ..keep], per, by = "sample", all.y = TRUE)
fwrite(per, snakemake@output$per_sample, sep = "\t", na = "NA", quote = FALSE)
fwrite(if (nrow(sites)) merge(meta[, ..keep], sites, by = "sample", all.y = TRUE) else sites,
       snakemake@output$sites, sep = "\t", na = "NA", quote = FALSE)

grp <- intersect(c("tissue", "line"), names(per))
med <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
rng <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
cols <- intersect(c("site_index", "site_mean_frac", "apob_c6666_frac", "utr3_c2u_index",
                    "utr3_g2a_index", "utr3_c2u_excess", "apobec1_cpm"), names(per))
bt <- per[, c(list(n_libraries = .N),
              setNames(lapply(cols, function(cc) med(get(cc))), paste0(cols, "_median")),
              setNames(lapply(cols, function(cc) rng(get(cc), min)), paste0(cols, "_min")),
              setNames(lapply(cols, function(cc) rng(get(cc), max)), paste0(cols, "_max"))),
          by = grp]
fwrite(bt, snakemake@output$by_tissue, sep = "\t", na = "NA", quote = FALSE)
message(sprintf("%d libraries; %d known sites per library", nrow(per),
                if (nrow(sites)) max(per$site_n, na.rm = TRUE) else 0L))
