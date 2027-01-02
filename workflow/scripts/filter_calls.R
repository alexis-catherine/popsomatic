source(file.path(snakemake@scriptdir, "_common.R"))
p <- snakemake@params
samples <- read_samples(snakemake@input$samples)
rec <- fread(snakemake@input$recurrence, sep = "\t", colClasses = list(character = c("chrom", "ref", "alt")))
# shearwater.enabled: false -> no Shearwater table, Mutect2 calls only
sw_path <- unlist(snakemake@input$shearwater)
# only the Shearwater calls are used here: read those rows, not every tested
# site (1.1 GB compressed for the 376 DO libraries)
sw <- if (length(sw_path)) fread(cmd = paste("gzip -cdf", shQuote(sw_path[1]),
  "| awk -F'\\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == \"call\") c = i; print; next } $c == \"TRUE\"'"),
  sep = "\t", colClasses = list(character = c("chrom", "ref", "alt", "sample"))) else data.table()
if (nrow(sw) && !is.logical(sw$call)) sw[, call := as.logical(call)]
if (!nrow(sw)) sw <- data.table(sample = character(), chrom = character(), pos = integer(),
                                ref = character(), alt = character(), q = numeric(), call = logical())
mutect <- rbindlist(lapply(snakemake@input$mutect, fread, sep = "\t",
                           colClasses = list(character = c("sample", "chrom", "ref", "alt"))),
                    fill = TRUE)
if (!nrow(mutect)) mutect <- data.table(sample = character(), chrom = character(), pos = integer(),
                                        ref = character(), alt = character())
support <- rbindlist(lapply(seq_along(snakemake@input$support), function(i) {
  f <- snakemake@input$support[[i]]
  s <- sub("\\.tsv$", "", basename(f))
  d <- fread(f, sep = "\t", colClasses = list(character = c("chrom", "ref", "alt", "context")))
  if (nrow(d)) d[, sample := s] else NULL
}), fill = TRUE)
if (!nrow(support)) support <- data.table(sample = character(), chrom = character(), pos = integer(),
                                          ref = character(), alt = character(), depth = integer(),
                                          alt_f = integer(), alt_r = integer(), alt_masked_out = integer(),
                                          alt_median_dist = numeric(), context = character())
callable <- rbindlist(lapply(snakemake@input$callable, fread, sep = "\t",
                             colClasses = list(character = c("sample", "ref"))))
empty_bed <- data.table(chrom = character(), start = integer(), end = integer())
bed_samples <- sub("\\.bed$", "", basename(unlist(snakemake@input$callable_beds)))
callable_beds <- setNames(lapply(unlist(snakemake@input$callable_beds), function(f) {
  b <- read_bed(f); if (is.null(b)) empty_bed else b
}), bed_samples)
# candidate calls: Mutect2 PASS and Shearwater calls (their positions are
# all that the coverage and germline tables are looked up at)
cand <- unique(rbindlist(list(mutect[, .(sample, chrom, pos = as.integer(pos))],
                              sw[call == TRUE, .(sample, chrom, pos = as.integer(pos))])))
# cohort coverage: only the intervals holding a candidate position
coverage <- read_coverage_at(snakemake@input$coverage, cand$chrom, cand$pos, tmpdir = job_tmpdir())
message(sprintf("cohort coverage: %d intervals at %d candidate positions", nrow(coverage), uniqueN(cand[, .(chrom, pos)])))
c2u_path <- unlist(snakemake@input$c2u)
foreign_path <- unlist(snakemake@input$foreign)
foreign <- if (length(foreign_path)) fread(foreign_path[1], sep = "\t", colClasses = list(
  character = c("chrom", "ref", "alt", "founder_snp", "other_strain_germline"), integer = "pos")) else NULL
# alleles that foreign_alleles blocks can't be called: take them out of the
# callable bases; those beside a run leave the primary set's bases only
blocked_share <- function(path) if (length(path)) foreign_blocked_share(fread(path[1], sep = "\t")) else 0
callable <- shrink_callable(callable, blocked_share(unlist(snakemake@input$foreign_opportunity)),
                            blocked_share(unlist(snakemake@input$homopolymer_opportunity)))
# known germline sites (GBRS / BXD haplotypes): het rows at a subsample of
# het positions for the het model, and rows at the candidate calls
germ <- read_germline_sites(unlist(snakemake@input$germline),
                            if ("genome" %in% names(samples))
                              merge(cand, samples[, .(sample, genome)], by = "sample")[, .(genome, chrom, pos)],
                            het_cfg(p$het_test)$max_fit_positions, tmpdir = job_tmpdir())
message(sprintf("known germline: %d het rows at %d het positions (model fit); %d rows at candidate calls",
                nrow(germ$het), uniqueN(germ$het[, .(chrom, pos)]), nrow(germ$calls)))
# Cohort counts only at the positions used below (Mutect2 calls, Shearwater
# calls, known germline het sites): every use of the matrix in this script
# is a merge on those positions, and the whole matrix of a large cohort
# does not fit in memory.
keep_pos <- unique(rbindlist(list(cand[, .(chrom, pos)], germ$het[, .(chrom, pos)])))
counts <- read_counts(snakemake@input$counts, keep = keep_pos)
message(sprintf("cohort counts: %d sample x site-allele rows at %d positions", nrow(counts), nrow(keep_pos)))
mode_cfg <- p$mode_cfg
if (is.null(mode_cfg$max_vaf) || identical(mode_cfg$max_vaf, "None")) mode_cfg$max_vaf <- NULL
cohort_samples <- samples[sample %chin% callable$sample]

# germline-het model per tissue (filters.germline_vaf_test, filters.het_test):
# fitted on known het sites (GBRS / BXD haplotypes; the germline sites table
# needs its gt column), else the configured defaults
het_counts <- het_site_counts(counts, cohort_samples, germ$het)
het_fit <- het_fit_table(het_counts, unique(cohort_samples$tissue), p$het_test)
message(sprintf("germline-het model: %d known het site x sample rows; per tissue: %s", nrow(het_counts),
                paste(sprintf("%s %s mu=%.3f rho=%.4f", het_fit$tissue, het_fit$source, het_fit$mu, het_fit$rho),
                      collapse = "; ")))
fwrite(het_fit, snakemake@output$het_fit, sep = "\t")

excluded <- intersect(excluded_samples(p), cohort_samples$sample)
# primary_set.min_site_tissues: the primary set's callable bases are those
# callable in enough of the animal's tissues, as its calls are
site_k <- primary_cfg(p$primary)$min_site_tissues
if (site_k > 1) {
  callable <- restrict_primary_callable(callable, site_tissue_share(callable_beds, cohort_samples, site_k, excluded))
  message(sprintf("primary set: sites callable in >= %d tissues of the animal; %.1f%% of callable bases kept (median library)",
                  site_k, 100 * median(callable$site_tissue_share)))
}
# single-end stranded libraries: no two-strand read test (measured per library)
strand_libs <- one_strand_libraries(snakemake@input$strandedness, p$layout)
one_strand <- strand_libs[one_strand == TRUE, sample]
message(sprintf("%d of %d libraries are single-end stranded: two-strand test not applied%s",
                length(one_strand), nrow(strand_libs),
                if (length(one_strand)) paste0(" (", paste(head(one_strand, 5), collapse = ", "),
                                              if (length(one_strand) > 5) ", ..." else "", ")") else ""))
calls <- build_calls(
  mutect = mutect, sw = sw, counts = counts, rec = rec, support = support,
  samples = cohort_samples, mode_cfg = mode_cfg,
  p = list(cross_min_alt = p$cross_min_alt, min_depth = p$min_depth, min_alt = p$min_alt,
           min_alt_strand = p$min_alt_strand, apobec_flag_only = p$apobec_flag_only,
           ag_policy = p$ag_policy, min_covered_animals = p$min_covered_animals,
           mosaic = p$mosaic, germline_vaf_test = p$germline_vaf_test, het_test = p$het_test,
           primary = p$primary, excluded = excluded, one_strand = one_strand),
  genes = read_genes(snakemake@input$genes), editing = read_bed(snakemake@input$editing),
  repeats = read_bed(snakemake@input$repeats), exclude = rbindlist(lapply(unlist(snakemake@input$exclude), read_bed)),
  ibd = read_bed(snakemake@input$ibd), callable_beds = callable_beds,
  utr3 = read_bed(snakemake@input$utr3, ncol = 6), coverage = coverage, germline = germ$calls,
  c2u = if (length(c2u_path)) read_bed(c2u_path[1]) else NULL,
  het_fit = het_fit, foreign = foreign
)
message(sprintf("%d candidate calls, %d PASS", nrow(calls), if (nrow(calls)) sum(calls$pass) else 0L))
fwrite(calls, snakemake@output$calls, sep = "\t")

# early embryonic mosaic variants (animals with >= 2 tissues), without the
# exclude_samples libraries
mosaic_samples <- cohort_samples[!sample %chin% excluded]
mt <- mosaic_table(calls)
ms <- mosaic_summary(mt, animal_shared_callable(callable_beds, mosaic_samples,
                                                if (is.null(p$mosaic$min_tissues)) 2L else p$mosaic$min_tissues),
                     mosaic_samples)
fwrite(mt, snakemake@output$mosaic, sep = "\t")
fwrite(ms$burden, snakemake@output$mosaic_burden, sep = "\t")
fwrite(ms$spectrum, snakemake@output$mosaic_spectrum, sep = "\t")
fwrite(ms$sharing, snakemake@output$mosaic_sharing, sep = "\t")
message(sprintf("%d early embryonic mosaic variants in %d animals (%d libraries excluded)", nrow(mt),
                if (nrow(mt)) uniqueN(mt$animal) else 0L, length(excluded)))
pass_cols <- c("sample", "chrom", "pos", "ref", "alt", "caller", "primary", "class_tx", "vaf", "homopolymer_run", "alt_run")
fwrite(if (nrow(calls)) calls[pass == TRUE, ..pass_cols] else data.table(sample = character(), chrom = character(), pos = integer(), ref = character(), alt = character(), caller = character(), primary = logical(), class_tx = character(), vaf = numeric(), homopolymer_run = logical(), alt_run = integer()),
       snakemake@output$passed, sep = "\t")
pcfg <- primary_cfg(p$primary)
message(sprintf("primary call set: %s", primary_label(pcfg)))
fwrite(burden_table(calls, callable, cohort_samples, pcfg), snakemake@output$burden, sep = "\t")
fwrite(spectrum_table(calls, pcfg), snakemake@output$spectrum, sep = "\t")
source(file.path(snakemake@scriptdir, "..", "..", "R", "signatures.R"))
trinuc <- rbindlist(lapply(snakemake@input$trinuc, fread, sep = "\t", colClasses = list(character = c("sample", "context"))))
# signatures.call_set: primary (default) or a caller set, editing class out
sig_calls <- if (nrow(calls)) calls[pass == TRUE & editing_class == FALSE] else calls
if (nrow(sig_calls)) sig_calls <- sig_calls[call_set_mask(sig_calls, p$sig_set, pcfg)]
# one-strand classes (sense G>A, sense T>C, ...) are scaled by the callable
# sense bases of the orientation that is counted
strand_trinuc <- rbindlist(lapply(snakemake@input$strand_trinuc, fread, sep = "\t",
                                  colClasses = list(character = c("sample", "context"))))
ag_policy <- if (is.null(p$ag_policy)) "strand_aware" else p$ag_policy
sig_cfg <- if (identical(p$sig_set, "primary")) pcfg else
  modifyList(pcfg, list(exclude = character(), exclude_tx = character(), min_vaf = 0, homopolymer_run = 0L))
# primary_set.min_site_tissues: the same share of each library's opportunity
prim_strand <- scale_opportunity(strand_trinuc, callable)
sig_prim <- identical(p$sig_set, "primary")
fwrite(sbs96_table(sig_calls, if (sig_prim) scale_opportunity(trinuc, callable) else trinuc,
                   if (sig_prim) prim_strand else strand_trinuc, strand_classes(sig_cfg, ag_policy)),
       snakemake@output$sbs96, sep = "\t")
fwrite(strand_rate_table(calls, scale_opportunity(callable, callable, paste0("callable_", c("A", "C", "G", "T"))),
                         prim_strand, pcfg, ag_policy),
       snakemake@output$spectrum_rates, sep = "\t")

idx <- rbindlist(lapply(snakemake@input$editing_index, fread, sep = "\t",
                        colClasses = list(character = "sample")))
ed <- editing_estimates(calls, rec, genes = read_genes(snakemake@input$genes),
                        editing = read_bed(snakemake@input$editing),
                        repeats = read_bed(snakemake@input$repeats), index = idx,
                        samples = cohort_samples,
                        cluster_window = if (is.null(p$artifact_window)) 2000L else p$artifact_window)
fwrite(ed, snakemake@output$editing, sep = "\t")
