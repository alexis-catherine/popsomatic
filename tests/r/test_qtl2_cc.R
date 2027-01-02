# qtl2_map.R on simulated eight-founder (CC-like) data: a planted chr1 QTL
# must give significant peaks with effects and SNP association plots in each
# tissue and the combined scope. The toy workflow (BXD, two founders) never
# reaches the eight-founder SNP plot, which failed on CC ("Columns not found:
# stop", Jan 2027). Run from the repository root: Rscript tests/r/test_qtl2_cc.R
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(".")
tmp <- tempfile("qtl2cc"); dir.create(tmp)
set.seed(3)
F <- LETTERS[1:8]; lines <- sprintf("CC%03d", 1:30); chrs <- c("1", "2", "X")
mk <- rbindlist(lapply(chrs, function(ch) data.table(marker = sprintf("m%s_%d", ch, 1:60), chrom = ch,
                                                      pos = seq(3e6, 90e6, length.out = 60), cM = 0)))
ap <- rbindlist(lapply(lines, function(l) {
  d <- copy(mk)[, unit := l]
  for (f in F) set(d, j = f, value = 0.01)
  for (ch in chrs) { g <- sample(F, 1); d[chrom == ch, (g) := 0.93] }
  d
}))
setcolorder(ap, c("unit", "marker", "chrom", "pos", "cM"))
fwrite(ap, file.path(tmp, "alleleprobs.tsv.gz"), sep = "\t")
s <- CJ(line = lines, sex = c("F", "M"), tissue = c("heart", "kidney"))
s[, `:=`(animal = paste0(line, "_", sex), sample = paste0("GSM", seq_len(.N)), mode = "cc", diet = "",
         population = "CC_UNC", cohort = "cc-CC_UNC", refs = "GRCm39", genome = line, age = "")]
fwrite(s[, .(sample, animal, line, mode, tissue, sex, diet, population, cohort, refs, genome, age)],
       file.path(tmp, "samples.tsv"), sep = "\t")
b <- merge(s[, .(sample, line)], ap[marker == "m1_30", .(line = unit, eff = A + B)], by = "line")
b[, `:=`(callable_bp = 2e7, n_primary = rpois(.N, exp(1 + 2.5 * eff)))]
fwrite(b[, .(sample, n_primary, callable_bp)], file.path(tmp, "burden.tsv"), sep = "\t")
fs <- data.table(chrom = "1", pos = as.integer(seq(20e6, 40e6, by = 2e5)), ref = "A", alt = "G")
for (f in F) set(fs, j = f, value = as.integer(runif(nrow(fs)) < 0.3))
fwrite(fs, file.path(tmp, "founder_snps.tsv.gz"), sep = "\t")
fwrite(data.table("1", c(25e6, 30e6), c(25.5e6, 31e6), c("g1", "g2"), c("Gene1", "Gene2"), "+", "protein_coding"),
       file.path(tmp, "genes.bed"), sep = "\t", col.names = FALSE)

setClass("Snakemake", representation(input = "list", output = "list", params = "list", log = "list",
                                     threads = "numeric", scriptdir = "character"))
snakemake <- new("Snakemake",
  input = list(samples = file.path(tmp, "samples.tsv"), burden = file.path(tmp, "burden.tsv"),
               sbs96 = character(), exposures = character(), rna_sbs = character(),
               alleleprobs = file.path(tmp, "alleleprobs.tsv.gz"), founder_snps = file.path(tmp, "founder_snps.tsv.gz"),
               genes = file.path(tmp, "genes.bed")),
  output = list(peaks = file.path(tmp, "peaks.tsv"), thresholds = file.path(tmp, "thr.tsv"),
                lod = file.path(tmp, "lod.tsv.gz"), inputs = file.path(tmp, "inputs.rds"),
                plots = file.path(tmp, "plots"), notes = file.path(tmp, "notes.txt")),
  params = list(cohort = "cc-CC_UNC", excluded = character(), n_perm = 50L, alpha = 0.05, drop = 1.5,
                primary = list("log_burden"), min_individuals = 10, burden_caller = "primary",
                sex_interaction = TRUE, age_interaction = FALSE, n_perm_int = 50L, min_per_stratum = 5,
                cc_variants = "", mgi_genes = ""),
  log = list(file.path(tmp, "map.log")), threads = 2, scriptdir = file.path(root, "workflow", "scripts"))
res <- tryCatch({ source(file.path(root, "workflow", "scripts", "qtl2_map.R")); NULL },
                error = function(e) conditionMessage(e))
sink(type = "message"); sink()
if (!is.null(res)) { writeLines(tail(readLines(file.path(tmp, "map.log")), 20)); stop("qtl2_map.R failed: ", res) }
pk <- fread(file.path(tmp, "peaks.tsv"))
print(pk[, .(scope, phenotype, model, chr, pos_mb, lod, snp_plot)])
stopifnot(all(c("heart", "kidney", "combined") %in% pk[model == "additive" & chr == "1", scope]),
          all(!is.na(pk[model == "additive", snp_plot])),
          all(file.exists(file.path(tmp, "plots", pk[model == "additive", snp_plot]))))
cat("eight-founder qtl2 test passed\n")
