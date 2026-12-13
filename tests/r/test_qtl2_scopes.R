# Exercises qtl2_map.R's combined (all-tissue) scope, tissue-specific effects
# and the sex and age interaction models, which the toy workflow (one BXD
# tissue, one age) does not reach. Run from .test/ after the smoke run:
#   Rscript ../tests/r/test_qtl2_scopes.R
suppressPackageStartupMessages(library(data.table))
root <- normalizePath("..")
tmp <- Sys.getenv("QTL2_TEST_DIR", tempfile("qtl2scopes")); dir.create(tmp, showWarnings = FALSE)
set.seed(2)

s <- fread("results/samples.resolved.tsv", colClasses = "character")[cohort == "bxd-BXD_test"]
k <- copy(s)[, `:=`(sample = sub("_liver$", "_kidney", sample), tissue = "kidney")]
s2 <- rbind(s, k)
s2[, age := ifelse(line %in% c("BXD1", "BXD2", "BXD5", "BXD6"), "8", "16")]  # balanced against sex
fwrite(s2, file.path(tmp, "samples.tsv"), sep = "\t")
b <- fread("results/calls/B6toy/bxd-BXD_test.burden.tsv", colClasses = list(character = "sample"))
bk <- copy(b)[, `:=`(sample = sub("_liver$", "_kidney", sample), tissue = "kidney",
                    n_shearwater = n_shearwater + rpois(.N, 2))]
fwrite(rbind(b, bk), file.path(tmp, "burden.tsv"), sep = "\t")

setClass("Snakemake", representation(input = "list", output = "list", params = "list", log = "list",
                                     scriptdir = "character"))
snakemake <- new("Snakemake",
  input = list(samples = file.path(tmp, "samples.tsv"), burden = file.path(tmp, "burden.tsv"),
               sbs96 = character(), exposures = character(), rna_sbs = character(),
               alleleprobs = "results/genotypes/bxd-BXD_test/alleleprobs.tsv.gz",
               founder_snps = "results/qtl2/bxd-BXD_test/founder_snps.tsv.gz",
               genes = "results/refs/B6toy/genes.bed"),
  output = list(peaks = file.path(tmp, "peaks.tsv"), thresholds = file.path(tmp, "thr.tsv"),
                lod = file.path(tmp, "lod.tsv.gz"), inputs = file.path(tmp, "inputs.rds"),
                plots = file.path(tmp, "plots"), notes = file.path(tmp, "notes.txt")),
  params = list(cohort = "bxd-BXD_test", n_perm = 10, alpha = 1, drop = 1.5, primary = list("log_burden"),
                min_individuals = 6, burden_caller = "shearwater", sex_interaction = TRUE,
                age_interaction = TRUE, n_perm_int = 5, min_per_stratum = 3, cc_variants = "",
                mgi_genes = ""),
  log = list(file.path(tmp, "map.log")),
  scriptdir = file.path(root, "workflow", "scripts"))
source(file.path(root, "workflow", "scripts", "qtl2_map.R"))
while (sink.number() > 0) sink()
while (sink.number(type = "message") != 2) sink(type = "message")

pk <- fread(file.path(tmp, "peaks.tsv"))
ok <- 0L
check <- function(cond, msg) { if (!isTRUE(cond)) stop("FAILED: ", msg, call. = FALSE); ok <<- ok + 1L }
thr <- fread(file.path(tmp, "thr.tsv"))
check(all(c("liver", "kidney", "combined") %in% thr$scope), "per-tissue and combined scopes scanned")
check(all(c("additive", "sex_interactive", "age_interactive") %in% thr$model), "additive, sex and age models")
check(any(pk$scope == "combined"), "combined peaks")
cmb <- pk[scope == "combined" & model == "additive"]
check(nrow(cmb) > 0 && all(!is.na(cmb$tissue_effects_plot)) && all(!is.na(cmb$het_p)), "tissue effects and heterogeneity at combined peaks")
check(all(grepl("liver:", cmb$tissue_lods) & grepl("kidney:", cmb$tissue_lods)), "per-tissue LOD at combined peaks")
check(all(file.exists(file.path(tmp, "plots", na.omit(c(pk$effects_plot, pk$tissue_effects_plot))))), "plots written")
inp <- readRDS(file.path(tmp, "inputs.rds"))
check(nrow(inp$combined$pheno) == 8 && nrow(inp$liver$pheno) == 8, "combined scope has one row per animal")
check(any(grepl("Combined scope", readLines(file.path(tmp, "notes.txt")))), "approach note written")
cat(sprintf("all %d qtl2 scope checks passed\n", ok))
