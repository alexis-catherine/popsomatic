# Shared preamble for Snakemake R scripts: logging and the popsomatic library.
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message"); sink(log_con, type = "output")
source(file.path(snakemake@scriptdir, "..", "..", "R", "popsomatic.R"))
read_samples <- function(path) fread(path, sep = "\t", colClasses = "character")
