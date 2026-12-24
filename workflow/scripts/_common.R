# Shared preamble for Snakemake R scripts: logging and the popsomatic library.
log_con <- file(snakemake@log[[1]], open = "wt")
sink(log_con, type = "message"); sink(log_con, type = "output")
source(file.path(snakemake@scriptdir, "..", "..", "R", "popsomatic.R"))
read_samples <- function(path) fread(path, sep = "\t", colClasses = "character")
# Libraries named in exclude_samples: (character(0) when there are none)
excluded_samples <- function(params) as.character(unlist(params$excluded))
# Large integer columns (callable bases, read totals summed over deep
# libraries) come back from fread as integer64, and arithmetic on them
# without bit64 loaded gives values that fifelse() rejects. Read them as
# doubles instead.
options(datatable.integer64 = "double")
# The job's tmpdir (profile default-resources tmpdir), else R's own.
job_tmpdir <- function() {
  d <- tryCatch(snakemake@resources[["tmpdir"]], error = function(e) NULL)
  if (is.null(d) || !nzchar(d) || identical(d, "<TBD>")) tempdir() else d
}
