# QC of de novo signatures (artifact-like flags) and long per-sample
# exposures with each signature's kind (de novo, COSMIC, RNA-SBS nuisance).
source(file.path(snakemake@scriptdir, "_common.R"))
source(file.path(snakemake@scriptdir, "..", "..", "R", "signatures.R"))
sigs <- fread(snakemake@input$signatures, sep = "\t")
setnames(sigs, 1, "MutationType")
fwrite(signature_qc(sigs), snakemake@output$qc, sep = "\t")
act <- fread(snakemake@input$activities, sep = "\t")
setnames(act, 1, "sample")
long <- melt(act, id.vars = "sample", variable.name = "signature", value.name = "exposure",
             variable.factor = FALSE)
long[, kind := fifelse(grepl("^RNA-SBS", signature), "rna_nuisance",
               fifelse(grepl("^SBS[0-9]", signature), "cosmic", "de_novo"))]
long[, total := sum(exposure), by = sample]
long[, frac := fifelse(total > 0, exposure / total, NA_real_)]
long[, total := NULL]
fwrite(long, snakemake@output$exposures, sep = "\t")
