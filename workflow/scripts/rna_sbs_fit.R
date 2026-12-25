# RNA-SBS exposures per sample on strand-resolved 192-channel catalogs.
# Calls: PASS, the caller set of signatures.call_set (primary: its caller),
# APOBEC-flagged calls kept, editing class INCLUDED (RNA-SBS1 is meant to
# absorb it). Caveat: RNA-SBS signatures come from human lung tumours; mouse
# liver C>U editing is mostly APOBEC1, which RNA-SBS2 (APOBEC3A) may fit poorly.
source(file.path(snakemake@scriptdir, "_common.R"))
source(file.path(snakemake@scriptdir, "..", "..", "R", "signatures.R"))
calls <- rbindlist(lapply(snakemake@input$calls, fread, sep = "\t",
                          colClasses = list(character = c("sample", "chrom", "ref", "alt", "context", "strand"))),
                   fill = TRUE)
calls <- calls[pass == TRUE & caller_set(caller, snakemake@params$sig_caller) &
                 !sample %chin% excluded_samples(snakemake@params)]
calls[, rna192 := rna192_class(context, ref, alt, strand)]
rna <- fread(snakemake@input$rna, sep = "\t")
db <- fread(snakemake@input$database, sep = "\t")
out <- rna_sbs_fit(calls, rna, db, background = unlist(snakemake@params$background))
fwrite(out, snakemake@output[[1]], sep = "\t")
message(sprintf("%d samples; %d strand-resolved calls", uniqueN(out$sample), sum(!is.na(calls$rna192))))
