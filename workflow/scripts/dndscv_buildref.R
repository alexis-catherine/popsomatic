# Build a dndscv reference (RefCDS + gr_genes) for one popsomatic reference.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(dndscv))
cds <- snakemake@input$cds
if (nrow(read.delim(cds, nrows = 5)) == 0) stop("no complete protein-coding CDS in the annotation")
buildref(cdsfile = cds, genomefile = snakemake@input$fa, outfile = snakemake@output[[1]],
         numcode = 1, excludechrs = c("MT", "chrM"))
