#!/usr/bin/env Rscript
# Read popsomatic outputs from a project folder, model burden, plot spectra.
#   Rscript analyse_results.R [project_dir] [out_dir]
# Needs data.table, ggplot2 and MASS (all on CRAN).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
proj <- if (length(args) >= 1) args[1] else "."
out  <- if (length(args) >= 2) args[2] else file.path(proj, "analysis")
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Okabe-Ito palette (colour-blind safe), black last
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
               "#0072B2", "#D55E00", "#CC79A7", "#000000")

# Read every table matching a pattern, with the reference (the directory
# name) as a column, keeping only each sample's main reference.
read_own <- function(pattern, own) {
  files <- Sys.glob(file.path(proj, pattern))
  d <- rbindlist(lapply(files, function(f) fread(f)[, ref := basename(dirname(f))]), fill = TRUE)
  if (nrow(d) && "sample" %in% names(d)) d <- d[paste(sample, ref) %in% own | sample == "all"]
  d
}

# 1. Burden: one table per cohort; stack them -----------------------------
burden_files <- Sys.glob(file.path(proj, "results/calls/*/*.burden.tsv"))
stopifnot(length(burden_files) > 0)
burden <- rbindlist(lapply(burden_files, function(f) {
  d <- fread(f)
  d[, cohort := sub("\\.burden\\.tsv$", "", basename(f))]
  d
}), fill = TRUE)
# With common_reference.enabled, inbred samples are also called on GRCm39.
# Keep each sample's main reference (ref_role "own" in the manifest).
manifest <- fread(file.path(proj, "results/manifest.tsv"))
own <- manifest[ref_role == "own", paste(sample, ref)]
burden <- burden[paste(sample, ref) %in% own]
cat("Libraries per cohort:\n"); print(burden[, .N, by = cohort])

# The headline: primary calls per callable base. Always keep the denominator
# with the count; a rate alone hides how much each library could see.
summ <- burden[, .(libraries = .N,
                   calls = sum(n_primary),
                   callable_Mb = sum(callable_bp) / 1e6,
                   rate_per_Mb = 1e6 * sum(n_primary) / sum(callable_bp)),
               by = .(cohort, line)]
fwrite(summ, file.path(out, "burden_by_line.tsv"), sep = "\t")
print(summ)

# 2. Model burden ------------------------------------------------------------
# Counts with an offset for callable bases: a Poisson GLM, or negative
# binomial (MASS::glm.nb) when libraries vary more than Poisson allows.
# Here: inbred strains against each other. Add sex, diet, tissue, age as
# they vary in your design. With several tissues per animal, use a mixed
# model with a random effect for animal, e.g.
#   glmmTMB::glmmTMB(n_primary ~ strain + tissue + (1 | animal) +
#                    offset(log(callable_bp)), family = nbinom2, data = d)
inbred <- burden[mode == "inbred" & callable_bp > 0]
if (uniqueN(inbred$line) >= 2) {
  inbred[, line := relevel(factor(line), ref = sort(unique(line))[1])]
  fit <- glm(n_primary ~ line + offset(log(callable_bp)),
             family = poisson, data = inbred)
  disp <- sum(residuals(fit, type = "pearson")^2) / fit$df.residual
  if (is.finite(disp) && disp > 1.5) {
    fit <- MASS::glm.nb(n_primary ~ line + offset(log(callable_bp)), data = inbred)
  }
  co <- summary(fit)$coefficients
  rr <- data.table(term = rownames(co), rate_ratio = exp(co[, 1]),
                   lo = exp(co[, 1] - 1.96 * co[, 2]),
                   hi = exp(co[, 1] + 1.96 * co[, 2]), p = co[, 4])
  cat("\nRate ratios vs", levels(inbred$line)[1], "(", class(fit)[1], "):\n")
  print(rr[term != "(Intercept)"])
  fwrite(rr, file.path(out, "burden_model_inbred.tsv"), sep = "\t")
}

# 3. Spike-in recall: is sensitivity equal across the groups you compare? ---
recall <- read_own("results/spikein/*/*.recall.tsv", own)
if (nrow(recall)) {
  rsum <- recall[sample != "all" & vaf_target == "all",
                 .(recall_primary = round(mean(recall_primary), 2)), by = line]
  cat("\nSpike-in recall (primary set) by line:\n"); print(rsum)
}

# 4. Why were candidates dropped? One f_* column per filter ------------------
calls <- read_own("results/calls/*/*.calls.tsv.gz", own)
fcols <- grep("^f_", names(calls), value = TRUE)
why <- calls[, lapply(.SD, function(x) sum(as.logical(x), na.rm = TRUE)), .SDcols = fcols]
why <- melt(why, measure.vars = fcols, variable.name = "filter", value.name = "candidates")
cat("\nCandidates removed by each filter (a candidate can fail several):\n")
print(why[order(-candidates)])

# 5. Spectrum: six pyrimidine classes, A>G editing class left out ------------
spec <- read_own("results/calls/*/*.spectrum.tsv", own)
spec <- spec[set == "primary" & scheme == "collapsed_6_no_AG"]
spec <- merge(spec, burden[, .(sample, ref, line, cohort)], by = c("sample", "ref"))
spec_line <- spec[, .(n = sum(n)), by = .(cohort, line, class)]
spec_line[, frac := n / sum(n), by = .(cohort, line)]
classes <- c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
spec_line[, class := factor(class, levels = classes)]

p <- ggplot(spec_line, aes(line, frac, fill = class)) +
  geom_col(width = 0.8, show.legend = TRUE) +
  facet_grid(~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = setNames(okabe_ito[1:6], classes), drop = FALSE) +
  labs(x = NULL, y = "Fraction of primary calls", fill = "Class",
       title = "Somatic SNV spectrum by line") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.x = element_blank())
ggsave(file.path(out, "spectrum_by_line.png"), p, width = 8, height = 4, dpi = 150)
cat("\nWrote", out, "\n")
