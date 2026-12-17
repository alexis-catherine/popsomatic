# Vignette 5: analysing the results in R

popsomatic writes plain tab-separated tables, one set per cohort. This vignette reads them into R, models burden, checks sensitivity, and plots spectra. It uses the toy run from the [quick start](../quickstart.md), but the code is the same for a real study.

The whole script is [analyse_results.R](results-in-r/analyse_results.R):

```bash
Rscript analyse_results.R ~/popsomatic_toy ~/popsomatic_toy/analysis
```

It needs `data.table`, `ggplot2` and `MASS` from CRAN.

## Which rows to keep

Two things trip people up when stacking the per-cohort tables:

- **One sample, several references.** With `common_reference.enabled`, inbred samples are called on their own assembly and again on GRCm39, so a sample appears in two burden tables. `results/manifest.tsv` marks the main one with `ref_role == "own"`; keep those rows for the headline analysis.
- **Count and denominator belong together.** Model `n_primary` with an offset of `log(callable_bp)`, never `rate_primary` as a Gaussian outcome. Callable bases vary several-fold between libraries with depth.

```r
library(data.table)
burden <- rbindlist(lapply(Sys.glob("results/calls/*/*.burden.tsv"), function(f)
  fread(f)[, cohort := sub("\\.burden\\.tsv$", "", basename(f))]), fill = TRUE)
manifest <- fread("results/manifest.tsv")
own <- manifest[ref_role == "own", paste(sample, ref)]
burden <- burden[paste(sample, ref) %in% own]
```

## Burden by line

```r
burden[, .(libraries = .N, calls = sum(n_primary),
           callable_Mb = sum(callable_bp) / 1e6,
           rate_per_Mb = 1e6 * sum(n_primary) / sum(callable_bp)),
       by = .(cohort, line)]
```

```
         cohort   line libraries calls callable_Mb rate_per_Mb
1:    inbred-B6     B6         3     3    0.009588    312.8911
2: bxd-BXD_test   BXD1         1     1    0.003215    311.0420
...
10: inbred-CAST   CAST         3     3    0.009609    312.2073
11:  do-DO_test     DO         6     0    0.019315      0.0000
```

(Toy genomes are 35 kb, hence the huge per-Mb rates. Real somatic burdens in bulk RNA-seq are in the range of a few per Mb or below.)

## A burden model

Counts with an offset, Poisson or, if libraries vary more than Poisson allows, negative binomial:

```r
inbred <- burden[mode == "inbred"]
fit <- glm(n_primary ~ line + offset(log(callable_bp)), family = poisson, data = inbred)
disp <- sum(residuals(fit, type = "pearson")^2) / fit$df.residual
if (disp > 1.5) fit <- MASS::glm.nb(n_primary ~ line + offset(log(callable_bp)), data = inbred)
exp(cbind(rate_ratio = coef(fit), confint.default(fit)))
```

```
              rate_ratio        2.5 %       97.5 %
(Intercept) 0.0003128911 0.0001009146 0.0009701353
lineCAST    0.9978145489 0.2013956300 4.9436716863
```

One planted SNV per animal in each strain gives a rate ratio of 1, as it should. In a real design, add the covariates that vary (sex, diet, tissue, age). With several tissues per animal, tissues are repeated measures of one mouse; use a mixed model with an animal random effect:

```r
glmmTMB::glmmTMB(n_primary ~ line + tissue + sex + (1 | animal) +
                 offset(log(callable_bp)), family = glmmTMB::nbinom2, data = d)
```

Then repeat the model on the robustness columns (`n_mutect2`, `n_both`, `n_primary_alt4`, `n_primary_with_c2u_class`, `n_primary_ibd` with `ibd_callable_bp`). A strain or diet effect that holds only for one definition of the call set is method-dependent, and should be reported as such.

## Is sensitivity equal across groups?

A difference in burden can be a difference in recall. Compare spike-in recall across the groups you contrast before interpreting a rate ratio:

```r
recall <- rbindlist(lapply(Sys.glob("results/spikein/*/*.recall.tsv"), function(f)
  fread(f)[, ref := basename(dirname(f))]), fill = TRUE)
recall[paste(sample, ref) %in% own & vaf_target == "all",
       .(recall_primary = mean(recall_primary)), by = line]
```

```
    line recall_primary
 1: BXD1           0.65
 ...
10:   B6           0.68
11: CAST           0.77
```

If recall differs, model the recall-corrected burden from `results/spikein/{ref}/{cohort}.burden_corrected.tsv`, or include log recall in the offset: `offset(log(callable_bp * recall_primary))`.

## Why were candidates removed?

```r
calls <- fread("results/calls/B6toy/bxd-BXD_test.calls.tsv.gz")
fcols <- grep("^f_", names(calls), value = TRUE)
sort(colSums(calls[, ..fcols]), decreasing = TRUE)
```

In the toy run, most failed candidates are outside the sample's callable bases (`f_not_callable`) or above the VAF cap (`f_high_vaf`). In real data, `f_recurrent` (panel of normals) and `f_low_support` usually dominate. A filter that removes far more in one group than another is worth a look.

## Spectrum

Six pyrimidine classes with the A>G editing class left out, from `*.spectrum.tsv` (`set == "primary"`, `scheme == "collapsed_6_no_AG"`), coloured with the Okabe-Ito palette:

![Spectrum of primary calls by line in the toy run](../assets/toy_spectrum_by_line.png)

Other schemes in the same file: `transcribed_12` (all 12 changes on the transcribed strand, which separates editing from mutation), `sbs96_no_AG` (trinucleotide context), and the APOBEC splits. For trinucleotide spectra normalised by opportunity, use `{cohort}.sbs96.tsv`, which carries each channel's callable trinucleotide count.
