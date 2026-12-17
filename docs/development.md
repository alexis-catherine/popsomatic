# Development and tests

## Layout

```
config/            config.yaml, sample and unit sheets, JSON schemas, overlays
profiles/          local, slurm, chpc
workflow/Snakefile
workflow/rules/    reference, fetch, genotypes, align, callable, candidates, pon,
                   mutect2, shearwater, filters, apobec1, concordance, manifest,
                   signatures, mapping, annotate, spikein
workflow/scripts/  Python and R scripts called by rules
workflow/envs/     pinned conda environments, one per tool group
R/popsomatic.R     analysis library: counts, panel of normals, beta-binomial,
                   filters, burden, spectra, editing estimates
R/signatures.R     SBS96 / RNA192 catalogs, opportunity rescaling, signature QC
R/mapping.R        qtl2 genoprobs, phenotypes and covariates
scripts/           project setup, SLURM driver, sample-sheet builders for public studies
tests/             unit tests, toy-data generator, GATK shim for CI
docs/, mkdocs.yml  this site
```

Ported from the 2023-24 threeBears scripts: reference downloads and STAR settings, GATK RNA preparation, and the Mutect2 / FilterMutectCalls skeleton. Everything after calling is new.

## Tests

- `.test/` holds the toy dataset (see the [quick start](quickstart.md)); `tests/make_test_data.py` regenerates it.
- Unit tests: `Rscript tests/r/test_popsomatic.R` and `python -m pytest tests/python`.
- CI (`.github/workflows/ci.yaml`) runs on every push: YAML parsing, dry runs of the default config and every overlay, the unit tests, and a smoke run of the whole DAG on the toy data with real STAR, samtools, bcftools, bedtools, minimap2, SnpEff and r/qtl2. In CI, GATK is replaced by `tests/shims/gatk`, so Mutect2 makes no calls there and the beta-binomial caller must find the planted SNVs. SigProfiler and GBRS are not run in CI.
- The docs job builds this site with `mkdocs build --strict`, which fails on broken internal links.

## Changing defaults

Any change to a default, a rule's command or its outputs makes Snakemake rerun the affected jobs in existing projects (unless they run with `--rerun-triggers mtime`). Say so in the pull request and mark it **(results)** in the [changelog](changelog.md).

## Documentation

Pages are Markdown files in `docs/`, listed in `nav:` in `mkdocs.yml`. Preview with `mkdocs serve`. The configuration reference includes `config/config.yaml` itself, so comments in that file are the documentation of each key.
