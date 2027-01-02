# Changelog

Changes that alter results are marked **(results)**. Dates are when the change reached `main`.

## Unreleased

- **(results)** `primary_set.min_site_tissues` (1 = off): with 2, a primary call counts only where its site is callable in a second tissue of the same animal, so that an inherited or early variant would have been seen there. Calls and callable bases follow the same rule (membership in the other tissue's callable BED; `exclude_samples` libraries are no evidence). The burden table gains `n_primary_any_tissue`, `rate_primary_any_tissue` and `callable_bp_primary_any_tissue` (the set without the rule) and `site_tissue_share`. On in the CC overlay, which also leaves out T>G (`exclude_tx`) and four libraries with another mouse's RNA (`config/exclude_cc_unc.tsv`). Nothing changes elsewhere.
- `library_checks`: a table per inbred cohort that scores every library for RNA of another strain, RNA damage and a sex that differs from the sheet. A report; no call, rate or filter changes. Off by default, on in the B6 aging overlay, and it needs a local MGP SNP VCF. `snakemake library_checks` runs it after alignment, before calling. In a finished run, switch it on only if the BAMs are still there: without them Snakemake would align again.

- DNA check of RNA calls: sheets, overlay (`config/b6_dna_check.yaml`) and scripts (`scripts/dna_check_*.py`, `scripts/chpc/dna_check_*.sh`) to look up calls from 12 B6 livers and 6 liver tumours in whole-genome DNA of the same samples. No change to the workflow.

- **(results)** `exclude_ig_loci` (on): the whole Igh, Igk and Igl loci leave the calls and the callable bases. Before, only genes with an IG biotype did, which missed the noncoding genes between them and, on the strain assemblies, IG genes labelled protein-coding. A finished run does not change by itself (with `--rerun-triggers mtime`): apply it with `--forcerun ig_loci`, which reruns `callable_final`, the opportunity tables, spike-ins, `filter_calls` and what depends on them, not the panel of normals or Mutect2. A run that has not reached `filter_calls` picks it up, and redoes those per-library steps.
- **(results)** `exclude_samples`: a list of libraries to leave out of signatures, dN/dS, mosaics and qtl2 without touching the sample sheet, so the panels of normals and Mutect2 do not rerun. Off by default; the GxDiet overlay lists 34 contaminated or RNA-damaged libraries. Changing the list reruns `filter_calls` and what depends on it.
- **(results)** `foreign_alleles`: two new filters for alleles that are germline in another strain, `founder_snp` (any strain of the founder SNP catalogue, or the GRCm39 base) and `other_strain_germline` (what the other inbred lines of the run carry). The blocked alleles leave the callable bases. Both are off by default and on in the GxDiet overlay. Turning them on adds one job per cohort and reruns `filter_calls` and what depends on it.
- **(results)** `primary_set.homopolymer_run` (5): calls whose alt base continues a run of at least 5 identical bases next to the site are flagged (`homopolymer_run`, run length in `alt_run`) and left out of the primary set. They still pass and stay in the calls, pass and mosaic tables. The burden table has the counts and rates with them put back (`n_primary_with_homopolymer_run`), and the spectrum table has a set of the same kind. Primary rates use the new `callable_bp_primary`. On by default in every mode; 0 switches it off. It adds one job per cohort and reruns `filter_calls` and what depends on it.

## v0.2 (December 2026, unreleased)

Packaging and documentation; no change to rules, defaults or outputs.

- Documentation site with installation guide, quick start, five vignettes, methods, outputs and configuration reference.
- `profiles/local` (one machine) and `profiles/slurm` (any SLURM cluster); `profiles/chpc` kept as an example.
- `scripts/init_project.sh`: set up a project folder outside the code, with a `run.sh` that calls a fixed copy of the workflow.
- `scripts/slurm/run_driver.sh`: the Snakemake driver as a long SLURM job, with a watchdog, for any cluster.
- MIT licence and `CITATION.cff`.
- CI builds the documentation; merges to `main` publish it to GitHub Pages.

## v0.1 development (12-17 December 2026)

- Spike-in recall split by founder haplotype for BXD, CC and DO (`recall_by_haplotype.tsv`).
- Snakemake driver job and BXD public-data sheets (`scripts/bxd_sheets.py`, `config/bxd_all.yaml`).
- `read_support` counts from `bam.fetch`: 5-8x faster, identical counts.
- **(results)** The C-to-U class (sense C>T) is left out of the primary set by default; new `alt4`, sense G>A and with-C-to-U burden columns.
- APOBEC1 C-to-U editing index and *Apobec1* expression per library.
- **(results)** Mutect2 is the primary caller; the beta-binomial caller is an optional subset.
- **(results)** Depth-aware germline-het test (`filters.germline_vaf_test`), spike-ins up to VAF 0.25. The VAF cap stays the default.
- **(results)** BXD/CC/DO: calling against a calling-only reference with RNA hom-alt sites; homozygous-only CC haplotypes; breakpoint gaps and founder indels masked out of pseudo-references.
- GBRS 1.x compatibility; SRA download fallback to the AWS mirror; memory floors for MarkDuplicates and downloads.
- Spike-in recall and recall-corrected burden.
- Early embryonic mosaic variants across tissues of one animal.
- r/qtl2 scans with sex and age covariates, interaction scans, per-tissue and combined scopes.
- SnpEff annotation with GRCm39 parent genes; optional dN/dS.
- **(results)** BXD/CC/DO called against each genome's own pseudo-reference.
- **(results)** Mutect2 orientation model off for stranded RNA-seq.
- CC/DO through GBRS, BXD pseudo-references, library strand inference, SBS96 and SigProfiler.
- First version: inbred mode on own-strain assemblies, recurrence panel of normals, Mutect2 and beta-binomial callers, RNA filters, burden, spectra.

The full history is in the [commit log](https://github.com/alexis-catherine/popsomatic/commits/main).
