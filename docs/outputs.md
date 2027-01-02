# Outputs

All paths are relative to the project folder. `{ref}` is the reference a sample was called on (e.g. `GRCm39`, `CAST_EiJ_v3`), `{cohort}` is the cohort name (`inbred-B6`, `bxd-BXD_heart`; see [Sample and unit sheets](sample-sheets.md#cohorts)) and `{sample}` is the library ID.

## Main tables

| file | content |
|---|---|
| `results/calls/{ref}/{cohort}.calls.tsv.gz` | Every candidate from either caller, with counts, VAF, filters, transcribed-strand class, APOBEC and editing flags |
| `results/calls/{ref}/{cohort}.pass.tsv` | PASS calls only, with `primary`, `homopolymer_run` (likely artefact beside a run of identical bases) and `alt_run` (length of that run) |
| `results/calls/{ref}/{cohort}.burden.tsv` | Per sample: callable bp and base composition; headline `primary_set`, `n_primary`, `rate_primary` (also `_no_AT_GC`, `_ibd` and, without `primary_set.min_site_tissues`, `_any_tissue`); then for the `mutect2` and `both` caller sets, counts and rates with and without the A>G class, without every A:T>G:C call, without APOBEC3 (TCW), APOBEC1 (WCW, APOBEC1-like) or known C>U sites, and in the IBD set (`n_mutect2_no_apobec1_like`, `n_both_ibd`, ...); `n_shearwater`, `n_either`. The flag counts (`n_apobec1_wcw`, `n_apobec1_like`, `n_apobec_tcw`, `n_known_c2u`, `n_editing_class`) are over PASS calls of either caller |
| `results/calls/{ref}/{cohort}.spectrum.tsv` | Per call set (`primary`, `primary_with_homopolymer_run`, `mutect2`, `both`, `shearwater`): 12 transcribed-strand classes, 6 collapsed classes without A>G, A>G editing class, C>T split by TCW, by WCW and by APOBEC1-like; SBS96 without the A>G class |
| `results/mosaic/{ref}/{cohort}.mosaic.tsv` | Early embryonic mosaic variants, one row per animal and site, with carrying tissues, per-tissue VAF and germ layers |
| `results/mosaic/{ref}/{cohort}.burden.tsv`, `.spectrum.tsv`, `.sharing.tsv` | Per-animal mosaic count and rate (over bases callable in ≥ 2 tissues; `n_mosaic` either caller, `n_mosaic_primary` primary set), spectrum, and counts by germ-layer pattern and number of tissues |
| `results/calls/{ref}/{cohort}.annotated.tsv.gz` | The calls table plus the most severe SnpEff effect (`ann_effect`, `ann_impact`, gene, transcript, HGVS c./p.) and the GRCm39 parent transcript and gene (`parent_*`) |
| `results/calls/{ref}/{cohort}.impact.tsv` | Per sample and call set (`primary`, `both`, `mutect2`, `shearwater`): PASS calls outside the editing class by SnpEff impact and effect class (missense, synonymous, nonsense, splice, UTR, ...) |
| `results/dndscv/{ref}/{cohort}.global.tsv`, `.genes.tsv` | dN/dS (optional, `annotation.dndscv.enabled`) |
| `results/calls/{ref}/{cohort}.editing.tsv` | The three editing-fraction estimates |
| `results/editing/{ref}/{cohort}.apobec1.tsv` | APOBEC1 C-to-U activity per library: known-site edited fraction, 3' UTR C-to-U index, *Apobec1* expression (also `.apobec1_sites.tsv`, `.apobec1_by_tissue.tsv`) |
| `results/callable/{ref}/{sample}.summary.tsv` | Callable bases per sample |
| `results/callable/{ref}/{sample}.trinuc.tsv` | Trinucleotide opportunity of the callable bases |
| `results/calls/{ref}/{cohort}.sbs96.tsv` | SBS96 counts per sample with opportunity and rate; `strands_counted`, `opportunity_counted`, `rate_strand_corrected` and `n_strand_corrected` scale channels counted on one transcript strand |
| `results/calls/{ref}/{cohort}.spectrum_rates.tsv` | Per sample and six-class substitution in the primary set: orientations counted, count, the opportunity open to it, rate, and share of the summed rates (a spectrum that does not halve one-strand classes) |
| `results/callable/{ref}/{sample}.strand_trinuc.tsv` | Callable bases inside genes of one strand, by sense-strand trinucleotide (64 contexts, plus `unknown`) |
| `results/genotypes/{cohort}/` | Founder allele probabilities, haplotype blocks, germline VCF (bxd/cc/do) |
| `results/signatures/{pool}/` | Pooled and per-sample matrices, de novo signatures, activities, exposures, signature QC |
| `results/signatures/rna_sbs_exposures.tsv` | RNA-SBS exposures per sample (QC; RNA-SBS1 = ADAR) |
| `results/qtl2/{cohort}/` | `peaks.tsv` (scope, model, peak, support interval, top SNP, tissue LODs and heterogeneity), `thresholds.tsv`, `lod.tsv.gz`, `inputs.rds`, `notes.txt` (skipped phenotypes and covariates, with reasons), `plots/` (a genome-wide `*_genome_lod.png` for every scope × phenotype × model, significant or not, plus LOD, effects and SNP plots per peak) |
| `results/calls/{ref}/{cohort}.het_fit.tsv` | Germline-het model per tissue: source, sites, `mu`, `rho`, `leak_rate` at `alpha` |
| `results/spikein/{ref}/{cohort}.recall.tsv` | Spike-in recall per sample, line and target VAF, for Mutect2, the beta-binomial caller, the read filters, the primary set (`recall_primary`) and both callers |
| `results/spikein/{ref}/{cohort}.recall_by_haplotype.tsv` | BXD, CC and DO: the same recall split by the founder haplotype at each planted site (`B/B`, `D/D`, ..., `gap`), per line and pooled, so B and D blocks can be checked for equal sensitivity before a haplotype contrast (#20). Other cohorts get haplotype `none` |
| `results/spikein/{ref}/{cohort}.burden_corrected.tsv`, `.sites.tsv.gz` | `n_primary` / `rate_primary` divided by each sample's `recall_primary` (and `n_both` by `recall_both`); every planted site with its observed counts and detection flags |
| `results/manifest.tsv` | Sample × reference → mode, cohort, units and output paths |
| `results/samples.resolved.tsv` | Sample sheet with cohort and references resolved |


## Intermediate files

| path | content |
|---|---|
| `results/bam/{ref}/{sample}.bam` | Merged, duplicate-marked, split and end-masked alignment used by every caller. Kept, because every cohort pileup reads all BAMs of the cohort |
| `results/callable/{ref}/{sample}.bed` | The sample's final callable bases (the burden denominator) |
| `results/cohort/{ref}/{cohort}/pon.vcf.gz`, `recurrence.tsv.gz` | Recurrence panel of normals given to Mutect2, and the per-site recurrence table behind it |
| `results/qc/{ref}/{sample}.strandedness.tsv` | Inferred library strand |
| `results/qc/{ref}/{cohort}.library_checks.tsv` | With `library_checks` on (inbred cohorts): share of reads from each other strain, RNA damage, sex from the reads, and `flags` ([methods](methods.md#library-checks)) |
| `logs/` | One log per job; read these first when a job fails |

Exact intermediate names can change between versions; `results/manifest.tsv` lists the main output paths for every sample.

## Reading the calls table

Every candidate site is one row, with one `f_*` column per filter (`TRUE` = the filter fired) and `pass` = no filter fired. To see why a site you expected is missing, look it up in `calls.tsv.gz` rather than `pass.tsv`. Strand-aware class columns (`class_tx`, `strand_source`) give the change on the transcribed strand, which is what separates editing from mutation. See the [results-in-R vignette](vignettes/results-in-r.md) for worked examples.
