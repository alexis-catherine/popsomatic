# popsomatic

Somatic SNVs from bulk RNA-seq in genetically diverse mice. You give it FASTQs (or SRA run accessions) and a sample sheet that says which animal, line and population each library comes from. It runs alignment, a population-aware panel of normals, two callers and the RNA artifact filters, and returns per-sample calls, burden on that sample's own callable bases, and spectra.

The population design does the work a matched normal would do in a tumour study. Animals of an inbred line are genetically identical, so a true somatic variant should appear in one animal (one tissue of one animal). A variant seen in several animals is germline or artifact. How that is used depends on the population, so each sample has a **mode**.

Status: v0.1. Built for the liver pilot of the GxDiet three-strain study (B6, NZO, CAST; PRJNA986138, liver GSE235054) on Utah CHPC. BXD, CC and DO modes run today on GRCm39. Per-line and per-animal pseudo-references for them are the next step (see Roadmap).

## Quick start

```bash
# Snakemake >= 8, conda (or mamba), and for SLURM the executor plugin:
pip install "snakemake>=8,<10" snakemake-executor-plugin-slurm pandas

# 1. Fill config/samples.tsv and config/units.tsv (formats below)
# 2. Check the plan
snakemake -n
# 3. Run on CHPC (edit slurm_account / slurm_partition in the profile first)
snakemake --profile profiles/chpc
```

## Sample sheet (`config/samples.tsv`)

One row per library. Tab-separated; lines starting with `#` are ignored.

| column | required | meaning |
|---|---|---|
| `sample` | yes | Unique library ID (e.g. GSM accession). Letters, digits, `_.-` |
| `animal` | yes | ID shared by every tissue of the same mouse. The cross-tissue filter and the panel of normals count **animals**, not samples, so this must be right |
| `line` | yes | Strain or line: `B6`, `NZO`, `CAST`, `BXD32`, `CC001`, `DO` |
| `mode` | yes | `inbred`, `bxd`, `cc` or `do` (next section) |
| `tissue` | yes | e.g. `liver` |
| `sex`, `diet` | no | Carried into the burden table for modelling |
| `population` | no | Cohort label for `bxd`/`cc`/`do` (defaults to the mode). Use it to keep separate studies apart |
| `germline_vcf` | no | Germline SNVs for this animal or line on the common reference. Used for STAR WASP filtering (heterozygous sites) |

`config/units.tsv` has one row per sequencing run: `sample`, `unit`, `layout` (`PE`/`SE`), and either `srr` (downloaded with `prefetch` + `fasterq-dump`, validated with `vdb-validate`) or local `fq1`/`fq2`. Lanes of the same library are merged before duplicate marking.

## Population modes

Each mode sets the reference a sample is aligned to, which samples form its **cohort** (the panel of normals and the beta-binomial background), and the germline expectation. Defaults live in `config/config.yaml` under `modes:` and can be changed there.

| | `inbred` | `bxd` | `cc` | `do` |
|---|---|---|---|---|
| Genome expectation | Homozygous everywhere | B6 / DBA/2J mosaic, mostly fixed, residual segregating regions | 8-founder mosaic, mostly fixed, residual heterozygosity | Heterozygous almost everywhere |
| Reference | The strain's own assembly (`line_reference`) | GRCm39 (= B6 haplotype) | GRCm39 | GRCm39 |
| Cohort | Animals of the same strain | All BXD animals in the population | All CC animals in the population | All DO animals in the population |
| Panel of normals | Site-allele with alt reads in ≥ 2 animals of the strain | Same rule across lines: DBA/2J alleles recur in every line carrying the D haplotype | Same, across lines sharing a founder haplotype | Same, removes common germline alleles and recurrent artifacts |
| Matched normal | None (cross-tissue filter if several tissues) | None (cross-tissue filter) | None (cross-tissue filter) | **Other tissues of the same animal**, passed to Mutect2 as normals; ≥ 2 tissues per animal required |
| Germline guard | Recurrence | Recurrence + VAF ≤ 0.35; calls in single-animal lines tagged `line_singleton` | Same as BXD | Matched normals + cross-tissue read evidence + VAF ≤ 0.35 |

Why cohorts are population-wide for BXD and CC: those designs have one or two animals per line, so a within-line normal has almost no power. A germline variant, however, is shared by every line that inherited that founder haplotype, so counting animals across the whole population removes it, while a somatic variant stays private to one animal.

## What the workflow does

```
fetch (SRA) ─ STAR 2-pass ─ merge lanes ─ MarkDuplicates ─ SplitNCigarReads
                                   │
              callable bases per sample (own reference)
                                   │
     per-sample candidates (≥2 alt reads) ─ cohort union ─ joint AD/ADF/ADR matrix
                                   │                                │
                recurrence panel of normals ──────────┐   beta-binomial caller (R)
                                   │                  │             │
                  Mutect2 tumor-only + PoN + F1R2 ────┴── read-level support
                                   │
                 filters (R) ─ calls, burden, spectra, editing estimates
```

**References and annotation** (`references:`). Ensembl release 116 is pinned. Ensembl 114+ ships gene builds for the Ferraj et al. 2023 assemblies (`CAST_EiJ_v3`, `NZO_HlLtJ_v3`), projected from GRCm39, so STAR gets real gene models for every strain. Annotation is a swappable module per reference: `ensembl` (download a GTF), `liftoff` (lift a GRCm39 GTF such as GENCODE with Liftoff), or `none` (STAR finds junctions de novo; territory becomes whole contigs). Use one method for all strains you compare.

**Alignment.** STAR two-pass to the genome. Calling always uses STAR's genome BAM (the 2023-24 code called on RSEM's transcriptome-projected BAM, which made callable territory depend on annotation size). Unique reads get MAPQ 60 (`--outSAMmapqUnique 60`; GATK discards 255). Read groups use `LB = sample`, so duplicates are marked after lanes are merged. After SplitNCigarReads, every base within `reads.end_mask` (6) bp of an aligned block end (read end, clip, indel or splice junction) gets base quality 2. The mask lives in the BAM, so callable depth, pileups, Mutect2 and read support all use the same bases.

**Callable bases** are computed per sample on its own end-masked alignment: exonic territory, depth ≥ 10 after the same MAPQ ≥ 60 and base quality ≥ 20 filters the callers use, minus IG/TR genes and any `exclude_bed`. A base is then kept only where at least `pon.min_covered_animals` (default 5) **other** animals of the cohort are also covered, so that "absent from the panel of normals" means "looked for and not seen", not "not covered". Bases that fail leave both the calls and the denominator. A cohort with fewer than k + 1 animals gets a warning at startup, because no base can qualify; lower k to analyse it. Each sample has its own denominator, and calls are checked against that sample's own callable BED, so numerator and denominator match. Base composition (A/C/G/T) and trinucleotide opportunity of the callable set are reported.

**Callers.**
- *Mutect2*, tumor-only, scattered over `scatter_count` interval chunks, with the cohort's recurrence panel of normals, F1R2 read-orientation model, `--dont-use-soft-clipped-bases`, optional germline resource. In `do` mode the other tissues of the animal are matched normals.
- *Beta-binomial* (Shearwater-style, Gerstung et al. 2014), in R. Each sample is tested strand by strand against the pooled counts of the other animals in its cohort (never other tissues of the same animal). A call needs both strands (max p-value) and BH FDR < 0.05.

Both callers are filtered identically. The burden table gives each caller's rate and the rate of calls made by both. A result found with only one caller should be reported as method-dependent.

**Filters** (one `f_*` column each in the calls table; `pass` = none fired):

| filter | rule |
|---|---|
| `recurrent` | alt reads (≥ 2) in ≥ `pon_min_animals` animals of the cohort, from the joint read-count matrix, not PASS status |
| `cross_tissue` | ≥ 2 alt reads in another tissue of the same animal |
| `high_vaf` | VAF > 0.35 |
| `low_support` | < 3 alt reads after masking bases within 6 bp of a read end or splice junction (mates counted once) |
| `strand` | no alt read on one of the two read orientations |
| `not_callable` | site outside that sample's own callable BED, or depth < 10 |
| `pon_uncovered` | fewer than `pon.min_covered_animals` other animals covered at the site (`n_other_animals_covered`) |
| `known_editing` | REDIportal site (lifted to each assembly by aligning flanking sequence) |
| `excluded_region` | IG/TR genes, user BED |

Somatic call criteria (decided Dec 2026): ≥ 3 alt reads, VAF ≤ 0.35, support on both strands.

**RNA editing and A>G.** ADAR editing is A-to-I on the RNA, so it can only appear as A>G on the transcribed strand. By default (`editing.ag_policy: strand_aware`) sense-strand A>G is the editing-confounded class. It is kept and reported, but left out of the headline rate. Sense-strand T>C, the same genomic class in the other orientation, stays in the rate as the edit-free estimate. Spectra keep A>G and T>C separate. The burden table also gives the rate with the class included and with every A:T>G:C call removed. `*.editing.tsv` gives three estimates of how much of the A>G class is editing, per sample, to use as a prior:

1. **Catalog**: share of A>G calls at REDIportal sites, divided by catalog completeness. Completeness is the share of high-confidence edits that REDIportal contains, where high-confidence edits are sense A>G in repeats seen in ≥ 2 animals.
2. **Strand asymmetry**: (sense A>G − sense T>C) / sense A>G.
3. **Editing index**: AEI-style A:T>G:C mismatch rate over A+T coverage in repeats (SINE B1/B2 if `editing.sine_bed` is given), with A:T>C:G as the noise baseline.

**C>T and APOBEC.** Two flags, each reported with and without:
- `apobec_tcw`: C>T at TCW, the APOBEC3 DNA signature (SBS2/13).
- `apobec1_wcw` / `apobec1_like`: C>U in a WCW (A/U-flanked) context, the RNA editing preference of APOBEC1, which is the main C>U editor in mouse liver and gut. `apobec1_like` also needs a 3′ UTR position (exon past the last CDS base) or a mooring-like A/U-rich flank (≥ 70% A/U in the 10 nt 3′ of the C on the transcript). This mooring rule is a heuristic. An optional per-reference BED of known C>U sites (`editing.c2u_bed`) sets `known_c2u`.

When the strand is unknown, both orientations are tested, so G>A at TGA/AGA (or WGW) is flagged as well.

**IBD-with-B6 sensitivity set** (`ibd_b6:`). Each strain assembly is aligned to GRCm39 (minimap2 asm5), and 50 kb windows that are ≥ 80% aligned with divergence ≤ 0.05% are called identical by descent with B6. Calls and callable bases inside those windows, restricted to exons of transcripts annotated in every strain, are reported as `n_both_ibd` / `ibd_callable_bp` / `rate_both_ibd`. A strain effect that is driven by assembly or annotation differences should shrink in this set.

**Optional common reference** (`common_reference.enabled`, off by default). Every inbred sample is also aligned to GRCm39 and the own-assembly PASS calls are lifted across to check concordance (`results/concordance/`).

## Outputs

| file | content |
|---|---|
| `results/calls/{ref}/{cohort}.calls.tsv.gz` | Every candidate from either caller, with counts, VAF, filters, transcribed-strand class, APOBEC and editing flags |
| `results/calls/{ref}/{cohort}.pass.tsv` | PASS calls only |
| `results/calls/{ref}/{cohort}.burden.tsv` | Per sample: callable bp and base composition, counts and rates per caller, with and without the A>G class, without APOBEC3 (TCW), APOBEC1 (WCW, APOBEC1-like) or known C>U sites, and in the IBD set |
| `results/calls/{ref}/{cohort}.spectrum.tsv` | 12 transcribed-strand classes, 6 collapsed classes without A>G, A>G editing class, C>T split by TCW, by WCW and by APOBEC1-like; SBS96 without the A>G class |
| `results/calls/{ref}/{cohort}.editing.tsv` | The three editing-fraction estimates |
| `results/callable/{ref}/{sample}.summary.tsv` | Callable bases per sample |
| `results/manifest.tsv` | Sample × reference → mode, cohort, units and output paths |
| `results/samples.resolved.tsv` | Sample sheet with cohort and references resolved |

## Running on CHPC

`profiles/chpc/config.yaml` uses the Snakemake SLURM executor. Per-sample and per-chunk rules are submitted as SLURM job arrays (`slurm-array-jobs`). SLURM logs go to `logs/slurm/` and are kept for successful jobs too, with per-rule logs in `logs/`. Before the first run:

1. Run `myallocation` and set `slurm_account` and `slurm_partition` in the profile. The values there are placeholders.
2. Point `tmpdir` and `conda-prefix` at scratch or group space.
3. STAR index builds need about 40 GB each, and the IBD alignment about 64 GB, once per assembly.

## Tests

- `.test/` holds a toy dataset: two 35 kb assemblies (a "B6" and a "CAST" with 1% SNPs), three inbred animals per strain with one planted clonal SNV each, and two DO animals with two tissues each. Regenerate it with `python tests/make_test_data.py`.
- CI (`.github/workflows/ci.yaml`) runs a dry run, the R and Python unit tests, and a smoke run of the whole DAG with real STAR/samtools/bcftools/bedtools/minimap2. GATK is replaced by `tests/shims/gatk` in the smoke run, so Mutect2 makes no calls there. The beta-binomial caller must recover the planted SNVs.

```bash
cd .test && snakemake -s ../workflow/Snakefile -n     # dry run
Rscript tests/r/test_popsomatic.R
python -m pytest tests/python
```

## Roadmap

- **CC and DO pseudo-references from GBRS.** Infer founder haplotypes from the RNA-seq itself with GBRS, build per-line (CC) or per-animal (DO) pseudo-references, and align to those in place of GRCm39.
- **BXD per-line references** from B6 plus DBA/2J haplotype blocks.
- Library-strand-aware transcript orientation, so sites in overlapping genes on opposite strands are resolved.
- Mutational opportunity by trinucleotide for signature fitting.

## Layout

```
config/            config.yaml, sample and unit sheets, JSON schemas
profiles/chpc/     SLURM profile
workflow/Snakefile
workflow/rules/    reference, fetch, align, callable, candidates, pon, mutect2,
                   shearwater, filters, concordance, manifest
workflow/scripts/  Python and R scripts called by rules
workflow/envs/     pinned conda environments
R/popsomatic.R     analysis library: counts, panel of normals, beta-binomial,
                   filters, burden, spectra, editing estimates
tests/             unit tests, toy-data generator, gatk shim for the smoke run
```

Ported from the 2023-24 threeBears scripts: reference downloads and STAR settings (`prepare_reference/`, `_01`), GATK RNA prep (`_03`, `_04`), and the Mutect2 / FilterMutectCalls skeleton (`_05b`, `_06b`). Everything after calling is new.
