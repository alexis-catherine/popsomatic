# popsomatic

Somatic SNVs from bulk RNA-seq in genetically diverse mice. You give it FASTQs (or SRA run accessions) and a sample sheet that says which animal, line and population each library comes from. It runs alignment, a population-aware panel of normals, two callers and the RNA artifact filters, and returns per-sample calls, burden on that sample's own callable bases, and spectra.

The population design does the work a matched normal would do in a tumour study. Animals of an inbred line are genetically identical, so a true somatic variant should appear in one animal (one tissue of one animal). A variant seen in several animals is germline or artifact. How that is used depends on the population, so each sample has a **mode**.

Status: v0.1. Built for the liver pilot of the GxDiet three-strain study (B6, NZO, CAST; PRJNA986138, liver GSE235054) on Utah CHPC. BXD, CC and DO modes align and call against per-line or per-animal SNV pseudo-references and report on GRCm39 coordinates. The first real BXD test ran in the cloud; CC and DO (GBRS) have not run on real data yet.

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
| Reference | The strain's own assembly (`line_reference`) | Per-line SNV pseudo-reference from the BXD genotypes | Per-line pseudo-reference from GBRS | Per-animal pseudo-reference from GBRS |
| Founder haplotypes (`genotypes`) | none | `bxd_geno`: GeneNetwork BXD genotypes (B/D) | `gbrs`: GBRS on the line's own RNA-seq (all animals and tissues averaged) | `gbrs`: GBRS on the animal's own RNA-seq (all tissues averaged) |
| Cohort | Animals of the same strain | All BXD animals in the population | All CC animals in the population | All DO animals in the population |
| Panel of normals | Site-allele with alt reads in ≥ 2 animals of the strain | Same rule across lines: DBA/2J alleles recur in every line carrying the D haplotype | Same, across lines sharing a founder haplotype | Same, removes common germline alleles and recurrent artifacts |
| Matched normal | None (cross-tissue filter if several tissues) | None (cross-tissue filter) | None (cross-tissue filter) | **Other tissues of the same animal**, passed to Mutect2 as normals; ≥ 2 tissues per animal required |
| Germline guard | Recurrence | Recurrence + VAF ≤ 0.35; calls in single-animal lines tagged `line_singleton` | Same as BXD | Matched normals + cross-tissue read evidence + VAF ≤ 0.35 |

**Pseudo-references and germline (bxd, cc, do).** Each genome (BXD or CC line, DO animal) gets founder haplotype blocks, either from GBRS (founders A-H on the GRCm39 grid, GBRS reference bundle for Ensembl 105) or from the BXD genotypes. Crossing those blocks with MGP REL-2112 founder SNPs gives the genome's germline SNVs (`results/genotypes/{cohort}/germline.vcf.gz`, one column per genome). Homozygous-alt SNVs are written into GRCm39 to make an SNV-only pseudo-reference, so coordinates, annotation, territory and callable bases stay those of GRCm39 and everything after alignment is reported there. Reads are also piled up and called against that pseudo-reference (SplitNCigarReads, Mutect2, the cohort pileup, read support, editing index and trinucleotide opportunity), so a genome's own homozygous SNVs are reference bases and every call's REF is the genome's own base. Otherwise those SNVs become Mutect2 candidates at VAF 1 and set off its clustered-event and haplotype filters in proportion to each line's non-B6 share. The cohort pileup is run once per genome, and samples get zero-count rows for alleles seen in other samples with the same REF base. Expect one pseudo-reference FASTA per genome on disk (about 2.7 GB each for GRCm39) until that genome's last calling job finishes. Only the founder strains of the genotype sources in use are read from the founder VCF (BXD: DBA_2J only). Download that VCF, or a per-chromosome subset, to local disk first: many region requests over HTTPS can fail partway through. Heterozygous SNVs drive STAR WASP filtering. WASP is skipped for a genome with none, such as a fully inbred line. All of these germline SNVs flag calls as `known_germline`. Set `reference: common` to align to plain GRCm39 instead. The GBRS export and grid parsers detect columns heuristically, so check `results/genotypes/{cohort}/haplotypes.tsv` on the first real run. GBRS ships DO transition matrices only. CC uses `genotypes.gbrs.cc_transition`, an early-generation DO matrix.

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
                  Mutect2 tumor-only + PoN ───────────┴── read-level support
                                   │
                 filters (R) ─ calls, burden, spectra, editing estimates
```

**References and annotation** (`references:`). Ensembl release 116 is pinned. Ensembl 114+ ships gene builds for the Ferraj et al. 2023 assemblies (`CAST_EiJ_v3`, `NZO_HlLtJ_v3`), projected from GRCm39, so STAR gets real gene models for every strain. Annotation is a swappable module per reference: `ensembl` (download a GTF), `liftoff` (lift a GRCm39 GTF such as GENCODE with Liftoff), or `none` (STAR finds junctions de novo; territory becomes whole contigs). Use one method for all strains you compare.

**Alignment.** STAR two-pass to the genome. Calling always uses STAR's genome BAM (the 2023-24 code called on RSEM's transcriptome-projected BAM, which made callable territory depend on annotation size). Unique reads get MAPQ 60 (`--outSAMmapqUnique 60`; GATK discards 255). Read groups use `LB = sample`, so duplicates are marked after lanes are merged. After SplitNCigarReads, every base within `reads.end_mask` (6) bp of an aligned block end (read end, clip, indel or splice junction) gets base quality 2. The mask lives in the BAM, so callable depth, pileups, Mutect2 and read support all use the same bases.

**Callable bases** are computed per sample on its own end-masked alignment: exonic territory, depth ≥ 10 after the same MAPQ ≥ 60 and base quality ≥ 20 filters the callers use, minus IG/TR genes and any `exclude_bed`. A base is then kept only where at least `pon.min_covered_animals` (default 5) **other** animals of the cohort are also covered, so that "absent from the panel of normals" means "looked for and not seen", not "not covered". Bases that fail leave both the calls and the denominator. A cohort with fewer than k + 1 animals gets a warning at startup, because no base can qualify; lower k to analyse it. When k is the cohort size minus 1, every sample's callable set is the cohort-wide coverage intersection, so all samples get the same denominator; denominators differ between samples only when k is smaller. Each sample has its own denominator, and calls are checked against that sample's own callable BED, so numerator and denominator match. Base composition (A/C/G/T) and trinucleotide opportunity of the callable set are reported.

**Callers.**
- *Mutect2*, tumor-only, scattered over `scatter_count` interval chunks, with the cohort's recurrence panel of normals, `--dont-use-soft-clipped-bases`, optional germline resource. The F1R2 read-orientation model is off by default (`mutect2.orientation_model`): in stranded RNA-seq every read at a locus has the same orientation, so it filters most true SNVs; the two-strand requirement covers strand artifacts instead. In `do` mode the other tissues of the animal are matched normals.
- *Beta-binomial* (Shearwater-style, Gerstung et al. 2014), in R. Each sample is tested strand by strand against the pooled counts of the other animals in its cohort (never other tissues of the same animal). A call needs both strands (max p-value) and BH FDR < 0.05.

Both callers are filtered identically. Shearwater can be switched off (`shearwater.enabled: false`, Mutect2 only).

**Primary call set** (`primary_set:`, decided Dec 2026). Mutect2 is the primary caller; the beta-binomial caller is an optional high-confidence subset, not a gate. On the GxDiet livers (16 mice per strain) requiring both callers left 0-3 calls per library against ~10 from Mutect2. The primary set is PASS calls of `primary_set.caller` (default `mutect2`: every Mutect2 call, whether or not Shearwater also made it) outside the A-to-I editing class, minus calls carrying any flag in `primary_set.exclude` (default: the whole C-to-U class `c2u_class`, plus APOBEC1-like C>U and known C>U sites, see "C>T and APOBEC" below). Each call has `primary` (PASS and in the set) and `primary_eligible` (in the set, filters aside; used for mosaics). The burden headline is `n_primary` / `rate_primary`, labelled by `primary_set` (e.g. `mutect2;-editing_class;-c2u_class;-apobec1_like;-known_c2u`). The spectrum set `primary`, the SBS96 catalogs and signatures (`signatures.call_set`), the spike-in burden correction, the qtl2 burden phenotype (`qtl2.burden_caller`), dndscv and the impact table use it by default. The unfiltered Mutect2 counts and the both-caller counts are kept as robustness columns, with `n_primary_with_c2u_class` (the C-to-U class put back), `n_primary_ga_tx` (sense G>A, the edit-free C:G>T:A estimate inside the primary set) and `n_primary_alt4` (primary calls with ≥ 4 alt fragments, against the default minimum of 3), each with a rate. Where a result depends on the caller set, report it as method-dependent.

**Filters** (one `f_*` column each in the calls table; `pass` = none fired):

| filter | rule |
|---|---|
| `recurrent` | alt reads (≥ 2) in ≥ `pon_min_animals` animals of the cohort, from the joint read-count matrix, not PASS status |
| `cross_tissue` | ≥ 2 alt reads in another tissue of the same animal |
| `high_vaf` | VAF > 0.35 (`filters.germline_vaf_test` cap or both; the default) |
| `het_like` | a germline het could easily give this few alt reads: `p_het` ≥ `filters.het_test.alpha` (germline_vaf_test betabinom or both; see below) |
| `low_support` | < 3 alt reads after masking bases within 6 bp of a read end or splice junction (mates counted once) |
| `strand` | no alt read on one of the two read orientations |
| `not_callable` | site outside that sample's own callable BED, or depth < 10 |
| `pon_uncovered` | fewer than `pon.min_covered_animals` other animals covered at the site (`n_other_animals_covered`) |
| `known_editing` | REDIportal site (lifted to each assembly by aligning flanking sequence) |
| `excluded_region` | IG/TR genes, user BED |

Somatic call criteria (decided Dec 2026): ≥ 3 alt reads, VAF ≤ 0.35, support on both strands.

**Germline-het test** (`filters.germline_vaf_test`: `cap` | `betabinom` | `both`; per mode with `modes.<mode>.germline_vaf_test`). The VAF cap ignores depth. At 12x, 4/12 alt reads (0.33) passes the cap, though a germline het gives 4 or fewer of 12 about 20% of the time. At 300x a true 0.37 site fails it. In RNA, allele-specific expression (ASE) also spreads germline hets well away from 0.5, and differently in each tissue. The test asks: if this site were a germline het, how likely is an alt count this low or lower?

`p_het = P(X ≤ alt_n)`, `X ~ BetaBinomial(depth, mu, rho)`

- `mu` is the allele balance at hets (below 0.5 with reference bias). `rho` is the extra spread between het sites, mostly ASE.
- Both are fitted by maximum likelihood on **known germline het sites**: the het SNVs of each genome from its founder haplotypes (GBRS for CC/DO, `.geno` for BXD; `gt` column of `results/genotypes/{cohort}/germline_sites.tsv.gz`), at depth ≥ `het_test.min_fit_depth`, using every sample's counts at the cohort's candidate sites.
- The fit is per tissue when a tissue has ≥ `het_test.min_fit_sites` rows, because ASE differs between tissues. Otherwise the fit pools the cohort's tissues. With too few known hets (inbred lines, and most BXD and CC lines, which are nearly homozygous), `het_test.default_mu` (0.5) and `default_rho` (0.05) are used. The default rho is a guess; replace it (`het_test.rho`) with a value fitted on a DO or CC run of the same tissue.
- A call fails (`het_like`) when `p_het ≥ alpha` (default 0.01).
- `results/calls/{ref}/{cohort}.het_fit.tsv` gives, per tissue, the source (fitted_tissue, fitted_cohort, default, fixed), the number of sites, `mu`, `rho` and `leak_rate`. `leak_rate` is the share of the fit's own known hets that the test would wrongly keep as somatic. It should be close to `alpha`; if it is much larger, the beta-binomial underfits the het spread (for example, monoallelic expression) and the test leaks germline.

Liver pilot (Dec 16 2026): no VAF pile-up at 0.30–0.35 in any strain, and the strain and diet contrasts barely move between cap 0.25, 0.35, 0.45 and the test. So the cap stays the default, and inbred mode sets `germline_vaf_test: cap` explicitly until rho is fitted on DO/CC hets (inbred strains have none to fit). `p_het` and `het_fit.tsv` are written in every mode, so the cap and the test can be compared on any run. The test is stricter than the cap at most depths. With rho 0.05, the largest alt count that rejects a het is VAF 0.16 at 38x, 0.22 at 100x and 0.24 at 300x. With rho 0.01, it is 0.26 at 38x and 0.36 at 300x. The trade-off is recall at VAF 0.2–0.35 against germline leakage, so read it off the spike-ins, which use the same rule.

**Limits.** Known hets are only counted at sites in the cohort's candidate set (alt ≥ 2 reads in some sample). Strongly monoallelic hets can be missing from the fit, which understates the low-VAF tail. Private hets not in the founder SNPs (new germline variants, unresolved haplotype blocks) are exactly what the test is for, but their allele balance is assumed to follow the known hets.

**RNA editing and A>G.** ADAR editing is A-to-I on the RNA, so it can only appear as A>G on the transcribed strand. By default (`editing.ag_policy: strand_aware`) sense-strand A>G is the editing-confounded class. It is kept and reported, but left out of the headline rate. Sense-strand T>C, the same genomic class in the other orientation, stays in the rate as the edit-free estimate. Spectra keep A>G and T>C separate. The burden table also gives the rate with the class included and with every A:T>G:C call removed. `*.editing.tsv` gives three estimates of how much of the A>G class is editing, per sample, to use as a prior:

1. **Catalog**: share of A>G calls at REDIportal sites, divided by catalog completeness. Completeness is the share of high-confidence edits that REDIportal contains, where high-confidence edits are sense A>G in repeats seen in ≥ 2 animals.
2. **Strand asymmetry**: (sense A>G − sense T>C) / sense A>G.
3. **Editing index**: AEI-style A:T>G:C mismatch rate over A+T coverage in repeats (SINE B1/B2 if `editing.sine_bed` is given), with A:T>C:G as the noise baseline.

Estimates 1 and 2 keep recurrent calls (recurrent edits count), except A:T>G:C calls within `editing.artifact_cluster_window` (2 kb) of a recurrent call of another class. Those are mismapping or paralog clusters, which show every class, while editing clusters show only A>G.

**C>T and APOBEC.** C>U RNA editing (APOBEC1 in liver and gut) can only appear as C>T on the transcribed strand, the same logic as A>G for A-to-I. So the primary set leaves out the whole **C-to-U class** (`c2u_class`: sense C>T, plus C:G>T:A calls of unknown strand), and sense G>A (C>T on the template strand) is kept as the edit-free estimate of C:G>T:A. Decided Dec 16 2026 after the GxDiet liver pilot: male CAST livers had 2x the 3' UTR C>U index of female CAST and about 70 PASS calls per library, ~90% sense C>T in 3' UTRs; the context rules below removed most but not all of them, and the leftovers drove both the CAST vs B6 and the male vs female burden differences (rate ratios 1.6, p < 0.005; 1.1 and 1.3, n.s., without the class). `n_c2u_class` (PASS calls of either caller) and the per-library APOBEC1 index below are reported for use as covariates. Set `primary_set.exclude` without `c2u_class` to put the class back. Because transcribed G>A stays in, SBS96 C>T channels are still populated, by template-strand C>T only. Within the class, two flags, each reported with and without:
- `apobec_tcw`: C>T at TCW, the APOBEC3 DNA signature (SBS2/13).
- `apobec1_wcw` / `apobec1_like`: C>U in a WCW (A/U-flanked) context, the RNA editing preference of APOBEC1, which is the main C>U editor in mouse liver and gut. `apobec1_like` also needs a 3′ UTR position (exon past the last CDS base) or a mooring-like A/U-rich flank (≥ 70% A/U in the 10 nt 3′ of the C on the transcript). This mooring rule is a heuristic. `known_c2u` marks calls at known APOBEC1 sites: by default the 68 intestine and liver sites of Blanc et al. 2014 shipped in `resources/apobec1/` (`editing.c2u_sites`, GRCm39, lifted to the other assemblies), or a per-reference BED in `editing.c2u_bed`.

**APOBEC1 activity per library** (`results/editing/{ref}/{cohort}.apobec1.tsv`). The C-to-U counterpart of the A-to-I editing index, measured from the reads and independent of the calls, so it can be compared across tissues and used as a covariate for C>T burden:
- known sites: edited-read fraction at the `editing.c2u_sites` sites with at least `editing.c2u_min_depth` reads (`site_index`, pooled; `site_mean_frac`, mean of per-site fractions), and the canonical *Apob* C6666 site alone (`apob_c6666_frac`). These are intestine and liver sites, so other tissues may have few covered sites.
- 3' UTR index: sense C-to-U reads per sense C read over callable 3' UTR bases (`utr3_c2u_index`), with sense G-to-A as the noise baseline (`utr3_g2a_index`) and their difference (`utr3_c2u_excess`). Does not depend on the site list. 3' UTRs that overlap on both strands are left out.
- expression: *Apobec1* fragments per million uniquely mapped fragments (`apobec1_cpm`, and `apobec1_fpkm` per kb of exons; gene picked by `editing.apobec1_gene`), counted from the existing BAMs.

`{cohort}.apobec1_sites.tsv` has the per-site counts and `{cohort}.apobec1_by_tissue.tsv` medians and ranges by tissue and line.

When the strand is unknown, both orientations are tested, so G>A at TGA/AGA (or WGW) is flagged as well.

**IBD-with-B6 sensitivity set** (`ibd_b6:`). Each strain assembly is aligned to GRCm39 (minimap2 asm5), and 50 kb windows that are ≥ 80% aligned with divergence ≤ 0.05% are called identical by descent with B6. Calls and callable bases inside those windows, restricted to exons of transcripts annotated in every strain, are reported as `n_both_ibd` / `ibd_callable_bp` / `rate_both_ibd`. A strain effect that is driven by assembly or annotation differences should shrink in this set.

**Library strand.** Each sample's strandedness is inferred from reads over genes without an antisense overlap (`results/qc/{ref}/{sample}.strandedness.tsv`), or forced with `library.strandedness`. In a stranded library the transcript strand of a site is taken from the alt-supporting fragments when at least 90% of at least 3 agree (`strand_source = library`). Otherwise it comes from the gene annotation, and is `.` where genes on both strands overlap. This resolves overlapping antisense genes for the editing and APOBEC classes.

**Mutational opportunity.** For every sample, `results/callable/{ref}/{sample}.trinuc.tsv` gives the 32 pyrimidine-centred trinucleotide counts of its final callable bases. `{cohort}.sbs96.tsv` gives SBS96 counts with that opportunity and the per-channel rate.

**Mutational signatures** (`signatures:`). PASS calls outside the editing class are counted in SBS96 catalogs. These are rescaled from callable-territory to genome trinucleotide content (GRCm39, sampled) and pooled by each `pool_by` grouping (line, tissue, line_tissue) for de novo extraction with SigProfilerExtractor. Each sample is then fit with SigProfilerAssignment: the de novo signatures are decomposed into COSMIC for `signatures.genome`. The default is mm39; mm10 is also bundled. Fits come from `decompose_fit`.
- **RNA-SBS nuisance signatures.** If `signatures.rna_sbs` points to the COSMIC RNA-SBS file (192 RNA-strand channels), RNA-SBS1-5 are folded to 96 channels and added to the database as nuisance signatures, so editing and RNA-level artefacts are absorbed rather than leaking into SBS fits.
- **RNA-SBS QC fit.** RNA-SBS exposures are also fit on each sample's strand-resolved 192-channel catalog, next to strand-symmetric SBS1 and SBS5, and written to `results/signatures/rna_sbs_exposures.tsv` as QC. The RNA-SBS1 (ADAR) fraction is a fourth editing estimate and a covariate in mapping. These signatures come from human lung tumours. Mouse liver C>U editing is mostly APOBEC1, which RNA-SBS2 (APOBEC3A) may fit poorly.
- **Artifact flags.** De novo signatures that look like editing, APOBEC1, RT/deamination damage or 8-oxoG library damage are flagged in `signature_qc.tsv`.

**QTL mapping** (`qtl2:`, bxd/cc/do). Individuals carry their genome's founder allele probabilities. The peak table's `scope` column names the scan:
- **Tissue scopes.** Each tissue is scanned alone, one row per sample.
- **Combined scope** (cohorts with several tissues). Tissues of one animal are repeated measures, so the combined scan has one row per animal. Each phenotype is centred on its tissue mean (removing tissue main effects), then averaged over the animal's tissues, weighted by callable bp (or mutation count for signature CLRs). The number of tissues and which tissues the animal has are covariates. At each combined peak, the founder effects in each tissue are plotted side by side (`*_tissue_effects.png`), with the per-tissue LOD and a Cochran's Q heterogeneity test (`het_Q`, `het_df`, `het_p`) to separate tissue-shared from tissue-specific loci. The test treats tissues as independent, which is conservative. `notes.txt` records the approach and any skipped terms.
- **Phenotypes.** Primary: log burden, CLR exposures of SBS18, SBS1 and SBS5 (weighted by mutation count), and the C>A fraction. Every other signature is exploratory.
- **Covariates.** Sex, diet, age (sample sheet `age`), log10 callable bp, and the RNA-SBS1 fraction when available. A term with one value in a scope (e.g. an all-male BXD set, or a single age) is dropped and noted in `notes.txt`.
- **Sex and age interaction.** The `model` column is `additive`, `sex_interactive` or `age_interactive`. With both sexes present (at least `min_per_stratum` each), each phenotype is also scanned with `intcovar = sex`. The interaction LOD (full minus additive) has its own permutation threshold, from `n_perm_interaction` joint permutations of both models. Interaction peaks get allele effects drawn separately per sex on a shared axis. `age_interaction: true` does the same for age; with more than 4 ages, the effect panels split at the median.
- **Scan and thresholds.** `scan1` with LOCO kinship, then `scan1perm` thresholds, X-specific for DO/CC.
- **Peaks.** Every peak above the threshold gets a 1.5-LOD support interval and three plots: the LOD curve, allele effects (BLUPs; CC founder colours, or B/D in Okabe-Ito blue/orange), and SNP association over the interval.
- **SNP sources.** For CC/DO, SNP association uses `qtl2.cc_variants` (the qtl2 CC variant database) when set, otherwise MGP founder SNPs. For BXD, DBA/2J SNPs are scored by interpolated LOD, because every D SNP shares one strain distribution.
- **Outputs.** `results/qtl2/{cohort}/inputs.rds` holds genoprobs, map, phenotypes, covariates and kinship, ready for your own qtl2 runs.

**Early embryonic mosaic variants** (`mosaic:`). When an animal has several tissues (the GxDiet inbred mice, DO aging kidney + heart), a call whose alt allele is also seen in another tissue of the same animal is removed from the tissue's clonal burden (`cross_tissue`). Instead of being silently dropped, it is classified from the cohort's read counts in every tissue of the animal (`mosaic_class` in the calls table):
- `early_embryonic_mosaic`: alt reads (≥ `min_alt_reads`) in ≥ `min_tissues` tissues, below het VAF, and absent from other animals (panel of normals). Below het VAF means VAF ≤ `max_vaf` (0.35) in every carrying tissue with the cap. With the germline-het test, it means the alt and depth summed over the carrying tissues reject a het (`mosaic_p_het` < alpha), using the lowest `mu` and highest `rho` of those tissues' fits. One beta-binomial draw for the pooled reads is exact if ASE is the same in every tissue, and wider than the truth if ASE varies by tissue. So pooling gains power from several tissues without making a het look more mosaic-like than it is. `both` requires both rules.
- `private_germline`: VAF in the het range (`germline_vaf`, 0.35 to 0.65) in ≥ 80% of covered tissues. This is a private germline or residual heterozygous variant, not somatic.
- `shared_high_vaf`: shared, but not below het VAF (above `max_vaf` somewhere, or the pooled test cannot reject a het), and not het-like.
- `tissue_private`: seen in one tissue only (the clonal case).
- `single_tissue_animal`: the animal has one tissue, so it can't be assessed.

Each call also gets `n_tissues_alt`, `n_tissues_covered`, `tissues_alt`, `tissue_vafs` (VAF in every tissue) and `germ_layers`, the germ layers of the carrying tissues (ectoderm: hypothalamus, DVC, brain; mesoderm: heart, muscle, kidney, adipose, gonads; endoderm: liver, islets, pancreas, gut; editable in `mosaic.germ_layers`). Mosaic variants that pass every other filter are reported per animal in `results/mosaic/`, with their own burden (over bases callable in ≥ 2 of the animal's tissues), spectrum and a sharing summary by germ-layer pattern. A variant shared by tissues from different germ layers arose before gastrulation.

**Functional annotation.** A SnpEff database is built for each reference from the FASTA and GTF the samples were aligned to, so effects are computed in the calls' own coordinates (the own-strain assembly in `inbred` mode, GRCm39 for bxd/cc/do). Each call gets the most severe effect. Ensembl's strain gene builds record the GRCm39 transcript each strain transcript was projected from (`projection_parent_transcript`); that transcript and its GRCm39 gene are added as `parent_transcript`, `parent_gene_id` and `parent_gene_name`, so genes can be compared across strains. Without CDS in the annotation (`annotation.method: none`) the columns stay empty. Optionally (`annotation.dndscv.enabled`), dndscv estimates dN/dS for missense, nonsense and splice mutations with a reference built from the same GTF (stop codon included, longest complete CDS per gene). It runs without covariates, since dndscv's covariates are human-only, and needs many coding mutations to be informative (`min_mutations`, default 50).

**Spike-in recall** (`spikein.enabled`, on by default). For every sample, `spikein.n_sites` known SNVs (default 200) are planted into its final BAM at sites of its own final callable BED, at target VAFs `spikein.vafs` (default 0.05, 0.1, 0.15, 0.2, 0.25; real somatic clones in bulk normal tissue mostly sit well below 0.2) plus `spikein.check_vafs` (default 0.3). Check VAFs are reported per VAF (`check_vaf` column) but left out of the overall recall and the burden correction. They show what the VAF cap or het test costs near its edge. Each fragment carries the alt allele with probability VAF, so mates agree. A>G and T>C are never planted, so the editing filters can't confound recall. The spiked sites then go through Mutect2 (with the panel of normals and the FilterMutectCalls threshold learned on the sample's real calls), the beta-binomial caller (against the other animals of the cohort) and the read filters (alt reads, both strands, and the same VAF cap or germline-het test as the real calls). `recall_primary` (the primary set's caller plus the read filters) mirrors the headline numerator `n_primary`, and `recall_both` mirrors `n_both`; dividing by them gives a recall-corrected burden, so strains, tissues or depths with different sensitivity can be compared. This is BAM-level spiking: it measures caller and filter sensitivity at each sample's real depth, error profile and masking, but not alignment bias against alt-carrying reads.

**Optional common reference** (`common_reference.enabled`, off by default). Every inbred sample is also aligned to GRCm39 and the own-assembly PASS calls are lifted across to check concordance (`results/concordance/`).

## Outputs

| file | content |
|---|---|
| `results/calls/{ref}/{cohort}.calls.tsv.gz` | Every candidate from either caller, with counts, VAF, filters, transcribed-strand class, APOBEC and editing flags |
| `results/calls/{ref}/{cohort}.pass.tsv` | PASS calls only, with `primary` |
| `results/calls/{ref}/{cohort}.burden.tsv` | Per sample: callable bp and base composition; headline `primary_set`, `n_primary`, `rate_primary` (also `_no_AT_GC` and `_ibd`); then for the `mutect2` and `both` caller sets, counts and rates with and without the A>G class, without every A:T>G:C call, without APOBEC3 (TCW), APOBEC1 (WCW, APOBEC1-like) or known C>U sites, and in the IBD set (`n_mutect2_no_apobec1_like`, `n_both_ibd`, ...); `n_shearwater`, `n_either`. The flag counts (`n_apobec1_wcw`, `n_apobec1_like`, `n_apobec_tcw`, `n_known_c2u`, `n_editing_class`) are over PASS calls of either caller |
| `results/calls/{ref}/{cohort}.spectrum.tsv` | Per call set (`primary`, `mutect2`, `both`, `shearwater`): 12 transcribed-strand classes, 6 collapsed classes without A>G, A>G editing class, C>T split by TCW, by WCW and by APOBEC1-like; SBS96 without the A>G class |
| `results/mosaic/{ref}/{cohort}.mosaic.tsv` | Early embryonic mosaic variants, one row per animal and site, with carrying tissues, per-tissue VAF and germ layers |
| `results/mosaic/{ref}/{cohort}.burden.tsv`, `.spectrum.tsv`, `.sharing.tsv` | Per-animal mosaic count and rate (over bases callable in ≥ 2 tissues; `n_mosaic` either caller, `n_mosaic_primary` primary set), spectrum, and counts by germ-layer pattern and number of tissues |
| `results/calls/{ref}/{cohort}.annotated.tsv.gz` | The calls table plus the most severe SnpEff effect (`ann_effect`, `ann_impact`, gene, transcript, HGVS c./p.) and the GRCm39 parent transcript and gene (`parent_*`) |
| `results/calls/{ref}/{cohort}.impact.tsv` | Per sample and call set (`primary`, `both`, `mutect2`, `shearwater`): PASS calls outside the editing class by SnpEff impact and effect class (missense, synonymous, nonsense, splice, UTR, ...) |
| `results/dndscv/{ref}/{cohort}.global.tsv`, `.genes.tsv` | dN/dS (optional, `annotation.dndscv.enabled`) |
| `results/calls/{ref}/{cohort}.editing.tsv` | The three editing-fraction estimates |
| `results/editing/{ref}/{cohort}.apobec1.tsv` | APOBEC1 C-to-U activity per library: known-site edited fraction, 3' UTR C-to-U index, *Apobec1* expression (also `.apobec1_sites.tsv`, `.apobec1_by_tissue.tsv`) |
| `results/callable/{ref}/{sample}.summary.tsv` | Callable bases per sample |
| `results/callable/{ref}/{sample}.trinuc.tsv` | Trinucleotide opportunity of the callable bases |
| `results/calls/{ref}/{cohort}.sbs96.tsv` | SBS96 counts per sample with opportunity and rate |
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

## Running on CHPC

Step-by-step first run on one dataset (GxDiet liver, chr19 smoke test then full run): [docs/chpc_quickstart.md](docs/chpc_quickstart.md).

`profiles/chpc/config.yaml` uses the Snakemake SLURM executor. Every job is its own `sbatch` call: SLURM job arrays are off because plugin 2.8.0 array tasks can fail and delete the first task's outputs (see the comment in the profile). SLURM logs go to `logs/slurm/` and are kept for successful jobs too, with per-rule logs in `logs/`. Before the first run:

1. Run `myallocation` and set `slurm_account` and `slurm_partition` in the profile. The values there are placeholders.
2. Point `tmpdir` and `conda-prefix` at scratch or group space.
3. STAR index builds need about 40 GB each, and the IBD alignment about 64 GB, once per assembly.

## Tests

- `.test/` holds a toy dataset: two 35 kb assemblies (a "B6" and a "CAST" with 1% SNPs), three inbred animals per strain with one planted clonal SNV each, three DO animals with two tissues each, and eight BXD lines (mosaics of B6 and the CAST toy genome, standing in for DBA/2J) with 1-3 planted SNVs each, a toy `.geno` file and founder VCF. The BXD cohort exercises pseudo-references, the germline filter and qtl2 mapping. `config/gbrs_dryrun.yaml` adds a dry run of DO through GBRS. Regenerate it with `python tests/make_test_data.py`.
- CI (`.github/workflows/ci.yaml`) runs two dry runs, the R and Python unit tests, and a smoke run of the whole DAG with real STAR/samtools/bcftools/bedtools/minimap2 and r/qtl2. GATK is replaced by `tests/shims/gatk` in the smoke run, so Mutect2 makes no calls there. The beta-binomial caller must recover all planted SNVs, and qtl2 must produce at least one peak with plots. SigProfiler and GBRS are not run in CI.

```bash
cd .test && snakemake -s ../workflow/Snakefile -n     # dry run
Rscript tests/r/test_popsomatic.R
python -m pytest tests/python
```

## Roadmap

- First real runs of GBRS (CC/DO) and SigProfiler on CHPC. Both are wired and dry-run tested, but neither runs in CI.

## Layout

```
config/            config.yaml, sample and unit sheets, JSON schemas
profiles/chpc/     SLURM profile
workflow/Snakefile
workflow/rules/    reference, fetch, genotypes, align, callable, candidates, pon,
                   mutect2, shearwater, filters, concordance, manifest,
                   signatures, mapping
workflow/scripts/  Python and R scripts called by rules
workflow/envs/     pinned conda environments
R/popsomatic.R     analysis library: counts, panel of normals, beta-binomial,
                   filters, burden, spectra, editing estimates
R/signatures.R     SBS96 / RNA192 catalogs, opportunity rescaling, signature QC
R/mapping.R        qtl2 genoprobs, phenotypes and covariates
tests/             unit tests, toy-data generator, gatk shim for the smoke run
```

Ported from the 2023-24 threeBears scripts: reference downloads and STAR settings (`prepare_reference/`, `_01`), GATK RNA prep (`_03`, `_04`), and the Mutect2 / FilterMutectCalls skeleton (`_05b`, `_06b`). Everything after calling is new.
