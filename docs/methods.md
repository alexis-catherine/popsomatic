# Methods

This page describes what each step does and why. Defaults are given in brackets; every one of them is a key in `config/config.yaml` (see the [configuration reference](configuration.md)).

## Overview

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

## References and annotation

**References and annotation** (`references:`). Ensembl release 116 is pinned. Ensembl 114+ ships gene builds for the Ferraj et al. 2023 assemblies (`CAST_EiJ_v3`, `NZO_HlLtJ_v3`), projected from GRCm39, so STAR gets real gene models for every strain. Annotation is a swappable module per reference: `ensembl` (download a GTF), `liftoff` (lift a GRCm39 GTF such as GENCODE with Liftoff), or `none` (STAR finds junctions de novo; territory becomes whole contigs). Use one method for all strains you compare.

## Alignment

**Alignment.** STAR two-pass to the genome. Calling always uses STAR's genome BAM (the 2023-24 code called on RSEM's transcriptome-projected BAM, which made callable territory depend on annotation size). Unique reads get MAPQ 60 (`--outSAMmapqUnique 60`; GATK discards 255). Read groups use `LB = sample`, so duplicates are marked after lanes are merged. After SplitNCigarReads, every base within `reads.end_mask` (6) bp of an aligned block end (read end, clip, indel or splice junction) gets base quality 2. The mask lives in the BAM, so callable depth, pileups, Mutect2 and read support all use the same bases.

## Callable bases

**Callable bases** are computed per sample on its own end-masked alignment: exonic territory, depth ≥ 10 after the same MAPQ ≥ 60 and base quality ≥ 20 filters the callers use, minus IG/TR genes, the whole antibody loci (Igh, Igk and Igl from the first to the last IG gene, found in each reference's own annotation; `exclude_ig_loci`) and any `exclude_bed`. A base is then kept only where at least `pon.min_covered_animals` (default 5) **other** animals of the cohort are also covered, so that "absent from the panel of normals" means "looked for and not seen", not "not covered". Bases that fail leave both the calls and the denominator. A cohort with fewer than k + 1 animals gets a warning at startup, because no base can qualify; lower k to analyse it. When k is the cohort size minus 1, every sample's callable set is the cohort-wide coverage intersection, so all samples get the same denominator; denominators differ between samples only when k is smaller. Each sample has its own denominator, and calls are checked against that sample's own callable BED, so numerator and denominator match. Base composition (A/C/G/T) and trinucleotide opportunity of the callable set are reported.

## Callers

**Callers.**
- *Mutect2*, tumor-only, scattered over `scatter_count` interval chunks, with the cohort's recurrence panel of normals, `--dont-use-soft-clipped-bases`, optional germline resource. The F1R2 read-orientation model is off by default (`mutect2.orientation_model`): in stranded RNA-seq every read at a locus has the same orientation, so it filters most true SNVs; the two-strand requirement covers strand artifacts instead. In `do` mode the other tissues of the animal are matched normals.
- *Beta-binomial* (Shearwater-style, Gerstung et al. 2014), in R. Each sample is tested strand by strand against the pooled counts of the other animals in its cohort (never other tissues of the same animal). A call needs both strands (max p-value) and BH FDR < 0.05.

Both callers are filtered identically. Shearwater can be switched off (`shearwater.enabled: false`, Mutect2 only).

## Primary call set

**Primary call set** (`primary_set:`). Mutect2 is the primary caller; the beta-binomial caller is an optional high-confidence subset, not a gate. With 10-20 animals per strain, requiring both callers keeps only a small fraction of Mutect2's calls, so it is reported as a robustness set instead. The primary set is PASS calls of `primary_set.caller` (default `mutect2`: every Mutect2 call, whether or not Shearwater also made it) outside the A-to-I editing class, minus calls carrying any flag in `primary_set.exclude` (default: the whole C-to-U class `c2u_class`, plus APOBEC1-like C>U and known C>U sites, see "C>T and APOBEC" below). Each call has `primary` (PASS and in the set) and `primary_eligible` (in the set, filters aside; used for mosaics). The burden headline is `n_primary` / `rate_primary`, labelled by `primary_set` (e.g. `mutect2;-editing_class;-c2u_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5`). The spectrum set `primary`, the SBS96 catalogs and signatures (`signatures.call_set`), the spike-in burden correction, the qtl2 burden phenotype (`qtl2.burden_caller`), dndscv and the impact table use it by default. The unfiltered Mutect2 counts and the both-caller counts are kept as robustness columns, with `n_primary_with_c2u_class` (the C-to-U class put back), `n_primary_ga_tx` (sense G>A, the edit-free C:G>T:A estimate inside the primary set) and `n_primary_alt4` (primary calls with ≥ 4 alt fragments, against the default minimum of 3), each with a rate. Where a result depends on the caller set, report it as method-dependent.

## Filters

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
| `excluded_region` | IG/TR genes, whole antibody loci, user BED |
| `founder_snp` | the alt is an allele of any strain of the founder catalogue (`foreign_alleles.catalogue`, MGP; the eight CC/DO founders and DBA/2J) or the GRCm39 base. Off by default |
| `other_strain_germline` | inbred mode: the alt is the base another line of the run has in its own assembly, or an allele near-homozygous (≥ 90% of ≥ 10 reads) in ≥ 2 of its animals (`foreign_alleles.other_strains`). Off by default |

Default somatic call criteria: ≥ 3 alt reads, VAF ≤ 0.35, support on both strands.

## Calls beside a run of identical bases

In the GxDiet run (341 libraries), 48 of 122 primary calls changed a base into the base of an adjacent run of ≥ 5. About 0.35% of the possible changes near those calls would do that. Of the 48, 40 were G>A on the transcript strand beside a run of A. That points to an artefact of the RNA, the library or the alignment, not to mutations; which one is not known. The calls inflated C>T.

- **Rule.** `alt_run` is the length of the run of the alt base that touches the site, on the longer side, counted up to 10. At `alt_run` ≥ `primary_set.homopolymer_run` (5) a call gets `homopolymer_run` TRUE and leaves the primary set.
- **Kept in the output.** The flag is not a filter: these calls still pass, and stay in the calls, pass and mosaic tables. `n_primary_with_homopolymer_run` and its rate in the burden table, and the set `primary_with_homopolymer_run` in the spectrum table, put them back. `primary_set.homopolymer_run: 0` puts them back everywhere; only `filter_calls` and later steps need to rerun. In a finished project run with `--rerun-triggers mtime`, a changed setting does not start them: remove `results/calls/*/*.spectrum.tsv` first.
- **Denominator.** The share of changes left out is measured on callable bases drawn per cohort (`homopolymer_blocked_share` in the burden table). Primary rates use `callable_bp_primary`, which is `callable_bp` without that share. Other rates use `callable_bp`.
- **Limits.** The rule and its threshold were chosen on GxDiet data. Real mutations beside such runs are lost. Spike-in recall is not split by run.

## Alleles that are germline in another strain

RNA from another mouse looks like low-VAF mutations wherever the two genomes differ. The within-strain panel of normals cannot see these alleles, because no other animal of the strain carries them. `foreign_alleles` adds two filters, `founder_snp` and `other_strain_germline` (table above).

- **Same list for every strain.** The founder list does not depend on the cohort, so no strain is filtered harder by choice. The B6 allele counts too: in a CAST or NZO library it is an alt allele.
- **Exact allele.** A call with a different alt at a known SNP is kept. Calls on another assembly are placed by aligning ± `liftover.flank` bp. Calls that can't be placed are kept.
- **Denominator.** A blocked allele can't be called, so it leaves the callable bases. `opportunity_sample` callable bases are drawn per cohort and put through the same steps. The share of their possible changes that is blocked is `foreign_blocked_share` in the burden table, and every `callable_*` column is reduced by it (`callable_bp_all_alleles` keeps the count before). `results/calls/{ref}/{cohort}.foreign_opportunity.tsv` has the share for each change, inside and outside CpG sites.
- **Cost.** A real mutation that happens to recreate a known SNP is lost. This is most likely for C>T at CpG sites, where known SNPs are most frequent.
- **BXD, CC, DO.** There the panel of normals spans the population, so an allele seen in one other animal is already blocked. `founder_snp` adds the alleles that no other covered animal carries.

## Library checks

`library_checks` scores every library of the inbred cohorts for three problems that look like mutations or spoil a comparison. It is a report: no library or call is dropped, and no other step reads the table. To leave a flagged library out, list it in `exclude_samples`. The checks need only the BAMs and the coverage of the cohort, so `snakemake library_checks` runs them after alignment and before calling. At the end of a run the flagged libraries are printed.

- **RNA of another strain** (`foreign_rna`). Markers are transversions of the MGP catalogue where the library's strain and another strain are homozygous for different alleles. `{strain}_frac` is the share of reads with the other strain's allele, each marker weighted by its depth up to 50 reads. Marker changes that oxidised RNA also gives (G>T, C>A) are left out, and so are markers whose other allele is common in the cohort itself. `noise` is the share of the one remaining transversion at the same sites, which is sequencing error. Strains share alleles, so contamination by one strain raises several columns: read `top_source` as the best match. The score is flagged at `max_foreign` (0.1%).
- **RNA damage** (`rna_damage`). `oxo_excess` is the rate of G>T minus the rate of C>A on the RNA strand, in the 101 bp around the markers. DNA mutations and contamination give zero, oxidised RNA a positive value. It is flagged at `max_oxo_excess` (4e-5). Unstranded libraries have no score.
- **Sex** (`sex_mismatch`). Reads per million on *Xist* against those on four Y genes (*Ddx3y*, *Uty*, *Kdm5d*, *Eif2s3y*), compared with the `sex` column. Blank when the annotation lacks the genes or both are below 5 per million.
- **Limits.** Mixing between two mice of the same strain and sex can't be seen. Both cutoffs were set on GxDiet libraries. Lines must be named in `own_strain`. BXD, CC and DO libraries are not scored.

## Germline-het test

**Germline-het test** (`filters.germline_vaf_test`: `cap` | `betabinom` | `both`; per mode with `modes.<mode>.germline_vaf_test`). The VAF cap ignores depth. At 12x, 4/12 alt reads (0.33) passes the cap, though a germline het gives 4 or fewer of 12 about 20% of the time. At 300x a true 0.37 site fails it. In RNA, allele-specific expression (ASE) also spreads germline hets well away from 0.5, and differently in each tissue. The test asks: if this site were a germline het, how likely is an alt count this low or lower?

`p_het = P(X ≤ alt_n)`, `X ~ BetaBinomial(depth, mu, rho)`

- `mu` is the allele balance at hets (below 0.5 with reference bias). `rho` is the extra spread between het sites, mostly ASE.
- Both are fitted by maximum likelihood on **known germline het sites**: the het SNVs of each genome from its founder haplotypes (GBRS for CC/DO, `.geno` for BXD; `gt` column of `results/genotypes/{cohort}/germline_sites.tsv.gz`), at depth ≥ `het_test.min_fit_depth`, using every sample's counts at the cohort's candidate sites.
- The fit is per tissue when a tissue has ≥ `het_test.min_fit_sites` rows, because ASE differs between tissues. Otherwise the fit pools the cohort's tissues. With too few known hets (inbred lines, and most BXD and CC lines, which are nearly homozygous), `het_test.default_mu` (0.5) and `default_rho` (0.05) are used. The default rho is a guess; replace it (`het_test.rho`) with a value fitted on a DO or CC run of the same tissue.
- A call fails (`het_like`) when `p_het ≥ alpha` (default 0.01).
- `results/calls/{ref}/{cohort}.het_fit.tsv` gives, per tissue, the source (fitted_tissue, fitted_cohort, default, fixed), the number of sites, `mu`, `rho` and `leak_rate`. `leak_rate` is the share of the fit's own known hets that the test would wrongly keep as somatic. It should be close to `alpha`; if it is much larger, the beta-binomial underfits the het spread (for example, monoallelic expression) and the test leaks germline.

In bulk liver data the VAF distribution of PASS calls showed no pile-up just below the cap, and strain and diet contrasts barely moved between caps of 0.25, 0.35 and 0.45 and the test. So the cap stays the default, and inbred mode sets `germline_vaf_test: cap` explicitly until rho is fitted on DO/CC hets (inbred strains have none to fit). `p_het` and `het_fit.tsv` are written in every mode, so the cap and the test can be compared on any run. The test is stricter than the cap at most depths. With rho 0.05, the largest alt count that rejects a het is VAF 0.16 at 38x, 0.22 at 100x and 0.24 at 300x. With rho 0.01, it is 0.26 at 38x and 0.36 at 300x. The trade-off is recall at VAF 0.2–0.35 against germline leakage, so read it off the spike-ins, which use the same rule.

**Limits.** Known hets are only counted at sites in the cohort's candidate set (alt ≥ 2 reads in some sample). Strongly monoallelic hets can be missing from the fit, which understates the low-VAF tail. Private hets not in the founder SNPs (new germline variants, unresolved haplotype blocks) are exactly what the test is for, but their allele balance is assumed to follow the known hets.

## RNA editing and A>G

**RNA editing and A>G.** ADAR editing is A-to-I on the RNA, so it can only appear as A>G on the transcribed strand. By default (`editing.ag_policy: strand_aware`) sense-strand A>G is the editing-confounded class. It is kept and reported, but left out of the headline rate. Sense-strand T>C, the same genomic class in the other orientation, stays in the rate as the edit-free estimate. Spectra keep A>G and T>C separate. The burden table also gives the rate with the class included and with every A:T>G:C call removed. `*.editing.tsv` gives three estimates of how much of the A>G class is editing, per sample, to use as a prior:

1. **Catalog**: share of A>G calls at REDIportal sites, divided by catalog completeness. Completeness is the share of high-confidence edits that REDIportal contains, where high-confidence edits are sense A>G in repeats seen in ≥ 2 animals.
2. **Strand asymmetry**: (sense A>G − sense T>C) / sense A>G.
3. **Editing index**: AEI-style A:T>G:C mismatch rate over A+T coverage in repeats (SINE B1/B2 if `editing.sine_bed` is given), with A:T>C:G as the noise baseline.

Estimates 1 and 2 keep recurrent calls (recurrent edits count), except A:T>G:C calls within `editing.artifact_cluster_window` (2 kb) of a recurrent call of another class. Those are mismapping or paralog clusters, which show every class, while editing clusters show only A>G.

## C>T and APOBEC

**C>T and APOBEC.** C>U RNA editing (APOBEC1 in liver and gut) can only appear as C>T on the transcribed strand, the same logic as A>G for A-to-I. So the primary set leaves out the whole **C-to-U class** (`c2u_class`: sense C>T, plus C:G>T:A calls of unknown strand), and sense G>A (C>T on the template strand) is kept as the edit-free estimate of C:G>T:A. In liver, APOBEC1 C-to-U editing of 3' UTRs differs between strains and sexes, and edits that escape the context rules below are enough to create apparent strain and sex differences in burden, so the whole class is left out by default. `n_c2u_class` (PASS calls of either caller) and the per-library APOBEC1 index below are reported for use as covariates. Set `primary_set.exclude` without `c2u_class` to put the class back. Because transcribed G>A stays in, SBS96 C>T channels are still populated, by template-strand C>T only. Within the class, two flags, each reported with and without:
- `apobec_tcw`: C>T at TCW, the APOBEC3 DNA signature (SBS2/13).
- `apobec1_wcw` / `apobec1_like`: C>U in a WCW (A/U-flanked) context, the RNA editing preference of APOBEC1, which is the main C>U editor in mouse liver and gut. `apobec1_like` also needs a 3′ UTR position (exon past the last CDS base) or a mooring-like A/U-rich flank (≥ 70% A/U in the 10 nt 3′ of the C on the transcript). This mooring rule is a heuristic. `known_c2u` marks calls at known APOBEC1 sites: by default the 68 intestine and liver sites of Blanc et al. 2014 shipped in `resources/apobec1/` (`editing.c2u_sites`, GRCm39, lifted to the other assemblies), or a per-reference BED in `editing.c2u_bed`.

## APOBEC1 activity per library

**APOBEC1 activity per library** (`results/editing/{ref}/{cohort}.apobec1.tsv`). The C-to-U counterpart of the A-to-I editing index, measured from the reads and independent of the calls, so it can be compared across tissues and used as a covariate for C>T burden:
- known sites: edited-read fraction at the `editing.c2u_sites` sites with at least `editing.c2u_min_depth` reads (`site_index`, pooled; `site_mean_frac`, mean of per-site fractions), and the canonical *Apob* C6666 site alone (`apob_c6666_frac`). These are intestine and liver sites, so other tissues may have few covered sites.
- 3' UTR index: sense C-to-U reads per sense C read over callable 3' UTR bases (`utr3_c2u_index`), with sense G-to-A as the noise baseline (`utr3_g2a_index`) and their difference (`utr3_c2u_excess`). Does not depend on the site list. 3' UTRs that overlap on both strands are left out.
- expression: *Apobec1* fragments per million uniquely mapped fragments (`apobec1_cpm`, and `apobec1_fpkm` per kb of exons; gene picked by `editing.apobec1_gene`), counted from the existing BAMs.

`{cohort}.apobec1_sites.tsv` has the per-site counts and `{cohort}.apobec1_by_tissue.tsv` medians and ranges by tissue and line.

When the strand is unknown, both orientations are tested, so G>A at TGA/AGA (or WGW) is flagged as well.

## IBD-with-B6 sensitivity set

**IBD-with-B6 sensitivity set** (`ibd_b6:`). Each strain assembly is aligned to GRCm39 (minimap2 asm5), and 50 kb windows that are ≥ 80% aligned with divergence ≤ 0.05% are called identical by descent with B6. Calls and callable bases inside those windows, restricted to exons of transcripts annotated in every strain, are reported as `n_both_ibd` / `ibd_callable_bp` / `rate_both_ibd`. A strain effect that is driven by assembly or annotation differences should shrink in this set.

## Library strand

**Library strand.** Each sample's strandedness is inferred from reads over genes without an antisense overlap (`results/qc/{ref}/{sample}.strandedness.tsv`), or forced with `library.strandedness`. In a stranded library the transcript strand of a site is taken from the alt-supporting fragments when at least 90% of at least 3 agree (`strand_source = library`). Otherwise it comes from the gene annotation, and is `.` where genes on both strands overlap. This resolves overlapping antisense genes for the editing and APOBEC classes.

## Mutational opportunity

**One-strand classes.** Three substitution classes are counted on one transcript strand only in the default primary set: C:G>T:A as sense G>A (sense C>T is the C-to-U class), A:T>G:C as sense T>C (sense A>G is the editing class) and A:T>T:A as sense T>A (sense A>T is excluded as an RNA-strand artefact, `primary_set.exclude_tx`). Calls of these pairs without a known strand are left out too. Such a class can only be seen at the callable bases that carry the kept orientation's reference base on the sense strand, about half of the bases a two-strand class is seen at, so its raw count is about half of what a DNA-based spectrum would show. `{cohort}.spectrum_rates.tsv` gives each six-class substitution's count, the opportunity that was open to it and the rate: every callable base of the reference pair for a two-strand class, and the callable sense bases of the kept orientation (`results/callable/{ref}/{sample}.strand_trinuc.tsv`, gene-table strand, genes on one strand only) for a one-strand class. `share` is the class's part of the summed rates, a spectrum in which no class is halved. `{cohort}.sbs96.tsv` keeps the raw `n` and adds `n_strand_corrected` = `n` x both-strand opportunity / kept-strand opportunity of the channel's own trinucleotide (about 2 `n` for one-strand channels, `n` for the rest); `signatures.strand_corrected: true` fits those, and qtl2 `frac_CA` is computed from them. The scaling assumes that both strands mutate alike. Transcription-coupled repair and transcription-associated damage break that: in mouse liver A>G is in excess on the sense strand, the orientation that is excluded, so the scaled T>C is still a low estimate. An artefact in a kept orientation is scaled up with it. Report raw and scaled spectra side by side. A call's strand can also come from its alt-supporting fragments in a stranded library, where the gene table gives none; such calls are counted but their sites are not in the one-strand opportunity (a small upward bias).

**Site callable in a second tissue.** With `primary_set.min_site_tissues: 2` a call stays in the primary set only if its site is in the callable BED of at least one other tissue of the same animal; `n_tissues_callable` in the calls table gives the number of tissues. Without it, a heterozygous inherited variant that is expressed in one tissue, or an early embryonic one, passes as somatic: in CC, 35 of 59 calls could not be checked against another tissue. `callable_bp_primary` is cut to the bases that meet the rule (exactly, from the BEDs; the share is `site_tissue_share`). The per-context opportunities behind `spectrum_rates`, `sbs96` and the IBD rate are scaled by that share, which assumes the kept bases have the library's own base composition. The spike-in recall is not recomputed on the kept bases. Genes expressed in one tissue only leave the primary set.

**T>G in single-end stranded NovaSeq libraries.** In CC (GSE199702), 125 of 194 primary calls were T>G, most at the sequence TGAG in the direction of the read. Every read of a gene runs one way in such libraries, so the two-strand test cannot remove an error of that kind, and Shearwater passes it too. The CC overlay excludes T>G on both strands.

**VAF floor of the primary set.** `primary_set.min_vaf` (default 0.07) removes calls below that VAF from the primary set; they stay in the calls table with `primary` FALSE, and `n_primary_any_vaf` in the burden table counts the set without the floor. The spike-in `recall_primary` applies the same floor to the observed VAF of planted sites, so callable bases x recall stays the right denominator. The value was chosen on the GxDiet all-tissue data (an excess of sense G>A before C below it) and has not been checked on BXD, CC or DO.

**Mutational opportunity.** For every sample, `results/callable/{ref}/{sample}.trinuc.tsv` gives the 32 pyrimidine-centred trinucleotide counts of its final callable bases. `{cohort}.sbs96.tsv` gives SBS96 counts with that opportunity and the per-channel rate.

## Mutational signatures

**Mutational signatures** (`signatures:`). PASS calls outside the editing class are counted in SBS96 catalogs. These are rescaled from callable-territory to genome trinucleotide content (GRCm39, sampled) and pooled by each `pool_by` grouping (line, tissue, line_tissue) for de novo extraction with SigProfilerExtractor. Each sample is then fit with SigProfilerAssignment: the de novo signatures are decomposed into COSMIC for `signatures.genome`. The default is mm39; mm10 is also bundled. Fits come from `decompose_fit`.
- **RNA-SBS nuisance signatures.** If `signatures.rna_sbs` points to the COSMIC RNA-SBS file (192 RNA-strand channels), RNA-SBS1-5 are folded to 96 channels and added to the database as nuisance signatures, so editing and RNA-level artefacts are absorbed rather than leaking into SBS fits.
- **RNA-SBS QC fit.** RNA-SBS exposures are also fit on each sample's strand-resolved 192-channel catalog, next to strand-symmetric SBS1 and SBS5, and written to `results/signatures/rna_sbs_exposures.tsv` as QC. The RNA-SBS1 (ADAR) fraction is a fourth editing estimate and a covariate in mapping. These signatures come from human lung tumours. Mouse liver C>U editing is mostly APOBEC1, which RNA-SBS2 (APOBEC3A) may fit poorly.
- **Artifact flags.** De novo signatures that look like editing, APOBEC1, RT/deamination damage or 8-oxoG library damage are flagged in `signature_qc.tsv`.

## QTL mapping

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

## Early embryonic mosaic variants

**Early embryonic mosaic variants** (`mosaic:`). When an animal has several tissues (for example several organs from inbred mice, or kidney and heart from DO mice), a call whose alt allele is also seen in another tissue of the same animal is removed from the tissue's clonal burden (`cross_tissue`). Instead of being silently dropped, it is classified from the cohort's read counts in every tissue of the animal (`mosaic_class` in the calls table):
- `early_embryonic_mosaic`: alt reads (≥ `min_alt_reads`) in ≥ `min_tissues` tissues, below het VAF, and absent from other animals (panel of normals). Below het VAF means VAF ≤ `max_vaf` (0.35) in every carrying tissue with the cap. With the germline-het test, it means the alt and depth summed over the carrying tissues reject a het (`mosaic_p_het` < alpha), using the lowest `mu` and highest `rho` of those tissues' fits. One beta-binomial draw for the pooled reads is exact if ASE is the same in every tissue, and wider than the truth if ASE varies by tissue. So pooling gains power from several tissues without making a het look more mosaic-like than it is. `both` requires both rules.
- `private_germline`: VAF in the het range (`germline_vaf`, 0.35 to 0.65) in ≥ 80% of covered tissues. This is a private germline or residual heterozygous variant, not somatic.
- `shared_high_vaf`: shared, but not below het VAF (above `max_vaf` somewhere, or the pooled test cannot reject a het), and not het-like.
- `tissue_private`: seen in one tissue only (the clonal case).
- `single_tissue_animal`: the animal has one tissue, so it can't be assessed.

Each call also gets `n_tissues_alt`, `n_tissues_covered`, `tissues_alt`, `tissue_vafs` (VAF in every tissue) and `germ_layers`, the germ layers of the carrying tissues (ectoderm: hypothalamus, DVC, brain; mesoderm: heart, muscle, kidney, adipose, gonads; endoderm: liver, islets, pancreas, gut; editable in `mosaic.germ_layers`). Mosaic variants that pass every other filter are reported per animal in `results/mosaic/`, with their own burden (over bases callable in ≥ 2 of the animal's tissues), spectrum and a sharing summary by germ-layer pattern. A variant shared by tissues from different germ layers arose before gastrulation.

## Functional annotation

**Functional annotation.** A SnpEff database is built for each reference from the FASTA and GTF the samples were aligned to, so effects are computed in the calls' own coordinates (the own-strain assembly in `inbred` mode, GRCm39 for bxd/cc/do). Each call gets the most severe effect. Ensembl's strain gene builds record the GRCm39 transcript each strain transcript was projected from (`projection_parent_transcript`); that transcript and its GRCm39 gene are added as `parent_transcript`, `parent_gene_id` and `parent_gene_name`, so genes can be compared across strains. Without CDS in the annotation (`annotation.method: none`) the columns stay empty. Optionally (`annotation.dndscv.enabled`), dndscv estimates dN/dS for missense, nonsense and splice mutations with a reference built from the same GTF (stop codon included, longest complete CDS per gene). It runs without covariates, since dndscv's covariates are human-only, and needs many coding mutations to be informative (`min_mutations`, default 50).

## Spike-in recall

**Spike-in recall** (`spikein.enabled`, on by default). For every sample, `spikein.n_sites` known SNVs (default 200) are planted into its final BAM at sites of its own final callable BED, at target VAFs `spikein.vafs` (default 0.05, 0.1, 0.15, 0.2, 0.25; real somatic clones in bulk normal tissue mostly sit well below 0.2) plus `spikein.check_vafs` (default 0.3). Check VAFs are reported per VAF (`check_vaf` column) but left out of the overall recall and the burden correction. They show what the VAF cap or het test costs near its edge. Each fragment carries the alt allele with probability VAF, so mates agree. A>G and T>C are never planted, so the editing filters can't confound recall. The spiked sites then go through Mutect2 (with the panel of normals and the FilterMutectCalls threshold learned on the sample's real calls), the beta-binomial caller (against the other animals of the cohort) and the read filters (alt reads, both strands, and the same VAF cap or germline-het test as the real calls). `recall_primary` (the primary set's caller plus the read filters) mirrors the headline numerator `n_primary`, and `recall_both` mirrors `n_both`; dividing by them gives a recall-corrected burden, so strains, tissues or depths with different sensitivity can be compared. This is BAM-level spiking: it measures caller and filter sensitivity at each sample's real depth, error profile and masking, but not alignment bias against alt-carrying reads.

## Optional common reference

**Optional common reference** (`common_reference.enabled`, off by default). Every inbred sample is also aligned to GRCm39 and the own-assembly PASS calls are lifted across to check concordance (`results/concordance/`).

