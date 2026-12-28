# Vignette 1: a tour of the toy run

This vignette walks through the outputs of the [quick start](../quickstart.md) run on the bundled toy data. Every table and number below comes from a real run of that command with the conda environments (popsomatic v0.2, 597 jobs, 12 minutes on 4 cores including building the environments), so you can compare your own run line by line.

The toy genomes are 35 kb long, so rates per base look enormous. Ignore the magnitudes; the point is the structure.

## 1. What ran

```bash
ls results/
```

```
bam/  callable/  calls/  cohort/  editing/  genotypes/  mosaic/  mutect2/
qc/  qtl2/  refs/  spikein/  manifest.tsv  samples.resolved.tsv  ...
```

`results/samples.resolved.tsv` is the sample sheet with what the workflow decided for each sample: its **cohort** (who it is compared against) and its **reference**:

```tsv
sample  animal  line  mode    tissue  sex  diet     population  cohort     refs   genome
B6_1    B6m1    B6    inbred  liver   M    control              inbred-B6  B6toy
```

`results/manifest.tsv` lists, per sample and reference, where its BAM, callable bases, Mutect2 VCF and calls are. The toy config turns on the optional common reference, so CAST samples appear twice: on their own assembly (`ref_role` own) and on the B6 toy reference (common), for the concordance check.

## 2. Callable bases: the denominator

```bash
cat results/callable/B6toy/B6_1.summary.tsv
```

```tsv
sample  ref    callable_bp  callable_A  callable_C  callable_G  callable_T  ibd_callable_bp  ...
B6_1    B6toy  3196         792         842         797         765         3196
```

A base is callable when this sample covers it at depth ≥ 10 after the callers' read and base filters, it lies in an exon, and at least `pon.min_covered_animals` other animals of the cohort cover it too. Every burden is calls divided by this number, for this sample. `results/callable/{ref}/{sample}.trinuc.tsv` has the trinucleotide counts of the same bases, the opportunity for spectra.

## 3. Calls

```bash
cut -f1-9 results/calls/B6toy/bxd-BXD_test.pass.tsv | head -6
```

```tsv
sample      chrom  pos    ref  alt  caller  primary  class_tx  vaf
BXD1_liver  1      3240   A    T    both    TRUE     A>T       0.226
BXD2_liver  1      3263   C    T    both    TRUE     C>T       0.239
BXD2_liver  2      6137   T    C    both    TRUE     T>C       0.281
BXD3_liver  1      3286   C    T    both    TRUE     C>T       0.267
BXD3_liver  1      11238  G    T    both    TRUE     C>A       0.289
```

All the SNVs planted by the toy generator come back: 3 per inbred strain, and 14 of the 15 in BXD. The missing BXD one lies between two genotype markers that disagree, where the line's haplotype is unknown, so it is not callable by design. `caller` says which caller made the call (`both`, `mutect2` or `shearwater`), and `class_tx` is the change on the **transcribed** strand: `G>T` on the reference strand of a minus-strand gene is `C>A` on the transcript, as in BXD3's second call.

The full candidate table, `calls.tsv.gz`, also has every candidate that failed, with one `f_*` column per filter. That is where to look when a site you expected is missing.

The annotated table adds SnpEff effects and the GRCm39 parent gene, so genes can be matched across strain assemblies:

```
CAST_1  2  6141  G  T  missense_variant    MODERATE  GeneC
CAST_2  2  6182  A  T  synonymous_variant  LOW       GeneC
CAST_3  2  6223  C  T  missense_variant    MODERATE  GeneC
```

## 4. Burden

```bash
cut -f1,3,9,19-21,27-29 results/calls/B6toy/inbred-B6.burden.tsv
```

```tsv
sample  line  callable_bp  primary_set                                     n_primary  rate_primary  n_both  n_mutect2  n_shearwater
B6_1    B6    3196         either;-editing_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5  1          0.000313      1       1          1
B6_2    B6    3196         either;-editing_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5  1          0.000313      1       1          1
B6_3    B6    3196         either;-editing_class;-apobec1_like;-known_c2u;-tx:A>T;vaf>=0.07;alt_run<5  1          0.000313      1       1          1
```

`primary_set` spells out which calls the headline `n_primary` counts: here PASS calls of either caller, minus the A-to-I editing class and APOBEC1-like C-to-U calls. (The toy config uses `either` so that CI, which replaces GATK with a stub, still has calls; the real default is `mutect2` and also drops the whole C-to-U class.) The other 70-odd columns are robustness versions of the same count; [Outputs](../outputs.md) lists them.

## 5. Spike-in recall

```bash
awk -F'\t' 'NR==1 || ($1=="all" && $4=="all")' results/spikein/B6toy/inbred-B6.recall.tsv
```

```tsv
sample  line  tissue  vaf_target  check_vaf  n_sites  recall_mutect2  recall_shearwater  recall_read_filters  recall_primary  recall_both  median_depth
all     B6    all     all         FALSE      60       0.98            0.67               0.68                 0.68            0.65         77.5
```

For every sample, known SNVs were planted into its own BAM at its own callable bases, at VAFs from 0.05 to 0.25, and run through the same callers and filters. Recall here is the fraction recovered. Mutect2 alone finds almost all of them; the read filters (≥ 3 alt reads on both strands) cost the most at low VAF. `burden_corrected.tsv` divides each sample's burden by its own recall, which matters when samples differ in depth.

For BXD, CC and DO, `recall_by_haplotype.tsv` splits recall by the founder haplotype at each planted site:

```tsv
line  haplotype  vaf_target  n_sites  recall_mutect2  recall_shearwater  recall_read_filters  recall_primary
BXD1  B/B        all         12       0.92            0.67               0.67                 0.67
BXD1  D/D        all         8        1.00            0.75               0.63                 0.63
BXD3  B/B        all         15       1.00            0.67               0.73                 0.73
BXD3  D/D        all         5        1.00            0.80               0.80                 0.80
```

Check this before comparing lines or haplotypes: a QTL for burden is only believable if calls are equally easy to make on both founders.

## 6. BXD genotypes and mapping

```bash
head -3 results/genotypes/bxd-BXD_test/haplotypes.tsv
cat results/qtl2/bxd-BXD_test/notes.txt
ls results/qtl2/bxd-BXD_test/plots/
```

```tsv
unit  chrom  start  end    hap1  hap2
BXD1  1      0      13001  B     B
BXD1  1      15000  20000  D     D
```

The gap between 13001 and 15000 is a breakpoint interval: the markers on either side disagree, so it is left uncallable. `notes.txt` records what the qtl2 step skipped and why (for example, `frac_CA not scanned (fewer than 6 non-missing values or constant)`, `age not used as a covariate`). `plots/` has a genome-wide LOD plot for every phenotype, and LOD, allele-effect and SNP plots for every peak. With 8 toy lines and 20 permutations these peaks mean nothing; they are there to show the outputs.

## 7. DO: matched normals and mosaics

```bash
head -3 results/mosaic/B6toy/do-DO_test.burden.tsv
```

```tsv
animal  line  n_tissues  shared_callable_bp  n_mosaic  n_mosaic_both  n_mosaic_primary  ...
DO1     DO    2          3210                0         0              0
```

Each DO animal has liver and kidney; each tissue is the other's matched normal in Mutect2. Variants shared by both tissues below heterozygous VAF would be early embryonic mosaics; the toy data plant none, and none are called.

## 8. Logs and reruns

Every job has a log under `logs/`, and Snakemake's run log is in `.snakemake/log/`. Try changing one setting and dry-running:

```bash
snakemake -s ~/software/popsomatic/workflow/Snakefile --profile ~/software/popsomatic/profiles/local \
  -n --quiet rules --config 'filters={"min_alt_reads": 4}'
```

Snakemake lists 42 jobs, all downstream of the filter step (`filter_calls`, `spikein_eval`, `annotate_calls`, `qtl2_map`, ...): alignment and calling are reused. This is how to explore a threshold cheaply on a finished run.

!!! warning "Dry-run with the same profile you ran with"
    Without `--profile` (that is, without `software-deployment-method: conda`),
    Snakemake sees a different software environment for every rule and
    plans to rerun everything. Use the same profile and `conda-prefix` for
    dry runs as for the run itself.

Next: [inbred strains on real data](inbred-strains.md), or [analysing these tables in R](results-in-r.md).
