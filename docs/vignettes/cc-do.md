# Vignette 4: Collaborative Cross and Diversity Outbred

**Design:** the smallest possible runs of each mode, on public data:

- **CC:** one CC001 female heart library ([GSE199702](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199702), GSM5982016; two SE runs).
- **DO:** one DO female with two tissues, kidney ([GSE121330](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121330), GSM3431630) and heart ([PRJNA510989](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA510989), SRR8366194).

This shows the setup and the extra pieces these modes need. One animal per cohort has no panel of normals, so its calls are **not** interpretable; a real study needs many animals.

**You need:** [Apptainer](https://apptainer.org) or Singularity (GBRS runs from its container), the GBRS reference bundle, and the MGP VCFs for the seven non-B6 founders.

## How CC and DO modes work

Both start from **GBRS** (Choi et al. 2020), which reconstructs each genome's eight-founder haplotypes from its own RNA-seq reads:

- **CC** lines are inbred, so GBRS is run on all libraries of a line together and haplotypes are called homozygous (`genotypes.gbrs.cc_het: false`; stretches without a ≥ 0.75 founder become uncallable gaps). Each line gets a pseudo-reference, as in BXD mode.
- **DO** mice are heterozygous almost everywhere, so each **animal** gets its own pseudo-reference (homozygous-alt founder SNVs) and STAR's WASP filter removes reads that align better to one allele at heterozygous sites. DO mode then needs **at least two tissues per animal**: the other tissues of the same mouse are passed to Mutect2 as matched normals, which is the only way to remove that animal's private germline heterozygotes.

In both modes the cohort is the whole study (`population`), as in BXD.

## Inputs to download first

| key | file |
|---|---|
| `genotypes.gbrs.data_dir` | GBRS reference bundle for GRCm39 / Ensembl 105 (Zenodo record 8186981), unpacked |
| `genotypes.founder_vcf`, `founder_indel_vcf` | MGP REL-2112 SNPs and indels; a per-chromosome copy with the founders A_J, 129S1_SvImJ, NOD_ShiLtJ, NZO_HlLtJ, CAST_EiJ, PWK_PhJ, WSB_EiJ |
| `genotypes.gbrs.container` | pulled automatically by Apptainer (`docker://quay.io/jaxcompsci/gbrs_py3`) |

## Sheets and overlay

```tsv
sample        animal    line   mode  tissue  sex  diet  population  generation
GSM5982016    CC001_F   CC001  cc    heart   F    chow  CC_heart
GSM3431630    DO-1093   DO     do    kidney  F    chow  DO_JAC      11
DO1093_heart  DO-1093   DO     do    heart   F    chow  DO_JAC      11
```

```tsv
sample        unit         layout  srr
GSM5982016    SRR18521857  SE      SRR18521857
GSM5982016    SRR18521858  SE      SRR18521858
GSM3431630    SRR8064047   SE      SRR8064047
GSM3431630    SRR8064048   SE      SRR8064048
DO1093_heart  SRR8366194   SE      SRR8366194
```

`generation` is the DO outbreeding generation, which sets GBRS's recombination prior. Both DO libraries share `animal: DO-1093`; that is what makes the heart the kidney's normal and vice versa.

```yaml
samples: config/samples.tsv
units: config/units.tsv
contigs_regex: '^19$'
scatter_count: 2
pon:
  min_covered_animals: 0     # one animal per cohort: nothing to require (demo only)
genotypes:
  founder_vcf: mgp/snps.chr19.vcf.gz
  founder_indel_vcf: mgp/indels.chr19.vcf.gz
  gbrs:
    data_dir: /path/to/gbrs_GRCm39
star:
  sjdb_overhang: 99
signatures:
  enabled: false
```

## Run

```bash
./run.sh --configfile config/config.yaml config/overlay.yaml \
  --profile profiles/slurm --software-deployment-method conda apptainer
```

`--software-deployment-method conda apptainer` lets the GBRS rule use its container while every other rule keeps its conda environment.

## What to look at

- `results/genotypes/{cohort}/haplotypes.tsv`: founder blocks per genome. GBRS output columns are detected heuristically, so check this on the first run of a new dataset.
- WASP het sites per genome (in the logs) and the masks of breakpoint gaps and founder indels.
- `results/mosaic/{ref}/{cohort}.mosaic.tsv`: in DO, variants shared by both tissues below het VAF are candidate early embryonic mosaics; those near 0.5 in both are private germline.

## Status

Both modes have run end to end on exactly this data (chr19 reads only, GBRS 1.1.0). Neither has yet been run on a full-size CC or DO study, so treat the defaults for these modes as provisional and check haplotypes and spike-in recall carefully.
