# Vignette 3: BXD recombinant inbred lines

**Design:** heart ventricle RNA-seq of six BXD lines (two mice each) and the parental strains C57BL/6J and DBA/2J (three mice each), from GEO [GSE348752](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348752). The first 4 M read pairs of each library are used, and calling is restricted to chromosome 19.

**You need:** ≥ 64 GB of memory (one STAR index per line), ~200 GB of disk, sra-tools and bcftools for the download script, and most of a day.

**Files:** [samples.tsv](bxd-heart/samples.tsv), [units.tsv](bxd-heart/units.tsv), [overlay.yaml](bxd-heart/overlay.yaml), [get_data.sh](bxd-heart/get_data.sh).

## How BXD mode works

Each BXD line is a fixed mosaic of B6 and DBA/2J chromosome segments. popsomatic turns that into a reference for each line:

1. **Haplotypes.** The GeneNetwork genotype file (`BXD.geno`) gives B or D at each marker for each line. Between two markers that agree, the line carries that founder. Where neighbouring markers disagree the breakpoint is somewhere in between; that interval is left as a **gap** (`genotypes.breakpoints: gap`): not patched, not callable.
2. **Germline SNVs.** Inside D blocks, the line carries DBA/2J's SNVs from the Mouse Genomes Project (MGP). These are written into GRCm39 to make the line's **pseudo-reference**, so a D read matches its reference and DBA/2J germline variants do not become candidates. Coordinates stay GRCm39, so territory and annotation are shared by all lines. MGP DBA/2J indels are masked out of the callable bases instead, because the pseudo-reference holds SNVs only.
3. **Calling.** Each library is aligned to and called against its line's pseudo-reference. A second, calling-only copy also carries hom-alt sites seen in the line's own RNA that the MGP catalogue missed (`genotypes.rna_homalt`), so that they do not set off Mutect2's clustered-event filter.
4. **Panel of normals across lines.** With one to three mice per line, a within-line normal has no power. But a germline or artifact allele recurs in every line that carries the same haplotype, while a somatic variant is private to one animal. So the cohort is the whole study (`population: BXD_heart`), and a site is removed if alt reads appear in ≥ 2 animals.

The parents are part of the cohort: `genotypes.bxd.fixed_lines` gives B6 all-B and DBA2J all-D, since `BXD.geno` has no parent columns.

!!! warning "Check equal sensitivity before comparing haplotypes"
    Any comparison of B and D (a QTL, or lines grouped by the allele at a
    candidate gene) assumes that calls are equally easy to make on both
    haplotypes. Look at `results/spikein/GRCm39/bxd-BXD_heart.recall_by_haplotype.tsv`
    first: recall at spike-ins planted in B/B and D/D blocks should match.

## Set up and download

```bash
bash ~/software/popsomatic/scripts/init_project.sh ~/projects/bxd_heart
cd ~/projects/bxd_heart
V=https://alexis-catherine.github.io/popsomatic/vignettes/bxd-heart
for f in samples.tsv units.tsv overlay.yaml get_data.sh; do curl -fsSL -o config/$f $V/$f; done
bash config/get_data.sh      # reads, BXD.geno + mm10->mm39 chain, MGP chr19 subsets
```

`get_data.sh` uses `fastq-dump -X` to take the first 4 M pairs of each run (set `N_SPOTS` to change it), and `bcftools view -r 19 -s DBA_2J` to cut the MGP VCFs down to what this run needs. On a cluster, downloading big shared files once like this is more reliable than letting many jobs fetch regions over HTTPS.

The sample sheet (in BXD mode the `population` names the cohort):

```tsv
--8<-- "docs/vignettes/bxd-heart/samples.tsv"
```

The overlay:

```yaml
--8<-- "docs/vignettes/bxd-heart/overlay.yaml"
```

## Run

```bash
./run.sh --configfile config/config.yaml config/overlay.yaml -n --quiet rules
./run.sh --configfile config/config.yaml config/overlay.yaml --profile profiles/slurm \
  --resources pseudo_index=4
```

`--resources pseudo_index=4` caps how many line pseudo-references and STAR indexes exist at once (each ~30 GB on disk for a full genome).

## What to look at

| file | what to check |
|---|---|
| `results/genotypes/bxd-BXD_heart/haplotypes.tsv` | B/D blocks per line; gaps at breakpoints |
| `results/genotypes/bxd-BXD_heart/germline.vcf.gz` | DBA/2J SNVs each line carries |
| `results/calls/GRCm39/bxd-BXD_heart.burden.tsv` | burden per mouse; lines with one mouse get `line_singleton` calls |
| `results/calls/GRCm39/bxd-BXD_heart.calls.tsv.gz` | `known_germline` flags germline SNVs that reached the candidates |
| `results/spikein/GRCm39/bxd-BXD_heart.recall_by_haplotype.tsv` | recall in B/B vs D/D blocks |

## Mapping

With all lines of a real study, set `qtl2.enabled: true` (the default). popsomatic builds genotype probabilities from the same haplotypes and runs r/qtl2 scans of log burden and spectrum phenotypes, with LOCO kinship, permutation thresholds and covariates (sex, diet, age where they vary). Six lines, as here, are far too few: the scan needs at least `qtl2.min_individuals` (10) and, in practice, dozens of lines. `results/qtl2/{cohort}/inputs.rds` holds everything needed for your own qtl2 analyses.

## The full study

`scripts/bxd_sheets.py` builds sheets for three public BXD studies (aging liver GSE310411, heart GSE348752 + GSE347831, cecum PRJNA953833) straight from GEO and SRA, and `config/bxd_all.yaml` is the matching overlay. It is a worked example of turning public metadata into sheets: line names are normalised to GeneNetwork's, and mice that gave both liver and cecum share an animal ID.
