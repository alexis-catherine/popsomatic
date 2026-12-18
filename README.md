# popsomatic

[![CI](https://github.com/alexis-catherine/popsomatic/actions/workflows/ci.yaml/badge.svg)](https://github.com/alexis-catherine/popsomatic/actions/workflows/ci.yaml)
[![Docs](https://img.shields.io/badge/docs-alexisgarretson.com%2Fpopsomatic-blue)](https://alexisgarretson.com/popsomatic/)

Somatic SNVs from bulk RNA-seq in genetically diverse mice. You give it FASTQs (or SRA run accessions) and a sample sheet that says which animal, line and population each library comes from. It runs alignment, a population-aware panel of normals, two callers and the RNA artifact filters, and returns per-sample calls, burden on that sample's own callable bases, spectra, and optional signatures and QTL scans.

The population design does the work a matched normal would do in a tumour study. Animals of an inbred line are genetically identical, so a true somatic variant should appear in one animal (one tissue of one animal). A variant seen in several animals is germline or artifact. How that is used depends on the population, so each sample has a **mode**:

| mode | population | aligned to | panel of normals |
|---|---|---|---|
| `inbred` | classical and wild-derived inbred strains | the strain's own assembly | other animals of the strain |
| `bxd` | BXD recombinant inbred lines | per-line pseudo-reference | animals of all lines |
| `cc` | Collaborative Cross | per-line pseudo-reference (GBRS) | animals of all lines |
| `do` | Diversity Outbred | per-animal pseudo-reference (GBRS) | other tissues of the animal + the population |

**Documentation: <https://alexisgarretson.com/popsomatic/>**, with installation, a quick start, vignettes for each mode, methods, outputs and the configuration reference. The same pages are in [`docs/`](docs/).

popsomatic is one of several packages listed on [alexisgarretson.com/software](https://alexisgarretson.com/software.html).

## Quick start

```bash
# Snakemake >= 8 and conda (Miniforge); per-step tools are installed by Snakemake
conda create -y -n popsomatic -c conda-forge -c bioconda "snakemake>=8,<10" pandas
conda activate popsomatic

git clone https://github.com/alexis-catherine/popsomatic.git ~/software/popsomatic

# Run the bundled toy dataset (every mode, 15-60 min the first time, mostly building conda environments)
cp -r ~/software/popsomatic/.test ~/popsomatic_toy && cd ~/popsomatic_toy
snakemake -s ~/software/popsomatic/workflow/Snakefile --profile ~/software/popsomatic/profiles/local --cores 4

# Start your own project, outside the code
bash ~/software/popsomatic/scripts/init_project.sh ~/projects/my_study
cd ~/projects/my_study    # fill config/samples.tsv, config/units.tsv, edit config/config.yaml
./run.sh -n                                # dry run
./run.sh --profile profiles/slurm          # or profiles/local --cores 16
```

## Status

v0.2 (December 2026). `inbred` mode has run at scale (hundreds of libraries, ten tissues). `bxd` has run on subsets of public BXD heart data; `cc` and `do` (through GBRS) on small public test sets only. Defaults may still change before 1.0; see the [changelog](docs/changelog.md).

## Layout

```
config/            config.yaml, sample and unit sheets, JSON schemas, overlays
profiles/          local, slurm, and chpc (Utah CHPC example)
workflow/          Snakefile, rules/, scripts/, envs/
R/                 analysis library (counts, PoN, beta-binomial, filters, burden, spectra, signatures, qtl2)
scripts/           project setup, SLURM driver job, sheet builders for public studies
docs/, mkdocs.yml  documentation site
tests/, .test/     unit tests, toy data, CI shims
```

## Running on Utah CHPC

Step-by-step first run on one dataset (GxDiet liver, chr19 smoke test then full run): [docs/chpc_quickstart.md](docs/chpc_quickstart.md).

## Citing

See [docs/citing.md](docs/citing.md) or GitHub's "Cite this repository" button (`CITATION.cff`). MIT licence ([LICENSE](LICENSE)).
