# Installation

popsomatic is a Snakemake workflow, not a package you import. You install three things once: conda, Snakemake, and a copy of the workflow. Every tool the workflow calls (STAR, GATK, samtools, R packages, ...) is installed by Snakemake itself, into one conda environment per step, the first time that step runs.

## Requirements

| | toy data (quick start) | one mouse study |
|---|---|---|
| OS | Linux x86-64 (macOS untested) | Linux x86-64; a SLURM cluster for more than ~20 libraries |
| Cores | 2-4 | 8-16 per job |
| Memory | 4 GB | 48 GB for each STAR genome index, 64 GB for the IBD alignment, 8-32 GB for most jobs |
| Disk | ~6 GB (mostly conda environments) | ~10 GB per library while running (FASTQ + BAM), ~4 GB per library kept |
| Network | conda channels | plus NCBI SRA, Ensembl FTP, EBI FTP (MGP variants) |

`cc` and `do` modes also need [Apptainer](https://apptainer.org) (or Singularity), because GBRS runs from its official container.

## 1. Conda

If you do not have conda or mamba, install [Miniforge](https://github.com/conda-forge/miniforge):

```bash
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p $HOME/miniforge3
source $HOME/miniforge3/etc/profile.d/conda.sh
```

On a cluster, install it somewhere with a few tens of GB of quota (group or project space) if your home directory is small.

## 2. Snakemake

Make one small environment that only drives the workflow:

```bash
conda create -y -n popsomatic -c conda-forge -c bioconda \
  "snakemake>=8,<10" snakemake-executor-plugin-slurm pandas
conda activate popsomatic
snakemake --version
```

`snakemake-executor-plugin-slurm` is only needed on a SLURM cluster.

!!! tip "Snakemake in one paragraph"
    A Snakemake workflow is a set of **rules**. Each rule says which files it
    makes (outputs), which files it needs (inputs), and the command that turns
    one into the other. You ask for final files; Snakemake works backwards
    through the rules to find every job needed, runs only those whose outputs
    are missing or out of date, and runs independent jobs in parallel. If you
    have used SLURM dependency chains (`--dependency=afterok`), it is the same
    idea, but the dependencies are worked out from file names instead of
    written by hand. Nextflow users: a rule is a process, and files play the
    part of channels.

## 3. The workflow

Clone the code once, ideally at a release tag so results are reproducible:

```bash
git clone https://github.com/alexis-catherine/popsomatic.git ~/software/popsomatic
cd ~/software/popsomatic
git tag                     # list releases
git checkout v0.2.0         # or stay on main for the latest changes
```

Then keep each analysis in its **own project folder**, outside the code:

```bash
bash ~/software/popsomatic/scripts/init_project.sh ~/projects/liver_study
cd ~/projects/liver_study
```

This creates `config/` (a copy of the default `config.yaml` and empty sample sheets), `profiles/local` and `profiles/slurm`, and a `run.sh` that calls this copy of the workflow:

```bash
./run.sh -n        # same as: snakemake -s ~/software/popsomatic/workflow/Snakefile -n
```

Snakemake reads `config/config.yaml` from the folder it is run in and writes `results/`, `logs/` and `.snakemake/` there. Updating or switching the code (`git pull`, `git checkout`) never touches a project's configuration or results.

!!! note "Running from inside the clone"
    You can also run from the repository root (`snakemake --profile profiles/local`)
    with the sheets in the clone's own `config/`. That is simplest for a single
    study, but `git pull` then has to merge with your edits.

## 4. Check the installation

Run the [quick start](quickstart.md). It uses the toy data shipped in `.test/` and exercises every mode.

## Building this documentation

```bash
pip install -r docs/requirements.txt
mkdocs serve          # http://127.0.0.1:8000, reloads as you edit docs/
mkdocs build --strict # writes site/
```
