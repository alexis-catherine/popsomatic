# Quick start: the toy data

The repository ships a tiny, synthetic dataset in `.test/` that runs every part of the workflow on a laptop. It is the fastest way to check an installation and to see what the outputs look like before you spend cluster time on real data.

What is in it (made by `tests/make_test_data.py`):

- Two 35 kb "genomes": `B6toy`, and `CASTtoy` with 1% SNPs, each with a small GTF.
- **Inbred:** three B6 and three CAST animals (one liver each), with one planted clonal SNV per animal.
- **DO:** three animals with liver and kidney each (matched normals across tissues).
- **BXD:** eight lines that are mosaics of the two toy genomes (CAST stands in for DBA/2J), with 1-3 planted SNVs each, a `.geno` file, and a founder VCF.

## Run it

```bash
conda activate popsomatic
cp -r ~/software/popsomatic/.test ~/popsomatic_toy     # keep the clone clean
cd ~/popsomatic_toy

# 1. Dry run: list the jobs without running anything
snakemake -s ~/software/popsomatic/workflow/Snakefile -n --quiet rules

# 2. Run on 4 cores, building each step's conda environment on first use
snakemake -s ~/software/popsomatic/workflow/Snakefile \
  --profile ~/software/popsomatic/profiles/local --cores 4
```

What each part does:

- `-s .../workflow/Snakefile` points Snakemake at the workflow code. Everything else (config, data, results) is read from and written to the folder you are in.
- `-n` (dry run) builds the plan and prints it. `--quiet rules` shortens the plan to a count of jobs per rule. Always dry-run first: it catches sample-sheet and config errors in seconds.
- `--profile profiles/local` loads a file of default options (run locally, use conda, keep going after a failure, print shell commands). A profile saves you typing the same ten flags.
- `--cores 4` caps how many cores the jobs use at once.

The first run builds about a dozen conda environments (about 4 GB) and then runs about 600 small jobs. On a 4-core machine with a fast network the whole thing took 12 minutes; allow up to an hour on a slow connection. Later runs reuse the environments.

!!! tip "Share the conda environments between projects"
    Environments are created under `.snakemake/conda` in the project folder.
    Pass `--conda-prefix ~/snakemake_conda` (or set `conda-prefix` in your
    profile) to build them once for all projects.

## Check it worked

The planted SNVs should come back:

```bash
for c in results/calls/B6toy/inbred-B6 results/calls/CASTtoy/inbred-CAST; do
  echo "$c: $(tail -n +2 $c.pass.tsv | wc -l) PASS calls (3 planted)"
done
tail -n +2 results/calls/B6toy/bxd-BXD_test.pass.tsv | wc -l    # 14 of 15 planted
```

One BXD SNV lies between two markers that disagree, where the haplotype is unknown, so it is not callable by design.

Then take the [tour of the toy run](vignettes/toy-tour.md), which walks through the output tables.

## Re-running and cleaning up

Snakemake remembers what it made. Running the same command again does nothing if nothing changed. If you edit the config or a sample sheet, it reruns only the jobs affected. To start over, delete `results/` (and `logs/`).

If a run was interrupted (power cut, closed laptop), Snakemake may report the folder as **locked**. Make sure no other Snakemake is running there, then:

```bash
snakemake -s ~/software/popsomatic/workflow/Snakefile --unlock
```
