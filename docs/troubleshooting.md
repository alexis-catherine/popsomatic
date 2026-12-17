# Troubleshooting

Start with the log. Every job writes one under `logs/`, named after the rule and its sample (`logs/star/GRCm39/<sample>/<unit>.log`). Snakemake's own log of the whole run is the newest file in `.snakemake/log/`. With `show-failed-logs` (on in `profiles/local`), the log of a failed job is printed at the end of the run. On SLURM, the scheduler's log for each job is in `logs/slurm/`.

## Before the run

**The dry run stops with a schema or column error.** A sample sheet column is misspelled, a `mode` is not one of `inbred`, `bxd`, `cc`, `do`, or an ID has characters other than letters, digits and `_.-`. The message names the row.

**"Workflow defines configfile config/config.yaml but it is not present".** Snakemake looks for `config/config.yaml` in the folder you run it from. `cd` to the project folder (or use `./run.sh`, which does it for you).

**A warning that a cohort has fewer than k + 1 animals.** A base is callable only where at least `pon.min_covered_animals` (k, default 5) *other* animals are covered. A cohort of 4 animals therefore has no callable bases. Lower k for that study, knowing that the panel of normals is weaker.

## During the run

**"Directory cannot be locked".** Another Snakemake is running in this folder, or one was killed. Check (`ps`, `squeue --me`); if none is running, `./run.sh --unlock` and start again.

**Snakemake sits with nothing in the queue and nothing in the log.** On busy login nodes, Snakemake has been seen to stop making progress. Stop it with Ctrl-c, `--unlock`, and start again; it resumes from the files that exist. For long runs, use the [driver job](running.md#keeping-a-multi-day-run-alive-the-driver-job), which does this for you.

**Jobs rerun after a `git pull` although nothing important changed.** By default Snakemake reruns a job when its code, parameters or software environment changed. Add `--rerun-triggers mtime` to rerun only for newer input files. Use `./run.sh -n --quiet rules` after any update to see what would rerun, before starting.

**A dry run wants to rerun everything ("software environment definition has changed").** The dry run was started without the run's profile or `conda-prefix`, so Snakemake compares against a different software setup. Repeat it with the same `--profile` (and `--conda-prefix`, if you set one on the command line).

**STAR crashes with "Illegal instruction".** Older CPUs (without AVX2) cannot run some STAR builds. The STAR environment is pinned to a bioconda build that picks a matching binary; if you changed `workflow/envs/star.yaml`, change it back.

**MarkDuplicates or another Java step runs out of memory.** These rules ask for more memory on each retry. Make sure your profile has `retries: 1` or more. For very deep libraries, raise the rule's memory with `set-resources` in your profile.

**SRA downloads fail or are truncated.** `fetch_sra` validates each download with `vdb-validate`, and failed jobs are retried as often as the profile's `retries` allows. Network errors to NCBI are common on busy days; rerun, and limit parallel downloads (`--resources sra_downloads=2`). On a cluster, data-transfer nodes are often faster (see the CHPC profile for an example).

**Region downloads of the MGP VCF fail with "Invalid BGZF header".** Many parallel HTTPS range requests can fail. Download the VCF (or the chromosomes you need) once and give the local path in `genotypes.founder_vcf`.

**Disk fills up.** Set `fetch.keep_fastq: false`, put `tmpdir` on scratch, and stage the run (`--until fetch_sra`, then alignment, then calling). See [Resources and disk](running.md#resources-and-disk).

**Conda environment creation fails or is very slow.** Use a recent conda (≥ 24) or mamba, and keep one shared `--conda-prefix`. Snakemake warns when channel priority is not strict; the environments are built and tested without strict priority, so the warning can be ignored.

## After the run

**Very few calls, or none.** Check, in order: callable bases per sample (`results/callable/{ref}/{sample}.summary.tsv`); spike-in recall (`results/spikein/`); and the filter columns in `calls.tsv.gz` to see which filter removes the candidates. Low depth and small cohorts reduce callable bases sharply.

**Many calls in one strain or line only.** Look at the spectrum by transcribed-strand class before anything else. RNA editing (A>G on the transcribed strand; C>T in 3' UTRs from APOBEC1) and germline variants missing from the reference are the usual causes. The primary set already leaves out the editing classes; the `n_*` robustness columns in `burden.tsv` show how much each class contributes.

**BXD/CC/DO lines differ in clustered-event filtering.** Lines with more non-B6 sequence carry more germline differences from GRCm39. The workflow calls each line against its own pseudo-reference to avoid this; `recall_by_haplotype.tsv` shows whether sensitivity is equal across founder haplotypes before you compare them.

## Asking for help

Open an issue on [GitHub](https://github.com/alexis-catherine/popsomatic/issues) with the popsomatic version (`git describe --tags`), the Snakemake version, the command, and the failing job's log.
