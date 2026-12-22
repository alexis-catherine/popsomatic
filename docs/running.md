# Running on a laptop, server or cluster

The workflow is the same everywhere. What changes is the **profile**: a folder with a `config.yaml` of Snakemake command-line defaults, chosen with `--profile`. Three ship with the code and are copied into each project by `init_project.sh`:

| profile | use it for |
|---|---|
| `profiles/local` | one machine: laptop, workstation, cloud VM, or an interactive node |
| `profiles/slurm` | any SLURM cluster (fill in the `EDIT_*` values) |
| `profiles/chpc` | the University of Utah CHPC setup the workflow was developed on; an example, see [Utah CHPC](chpc_quickstart.md) |

## One machine

```bash
./run.sh --profile profiles/local --cores 16
```

Snakemake runs jobs as local processes, never more at once than fit into `--cores` and the memory in the profile's `resources: mem_mb`. Set that to what the machine can spare. A mouse study needs a machine with at least 64 GB for the STAR index and the IBD alignment.

Keep long runs alive across a dropped connection with `tmux` (or `screen`):

```bash
tmux new -s popsomatic      # start; detach with Ctrl-b d
tmux attach -t popsomatic   # come back later
```

## SLURM

```bash
pip install snakemake-executor-plugin-slurm   # once, in the popsomatic env
```

Edit `profiles/slurm/config.yaml`:

- `slurm_account`, `slurm_partition`: from `sacctmgr show assoc user=$USER` and `sinfo -s`, or your cluster's documentation.
- `tmpdir`: a scratch path with room for STAR and Picard temporary files (tens of GB per job).
- `conda-prefix`: where the conda environments go (~10 GB); somewhere with quota.

Then build the environments once, on the login node, so that the first jobs do not all race to create them:

```bash
./run.sh --profile profiles/slurm --conda-create-envs-only
./run.sh --profile profiles/slurm -n --quiet rules     # the plan
./run.sh --profile profiles/slurm                      # the run
```

Snakemake itself stays running and submits each job with `sbatch` as soon as its inputs exist; it does not need many resources, but it must keep running until the end (often days).

### Keeping a multi-day run alive: the driver job

Login nodes reboot, and tmux sessions on them die with them. For long runs, run Snakemake itself as a small, long SLURM job with `scripts/slurm/run_driver.sh`:

```bash
mkdir -p logs/driver
sbatch -A <account> -p <partition> ~/software/popsomatic/scripts/slurm/run_driver.sh
squeue --me                                   # the driver, then the jobs it submits
tail -f logs/driver/psm-driver-<jobid>.out    # the driver's own log
```

The driver asks for 2 cores and 16 GB for up to 14 days, restarts Snakemake if it stops making progress with nothing in the queue, and stops it cleanly before the time limit. Arguments after the script name go to Snakemake. Settings are environment variables listed at the top of the script, e.g. `--export=ALL,PSM_CONDA_ENV=$HOME/envs/popsomatic`. Your cluster must allow jobs to submit jobs; most do.

### Staging a big run

Large public studies are easier in stages, with `--until <rule>` (run everything up to and including that rule):

```bash
./run.sh --profile profiles/slurm --until fetch_sra --resources sra_downloads=4   # downloads only
./run.sh --profile profiles/slurm --until mask_block_ends                         # + alignment
./run.sh --profile profiles/slurm                                                 # calling and the rest
```

`--resources sra_downloads=4` caps parallel SRA downloads; `pseudo_index=6` caps how many per-genome pseudo-reference indexes (BXD/CC/DO, ~30 GB of disk each) exist at once.

## Other schedulers and the cloud

Snakemake supports other back ends through [executor plugins](https://snakemake.github.io/snakemake-plugin-catalog/): `cluster-generic` (PBS, SGE, LSF via your own submit command), `kubernetes`, `googlebatch`, `aws-batch` and others. Copy `profiles/slurm`, replace `executor: slurm` and the `slurm_*` resources with the plugin's options, and keep the rest. These are untested with popsomatic; please report what works.

## Resources and disk

| step | memory | notes |
|---|---|---|
| STAR genome index | ~40-48 GB | once per assembly (and per BXD/CC line or DO animal pseudo-reference) |
| IBD-with-B6 alignment | ~64 GB | once per non-B6 assembly, inbred mode |
| STAR alignment | ~40 GB | per run (the genome index is loaded into memory) |
| MarkDuplicates | 32 GB, +16 GB on retry | Java heap is set from the job memory |
| everything else | 2-16 GB | |

Disk, per library of ~50 M read pairs: FASTQs ~5-8 GB while aligning (set `fetch.keep_fastq: false` to delete them after alignment), final BAM ~3-5 GB, kept because every cohort pileup reads every BAM of the cohort. Plan on ~4 GB per library kept plus ~100 GB of references and indexes. BXD/CC/DO pseudo-references add ~30 GB per genome while it is being aligned (the STAR index, removed afterwards) and ~6 GB per genome that is kept (`genotypes.keep_pseudo`), so that a later launch does not rebuild them and redo the alignments.

## Software environments without conda

Each rule declares a conda environment in `workflow/envs/`. If your cluster prefers containers, Snakemake can run each conda environment inside a container (`--software-deployment-method conda apptainer` with a `container:` image that has conda). `cc` and `do` modes always need Apptainer/Singularity for GBRS.
