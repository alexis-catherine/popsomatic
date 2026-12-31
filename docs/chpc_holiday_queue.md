# Queueing long runs on CHPC (unattended, e.g. over the holidays)

Each run lives in its own clone, with its own tmpdir, and is driven by
`scripts/chpc/run_driver.sh`, which runs Snakemake itself as a SLURM job
instead of in tmux on the login node. Stages that must run in order are
chained with SLURM dependencies (`--dependency=afterok:<jobid>`).

## Why a driver job

Snakemake's controlling process only submits and watches jobs, but it has to
stay alive for the whole run. On the login node it is lost when the node is
rebooted, and twice (Dec 2026) it stopped making progress with an empty
queue. Inside a SLURM job (2 cores, 16 GB, up to 14 days on quinlan-rw) a
reboot of the login node does not matter. The script also has a watchdog:
when no job of the run is queued or running, no local job is running and
Snakemake's log has been silent for 2 hours (two checks in a row), it stops
Snakemake (SIGINT, its clean stop) and starts it again. A run that ends with
failed jobs is started again too, up to 3 starts in all. Snakemake resumes
from the files it already made, as after any restart.

Analogy: the driver job is the head job of a Nextflow run submitted to the
cluster; `afterok` between driver jobs is the dependency chain you would
write by hand for SLURM arrays.

The SLURM plugin warns "You are running snakemake in a SLURM job context";
that is expected. It clears the job's `SLURM_*` variables before submitting
(plugin 2.8.0 source), and the driver does the same.

## The queue

| # | Run | Clone | Stage | Starts | Notes |
|---|-----|-------|-------|--------|-------|
| 1 | GxDiet all tissues | `popsomatic-alltissue` | to the end (calling, summaries) | now, once PR 34 and 35 are merged and pulled | replaces the tmux run (`--until mask_block_ends`) |
| 2a | BXD downloads | `popsomatic-bxd` | `--until fetch_sra`, 4 downloads | now, in parallel with 1 | DTN partition; 472 runs |
| 2b | BXD alignment | `popsomatic-bxd` | `--until mask_block_ends` | `afterok` 2a | per-line pseudo-references; lower priority (`--nice`) than 1 |
| 3 | BXD calling | `popsomatic-bxd` | to the end | after issue #20 is settled | not queued |
| 4a | DO aging kidney + heart | `popsomatic-ccdo` | `--until fetch_sra` | now (DTN partition) | `config/do_jac.yaml`; 188 mice x 2 tissues, 775 runs; first, since older mice should carry more mutations |
| 4b | CC liver, kidney, heart | `popsomatic-ccdo` | `--until fetch_sra` | after 4a | `config/cc_unc.yaml`; 58 lines x 2 mice x 3 tissues, 1,170 runs |
| 4c | CC / DO alignment and calling | `popsomatic-ccdo` | to the end | after BXD calling has worked at full size | needs the GBRS bundle and apptainer (below) |
| 5 | B6 aging pilot | `popsomatic-b6pilot` | to the end | done Dec 31 | `config/b6_aging_pilot.yaml`; 36 mice, 6 and 27 months, 4 tissues, 142 runs |
| 6 | B6 aging, all six ages | `popsomatic-b6aging` | three stages, below | calling waits for the pilot's contamination check | `config/b6_aging.yaml`; 104 mice, 411 runs, 269 of them new |

BXD alignment does not wait for issue #20. Reads are aligned to each line's
SNV pseudo-reference (GRCm39 + the line's homozygous DBA/2J SNVs from
BXD.geno x MGP). The #20 work changes only the calling-only copy of that
reference (`genotypes.rna_homalt` -> `calling.fa`) and the callable masks,
both downstream of the BAMs (`workflow/rules/common.smk`, `call_fa` vs
`calling_fa`). A #20 fix that changed the alignment reference itself (for
example indels or paralog sequence in the pseudo-reference) would mean
realigning, but nothing in the current plan does that.

Downloads first, then alignment, because the 84 per-line STAR indexes
(about 25 GB each, kept until all of a line's libraries are aligned) would
otherwise all be built while the downloads trickle in. With the FASTQs
already on disk, each line's libraries align right after its index is
built, and `--resources pseudo_index=6` keeps at most 6 being built at once.

## Disk (estimates from SRA sizes, Dec 16 2026)

BAM size is scaled from the GxDiet liver run (about 0.5 GB of final BAM per
Gbp of reads); FASTQ.gz is taken as about the size of the .sra files.

| Data | Libraries | Reads | FASTQ (transient) | Final BAMs |
|------|-----------|-------|-------------------|------------|
| BXD liver GSE310411 | 150 | 1.08 Tbp PE150 | 0.42 TB | ~0.55 TB |
| BXD heart GSE348752 + GSE347831 (BXD, B6, D2 only) | 225 | ~1.55 Tbp PE150 | ~0.45 TB | ~0.8 TB |
| BXD cecum PRJNA953833 (host RNA only) | 80 | 0.15 Tbp SE75 | 0.05 TB | ~0.08 TB |
| **BXD total** | 455 | ~2.8 Tbp | **~0.9-1.2 TB** | **~1.4 TB** (+ ~0.15 TB pseudo indexes while aligning) |
| CC GSE199702 (3 tissues) | 348 | 1.11 Tbp SE100 | 0.54 TB | ~0.55 TB (+ ~0.3 TB pseudo-reference FASTAs, 58 lines) |
| DO kidney GSE121330 + heart PRJNA510989 | 376 | 1.64 Tbp SE100 | 1.31 TB | ~0.8 TB (+ ~1.0 TB pseudo-reference FASTAs, 188 animals) |
| B6 aging pilot GSE314817 | 142 | ~2.95 Tbp PE76 | ~1.9 TB | ~1.5 TB |
| B6 aging, the four middle ages of GSE314817 | 269 | ~5.7 Tbp PE76 | ~3.6 TB | ~2.8 TB |
| Attie DO HF/HS, 5 tissues | ~2,280 | ~22 Tbp | ~6.9 TB | ~11 TB |

FASTQs are deleted as each library is aligned (`fetch.keep_fastq: false`).
The MGP SNP + indel VCFs add about 25 GB.

CC and DO FASTQ sizes were refreshed on Dec 24 2026 from ENA's
`fastq_bytes` (gzipped FASTQ, which for these older HiSeq runs is larger
than the .sra files). Each CC line and DO animal also gets its own
pseudo-reference (`genome.fa` + `calling.fa`, about 5.4 GB per genome,
kept with `genotypes.keep_pseudo: true`), which the first estimate left
out. Peak for DO is about 3.3 TB and for CC about 1.5 TB.

## CC and DO (`popsomatic-ccdo`)

Sheets: `python scripts/ccdo_sheets.py do config/samples_do.tsv config/units_do.tsv`
(and `cc ...`), from public GEO and ENA metadata. DO mode needs two tissues
per animal, so the 4 heart-only DO mice are left out.

Downloads need nothing beyond the usual setup except the GBRS reference
bundle (Zenodo 8186981): the workflow plan reads its grid file even for
`--until fetch_sra`. Only the small files are needed (about 2 GB; the
founder FASTAs and GTFs are not used).

Before alignment: `gbrs_sample` runs in a container
(`genotypes.gbrs.container`), which Snakemake uses only with
`--software-deployment-method conda apptainer` (and `module load apptainer`
in the driver's environment). Check that the image can be pulled on
redwood before launching alignment.

On redwood, pull the image once to a `.sif` file on lab scratch and give
that path as `genotypes.gbrs.container` in the run's `config/local*.yaml`,
then set the profile's apptainer arguments:

```
software-deployment-method: [conda, apptainer]
apptainer-args: "--bind /scratch,/uufs,<containers>/fips_off:/proc/sys/crypto/fips_enabled"
```

where `<containers>/fips_off` is a one-line file holding `0`
(`echo 0 > <containers>/fips_off`). The redwood nodes run the kernel in
FIPS mode (`cat /proc/sys/crypto/fips_enabled` prints 1). The pysam inside
the GBRS image is a PyPI wheel that bundles its own FIPS-patched OpenSSL
(1.0.1e-fips in pysam 0.19 and older, 1.1.1k FIPS in 0.22-0.24.0). That
copy switches itself into FIPS mode when the kernel flag is 1, fails its
own integrity self-test because the wheel renamed the library, and aborts
with `OpenSSL internal error: FATAL FIPS SELFTEST FAILURE` as soon as
`emase bam2emase` (or anything else that loads pysam) starts. Bowtie
finishes first, so the job dies a few minutes in. Setting
`OPENSSL_FORCE_FIPS_MODE=0` does not help; only hiding the kernel flag
inside the container does. The bind affects only the container, not the
host. Snakemake passes `apptainer-args` to every SLURM job base64-encoded,
so the comma-separated string arrives intact.

## B6 aging pilot (done)

Sheets: `python scripts/atlas_sheets.py config/samples_b6_aging_pilot.tsv
config/units_b6_aging_pilot.tsv`, from public GEO, BioSample and ENA metadata.
Four tissues at 6 and 27 months of the GSE314817 atlas (8 mice per sex at 6
months, 10 at 27). GEO has no kidney for one old male and no liver for one
old female, so there are 142 libraries, not 144. `--ages all --tissues all`
gives the whole atlas (2,432 libraries) with the same mouse names.

Libraries are about 2.4 times as deep as a typical GxDiet library (125-130M
against 56M read pairs), so a download needs more temporary space (the
uncompressed FASTQ is roughly 60 GB per library) and per-library jobs take
longer. ENA's copy of 7 kidney runs has no read counts; the runs are on SRA's
AWS mirror. The disk figures above are scaled up for those 7.

## B6 aging, all six ages (`popsomatic-b6aging`)

Sheets: `python scripts/atlas_sheets.py config/samples_b6_aging.tsv
config/units_b6_aging.tsv --ages all`. 104 mice at 6, 12, 18, 21, 24 and 27
months (8 per sex at 6 to 21 months, 10 at 24 and 27), same four tissues.
GEO lacks one tissue for five of the mice, so there are 411 libraries, not
416. The pilot's 142 rows are unchanged, mouse names included.

`samples_b6_aging.tsv` has an `age` column in months. The workflow accepts it
but does not carry it into `results/samples.resolved.tsv`: join the burden
tables to the sheet by `sample` for the age model.

Give this run its own clone. All B6 mice form one cohort, so in the pilot's
clone it would overwrite the pilot's panel of normals, calls and tables.
Alignment does not depend on the cohort, so the pilot's BAMs are reused
through hard links (no copy, no extra space). Make the links before the
first dry run, or all 411 libraries are downloaded again:

```bash
cd ../popsomatic-b6aging
P=../popsomatic-b6pilot/results
mkdir -p results/refs/GRCm39 results/bam/GRCm39 results/qc/GRCm39
for f in genome.fa genome.fa.fai genome.dict annotation.gtf star_index \
         editing_sites.bed c2u_sites.bed repeats.bed ibd_b6.bed to_b6.paf.gz; do
  cp -al $P/refs/GRCm39/$f results/refs/GRCm39/
done
cp -al $P/bam/GRCm39/GSM*.bam $P/bam/GRCm39/GSM*.bam.bai results/bam/GRCm39/
cp -al $P/star $P/snpeff results/
cp -al $P/qc/GRCm39/*.markdup_metrics.txt results/qc/GRCm39/
```

Link only these. The territory files (`territory.bed`, `exclude.bed`,
`chunks/`) are left out on purpose, so that they are rebuilt from the current
code and config: under `--rerun-triggers mtime` a changed `exclude_bed` is not
noticed otherwise. Do not link `logs/`: rules write to their log in place, which
would change the pilot's copy. Snakemake deletes an old output before it
runs a rule, so a rerun here leaves the pilot's file alone.

Expected dry runs (Snakemake 9, `--rerun-triggers mtime`):

| Stage | Option | Jobs |
|-------|--------|------|
| Download | `--until fetch_sra` | 269 |
| Alignment | `--until mask_block_ends` | 1,076 (4 x 269; no `star_index`) |
| Calling | none | 15,669 (15,670 with the antibody-loci rule of PR 59), with no `fetch_sra` or `star_align` |

Every calling step reruns for the pilot libraries too: their panel of normals
and candidate sites now come from 104 mice instead of 36.

## Setup (once per run)

All paths below assume the group scratch space used so far.

```bash
cd /scratch/ucgd/lustre-labs/quinlan/$USER
```

### BXD clone

```bash
git clone https://github.com/alexis-catherine/popsomatic.git popsomatic-bxd
cd popsomatic-bxd
# reuse the GRCm39 reference, annotation and territory already built
# (hard links: no extra space, nothing is copied)
mkdir -p results/refs && cp -al ../popsomatic-alltissue/results/refs/GRCm39 results/refs/
cp ../popsomatic-alltissue/profiles/chpc/config.yaml profiles/chpc/config.yaml
```

Edit `profiles/chpc/config.yaml` in this clone:

- `tmpdir`: `.../popsomatic_tmp_bxd` (never share a tmpdir between runs).
- under `default-resources`, add `slurm_extra: "'--nice=1000'"` so that the
  GxDiet jobs go first when both runs wait for the same nodes.

Inputs (the MGP files are shared by every BXD/CC/DO run, so keep them once):

```bash
mkdir -p ../mgp resources
for f in snps indels; do
  for x in vcf.gz vcf.gz.csi; do
    curl -fL -o ../mgp/mgp_REL2021_$f.$x \
      https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels/mgp_REL2021_$f.$x
  done
done
curl -fL -o resources/BXD.geno https://genenetwork.org/api/v_pre1/genotypes/BXD.geno
curl -fL -o resources/mm10ToMm39.over.chain.gz \
  https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz
python scripts/bxd_sheets.py /tmp/s.tsv /tmp/u.tsv --geno resources/BXD.geno   # optional: checks line names
cat > config/local_bxd.yaml <<EOF
genotypes:
  founder_vcf: $(cd ../mgp && pwd)/mgp_REL2021_snps.vcf.gz
  founder_indel_vcf: $(cd ../mgp && pwd)/mgp_REL2021_indels.vcf.gz
EOF
```

### Starting the stages

```bash
mkdir -p logs/driver
BXD="--configfile config/config.yaml config/bxd_all.yaml config/local_bxd.yaml"
snakemake --profile profiles/chpc $BXD --until fetch_sra -n | tail -5      # dry run
dl=$(sbatch --parsable -J psm-bxd-dl scripts/chpc/run_driver.sh $BXD \
       --until fetch_sra --rerun-triggers mtime --resources sra_downloads=4)
snakemake --profile profiles/chpc $BXD --until mask_block_ends -n | tail -25 # dry run
sbatch -J psm-bxd-align --dependency=afterok:$dl scripts/chpc/run_driver.sh $BXD \
       --until mask_block_ends --rerun-triggers mtime --resources sra_downloads=4 pseudo_index=6
```

For the GxDiet all-tissue run (after stopping its tmux Snakemake with one
Ctrl-c and pulling main):

```bash
ALL="--configfile config/config.yaml config/gxdiet_all.yaml config/local_all.yaml"
snakemake --profile profiles/chpc $ALL --rerun-triggers mtime -n | tail -40
sbatch -J psm-alltissue scripts/chpc/run_driver.sh $ALL --rerun-triggers mtime --resources sra_downloads=8
```

A run that needs more than 14 days: queue the same command again with
`--dependency=afterany:<jobid>`. It picks up where the first one stopped
(the driver stops Snakemake 15 minutes before its time limit).

## Checking in

```bash
squeue -u $USER -o '%.10i %.14j %.8T %.12M %R' | head -30      # drivers are psm-*
for d in popsomatic-alltissue popsomatic-bxd; do
  echo "== $d"; tail -3 /scratch/ucgd/lustre-labs/quinlan/$USER/$d/logs/driver/*.out
  tail -2 $(ls /scratch/ucgd/lustre-labs/quinlan/$USER/$d/.snakemake/log/*.log | tail -1)
done
```

- The last Snakemake log line has "N of M steps (x%) done": progress.
- `Snakemake looks hung; stopping it and starting again` in the driver log:
  the watchdog did its job; nothing to do.
- `giving up after 3 starts`: jobs fail for a real reason. Find them with
  `grep -B2 -A8 "Error in rule" $(ls .snakemake/log/*.log | tail -1) | less`
  and the rule's log under `logs/`.
- `requeued by SLURM ... after a node failure` in the driver log: the node
  under the driver died; SLURM restarted the driver (same job ID), which
  cancelled the dead run's orphaned rule jobs, unlocked and carried on.
  Nothing to do.
- A driver no longer in `squeue` but its run not done: `sacct -j <jobid>
  --format=JobID,JobName,State,Elapsed,ExitCode`, then resubmit the same
  sbatch line with `--export=ALL,PSM_UNLOCK=1` added if the directory is
  locked and no other Snakemake runs there: the driver then cancels the dead
  run's leftover rule jobs (same working directory) and unlocks first.
- Disk: `lfs quota -g $(id -gn) /scratch/ucgd/lustre-labs` (group quota is not
  enforced, so `df` is misleading) and `du -sh results/bam` in each clone.
