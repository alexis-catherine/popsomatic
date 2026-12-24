#!/usr/bin/env bash
#SBATCH --job-name=contam-check
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x-%j.out
#
# Contamination and RNA-damage score for every inbred library of a finished
# run (see scripts/contamination_check.py). Reads the run, writes only to OUT,
# never calls Snakemake, so it can run next to a driver.
#
#   sbatch contamination_check.sh RUN_DIR MGP_SNPS_VCF OUT_DIR [PILOT_RESULTS]
#
# contamination_check.py must be in the directory sbatch is called from.
set -euo pipefail
run=$1; vcf=$2; out=$3; pilot=${4:-}
# The workflow's own python environment (pysam + numpy + minimap2), already
# built by Snakemake; popsomatic clones may share one conda-prefix.
py=""
for p in "$run"/.snakemake/conda/*/bin/python "$run"/../popsomatic*/.snakemake/conda/*/bin/python; do
    if [ -x "$(dirname "$p")/minimap2" ] && "$p" -c 'import pysam, numpy' 2> /dev/null; then py=$p; break; fi
done
if [ -z "$py" ]; then echo "no environment with pysam, numpy and minimap2 under $run/.snakemake/conda"; exit 1; fi
echo "python: $py"
export PATH="$(dirname "$py"):$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
"$py" -u "$SLURM_SUBMIT_DIR/contamination_check.py" --results "$run/results" --vcf "$vcf" --out "$out" \
    --pilot "$pilot" --threads "${SLURM_CPUS_PER_TASK:-4}" 2>&1
tar -czf "$out.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"
echo "done: $out.tar.gz"
