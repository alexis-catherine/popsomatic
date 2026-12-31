#!/usr/bin/env bash
#SBATCH --job-name=b6-checks
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x-%j.out
#
# Contamination, RNA damage, sample sex and panel-of-normals checks for the B6
# aging pilot (see scripts/b6_aging_checks.py). Reads the run, writes only to
# OUT, never calls Snakemake.
#
#   sbatch b6_aging_checks.sh RUN_DIR MGP_SNPS_VCF OUT_DIR
#
# b6_aging_checks.py and contamination_check.py must be in the directory
# sbatch is called from.
set -euo pipefail
run=$1; vcf=$2; out=$3
py=""
for p in "$run"/.snakemake/conda/*/bin/python "$run"/../popsomatic*/.snakemake/conda/*/bin/python; do
    if [ -x "$p" ] && "$p" -c 'import pysam, numpy' 2> /dev/null; then py=$p; break; fi
done
if [ -z "$py" ]; then echo "no environment with pysam and numpy under $run/.snakemake/conda"; exit 1; fi
echo "python: $py"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
go() { "$py" -u "$SLURM_SUBMIT_DIR/b6_aging_checks.py" --results "$run/results" \
    --samples "$run/config/samples_b6_aging_pilot.tsv" --vcf "$vcf" --out "$out" --part "$1" --threads "$2"; }
go recurrence 1 & rec=$!
go libraries 14
wait "$rec"
tar -czf "$out.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"
echo "done: $out.tar.gz"
