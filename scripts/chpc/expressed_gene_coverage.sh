#!/usr/bin/env bash
#SBATCH --job-name=expr-genes
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --output=%x-%j.out
#
# Coverage of always-expressed genes in a finished inbred run (see
# scripts/expressed_gene_coverage.py). Reads the run, writes only to OUT,
# never calls Snakemake.
#
#   sbatch expressed_gene_coverage.sh RUN_DIR EXCLUDE_TSV OUT_DIR
#
# expressed_gene_coverage.py must be in the directory sbatch is called from.
set -euo pipefail
run=$1; excl=$2; out=$3
py=""; st=""
for p in "$run"/.snakemake/conda/*/bin "$run"/../popsomatic*/.snakemake/conda/*/bin; do
    if [ -z "$py" ] && [ -x "$p/python" ] && "$p/python" -c 'import numpy' 2> /dev/null; then py=$p/python; fi
    if [ -z "$st" ] && [ -x "$p/samtools" ] && "$p/samtools" --version > /dev/null 2>&1; then st=$p; fi
done
if [ -z "$py" ] || [ -z "$st" ]; then echo "need python+numpy and samtools under $run/.snakemake/conda"; exit 1; fi
echo "python: $py"; echo "samtools: $st/samtools"
export PATH="$st:$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# one samtools, cut and parser per worker: two cores each
"$py" -u "$SLURM_SUBMIT_DIR/expressed_gene_coverage.py" --run "$run" --exclude "$excl" --out "$out" \
    --threads $(( ${SLURM_CPUS_PER_TASK:-8} / 2 )) 2>&1
tar -czf "$out.tar.gz" -C "$(dirname "$out")" "$(basename "$out")"
echo "done: $out.tar.gz"
