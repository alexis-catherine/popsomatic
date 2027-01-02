#!/usr/bin/env bash
#SBATCH --job-name=dnachk-bwa
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=60G
#SBATCH --output=logs/dna_check/%x-%A_%a.out
#
# Aligns one library's DNA to the genome the RNA calls are on, marks
# duplicates and writes dna/<sample>.cram. One array task = one line of the
# sample sheet. Run from the root of the clone, with bwa and samtools in PATH:
#   sbatch --array=1-18%6 scripts/chpc/dna_check_align.sh
# The BWA index must exist: bwa index -p dna/index/genome results/refs/GRCm39/genome.fa
# CRAM 3.0, because GATK cannot read the 3.1 that new samtools writes.
# FASTQs are left in place; delete them once the CRAM has been checked.
set -euo pipefail
fa=results/refs/GRCm39/genome.fa
s=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" config/samples_b6_dna_check.tsv | cut -f1)
[ -n "$s" ] || { echo "no sample on line $SLURM_ARRAY_TASK_ID"; exit 1; }
if [ -s "dna/$s.cram.crai" ]; then echo "have dna/$s.cram"; exit 0; fi
tmp=dna/tmp/$s
rm -rf "$tmp"
mkdir -p "$tmp"
bams=()
while IFS=$'\t' read -r sample _ _ _ run fq1 fq2; do
    [ "$sample" = "$s" ] || continue
    [ -s "$fq1" ] && [ -s "$fq2" ] || { echo "missing $fq1 or $fq2"; exit 1; }
    bwa mem -t 14 -K 100000000 -Y -R "@RG\tID:$run\tSM:${s}_dna\tLB:$s\tPL:ILLUMINA" dna/index/genome "$fq1" "$fq2" \
        | samtools fixmate -u -m - - \
        | samtools sort -@ 4 -m 2G -T "$tmp/$run.sort" -o "$tmp/$run.bam" -
    bams+=("$tmp/$run.bam")
done < config/dna_b6_dna_check.tsv
[ "${#bams[@]}" -gt 0 ] || { echo "no DNA runs for $s"; exit 1; }
samtools merge -u -@ 4 - "${bams[@]}" \
    | samtools markdup -@ 8 -T "$tmp/markdup" -f "dna/$s.markdup.txt" --reference "$fa" -O cram,version=3.0 - "$tmp/$s.cram"
samtools quickcheck "$tmp/$s.cram"
samtools index -@ 8 "$tmp/$s.cram" "$tmp/$s.cram.crai"
mv "$tmp/$s.cram" "dna/$s.cram"
mv "$tmp/$s.cram.crai" "dna/$s.cram.crai"
rm -rf "$tmp"
echo "done: dna/$s.cram"
