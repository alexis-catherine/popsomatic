#!/usr/bin/env bash
#SBATCH --job-name=dnachk-m2
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/dna_check/%x-%A_%a.out
#
# DNA mutations of each tumour (the truth for recall): Mutect2 on the tumour's
# DNA with the DNA of the same mouse's non-tumour liver as the normal, only at
# bases where the tumour's RNA was callable. Needs the finished popsomatic run
# and the CRAMs; gatk and bcftools in PATH. Tumours are lines 13-18:
#   sbatch --array=13-18 scripts/chpc/dna_check_mutect2.sh
set -euo pipefail
sheet=config/samples_b6_dna_check.tsv
fa=results/refs/GRCm39/genome.fa
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$sheet")
s=$(cut -f1 <<< "$line"); animal=$(cut -f2 <<< "$line"); tissue=$(cut -f5 <<< "$line")
[ "$tissue" = tumour ] || { echo "$s is not a tumour"; exit 1; }
n=$(awk -F'\t' -v a="$animal" '$2 == a && $5 == "liver" {print $1}' "$sheet")
[ -n "$n" ] || { echo "no liver for $animal"; exit 1; }
mkdir -p dna/calls
gatk --java-options -Xmx12g Mutect2 -R "$fa" -I "dna/$s.cram" -I "dna/$n.cram" -normal "${n}_dna" \
    -L "results/callable/GRCm39/$s.bed" --interval-padding 100 --native-pair-hmm-threads 4 \
    -O "dna/calls/$s.raw.vcf.gz"
gatk FilterMutectCalls -R "$fa" -V "dna/calls/$s.raw.vcf.gz" -O "dna/calls/$s.filtered.vcf.gz"
bcftools norm -m- "dna/calls/$s.filtered.vcf.gz" | bcftools view -f PASS -v snps \
    | bcftools query -s "${s}_dna" -f '%CHROM\t%POS\t%REF\t%ALT[\t%AF]\n' > "dna/calls/$s.tsv.part"
mv "dna/calls/$s.tsv.part" "dna/calls/$s.tsv"
echo "done: $(wc -l < "dna/calls/$s.tsv") DNA mutations"
