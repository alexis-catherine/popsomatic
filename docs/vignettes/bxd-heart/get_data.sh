#!/usr/bin/env bash
# Download the BXD heart vignette data into the current project folder:
#   data/<SRR>_{1,2}.fastq.gz   first 4 M read pairs of each of the 18 runs
#   data/BXD.geno               GeneNetwork BXD genotypes (mm10 positions)
#   data/mm10ToMm39.over.chain.gz   UCSC chain to lift them to GRCm39
#   mgp/{snps,indels}.chr19.vcf.gz   MGP REL-2112 chr19 subsets (DBA/2J is enough)
# Needs sra-tools (fastq-dump), bcftools, tabix, curl and pigz, e.g.
#   conda create -n psm-data -c conda-forge -c bioconda sra-tools bcftools htslib pigz curl
set -euo pipefail
N=${N_SPOTS:-4000000}
mkdir -p data mgp
for srr in $(awk -F'\t' 'NR>1 {print $2}' config/units.tsv); do
    [ -s data/${srr}_2.fastq.gz ] && continue
    echo "== $srr"
    fastq-dump -X "$N" --split-files --outdir data "$srr"
    pigz -f data/${srr}_1.fastq data/${srr}_2.fastq
done
[ -s data/BXD.geno ] || curl -fsSL -o data/BXD.geno https://genenetwork.org/api/v_pre1/genotypes/BXD.geno
[ -s data/mm10ToMm39.over.chain.gz ] || curl -fsSL -o data/mm10ToMm39.over.chain.gz \
    https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz
MGP=https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-2112-v8-SNPs_Indels
for t in snps indels; do
    [ -s mgp/$t.chr19.vcf.gz ] && continue
    bcftools view -r 19 -s DBA_2J -Oz -o mgp/$t.chr19.vcf.gz $MGP/mgp_REL2021_$t.vcf.gz
    tabix -p vcf mgp/$t.chr19.vcf.gz
done
echo "done: $(ls data/*_1.fastq.gz | wc -l) libraries"
