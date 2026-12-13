#!/usr/bin/env bash
# Build a SnpEff database for one popsomatic reference from its own FASTA and
# GTF (the files the samples were aligned to), so annotations are in the same
# coordinates as the calls. Usage:
#   snpeff_build.sh <ref> <genome.fa> <annotation.gtf> <outdir> <mem_mb>
set -euo pipefail
ref=$1; fa=$(readlink -f "$2"); gtf=$(readlink -f "$3"); out=$4; mem=$5
mkdir -p "$out/data/genomes" "$out/data/$ref"
out=$(readlink -f "$out")
if [ ! -s "$gtf" ] || ! grep -q -P '\tCDS\t' "$gtf"; then
    # annotation.method none (or no coding genes): nothing to build; the
    # annotate step reports the calls without effects.
    echo "no CDS in $gtf; SnpEff database skipped" > "$out/NO_ANNOTATION"
    exit 0
fi
ln -sf "$fa" "$out/data/genomes/$ref.fa"
ln -sf "$gtf" "$out/data/$ref/genes.gtf"
cat > "$out/snpEff.config" <<CFG
data.dir = $out/data/
$ref.genome : $ref
# No codon table lines: MT is never called (contigs_regex), and table names
# are only defined in the stock snpEff.config.
CFG
snpEff -Xmx$((mem * 9 / 10))m build -gtf22 -noCheckCds -noCheckProtein \
    -c "$out/snpEff.config" -v "$ref"
test -s "$out/data/$ref/snpEffectPredictor.bin"
