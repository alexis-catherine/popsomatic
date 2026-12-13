#!/usr/bin/env bash
# Build a BED6 of known A-to-I editing sites on the anchor reference.
#   $1 source (URL or path; empty = no known sites)
#   $2 format: rediportal_mm10 (tab table, col1 chrom, col2 1-based pos,
#      col5 strand if present) or bed (already on the anchor reference)
#   $3 chain (mm10 -> anchor) used for rediportal_mm10
#   $4 strip_chr: true to drop the UCSC 'chr' prefix (Ensembl naming)
#   $5 output BED
set -euo pipefail
src="$1"; fmt="$2"; chain="$3"; strip="$4"; out="$5"
mkdir -p "$(dirname "$out")"
if [ -z "$src" ]; then
    echo "No editing source configured; writing an empty BED."
    : > "$out"; exit 0
fi
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
bash "$(dirname "$0")/fetch_resource.sh" "$src" "$work/src.txt"
case "$fmt" in
  bed)
    grep -v -E '^(#|track|browser)' "$work/src.txt" | cut -f1-3 | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"edit",0,"."}' > "$work/anchor.bed"
    ;;
  rediportal_mm10)
    # header line starts with "Region"; strand column is 5 when present.
    awk 'BEGIN{OFS="\t"} NR==1 && $1=="Region"{next} $2 ~ /^[0-9]+$/ {
            s = ($5=="+" || $5=="-") ? $5 : ".";
            print $1, $2-1, $2, "edit", 0, s }' "$work/src.txt" > "$work/mm10.bed"
    bash "$(dirname "$0")/fetch_resource.sh" "$chain" "$work/chain"
    CrossMap bed "$work/chain" "$work/mm10.bed" "$work/anchor.bed"
    ;;
  *) echo "unknown editing format $fmt" >&2; exit 1 ;;
esac
if [ "$strip" = "true" ]; then
    sed -i 's/^chr//; s/^M\t/MT\t/' "$work/anchor.bed"
fi
sort -k1,1 -k2,2n -u "$work/anchor.bed" > "$out"
echo "editing sites: $(wc -l < "$out")"
