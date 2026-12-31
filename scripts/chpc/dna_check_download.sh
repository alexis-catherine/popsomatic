#!/usr/bin/env bash
#SBATCH --job-name=dnachk-dl
#SBATCH --account=dtn
#SBATCH --partition=redwood-dtn
#SBATCH --time=2-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=logs/dna_check/%x-%A_%a.out
#
# Downloads one library's FASTQs (one array task = one line of the sample
# sheet) from ENA. Can be resubmitted: finished files are skipped and partial
# ones resumed. Run from the root of the clone:
#   sbatch --array=1-18%4 scripts/chpc/dna_check_download.sh rna|dna
#
# DNA files must match the size ENA lists; RNA files, whose size is not in the
# sheet, must match the size the server gives. Every file is then read through
# once with gzip -t.
set -euo pipefail
kind=$1
s=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" config/samples_b6_dna_check.tsv | cut -f1)
[ -n "$s" ] || { echo "no sample on line $SLURM_ARRAY_TASK_ID"; exit 1; }
n=0
while IFS=$'\t' read -r k sample path url bytes; do
    [ "$k" = "$kind" ] && [ "$sample" = "$s" ] || continue
    n=$((n + 1))
    if [ -s "$path" ]; then echo "have $path"; continue; fi
    mkdir -p "$(dirname "$path")"
    if [ -z "$bytes" ]; then
        bytes=$(curl -fsSIL --retry 5 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {v = $2} END {print v}')
        [ -n "$bytes" ] || { echo "no size from the server for $url"; exit 1; }
    fi
    have=$(stat -c %s "$path.part" 2> /dev/null || echo 0)
    if [ "$have" -gt "$bytes" ]; then rm "$path.part"; have=0; fi
    if [ "$have" -lt "$bytes" ]; then
        curl -fsSL --retry 10 --retry-delay 30 -C - -o "$path.part" "$url"
    fi
    have=$(stat -c %s "$path.part")
    [ "$have" = "$bytes" ] || { echo "SIZE $path: $have, expected $bytes"; exit 1; }
    gzip -t "$path.part"
    mv "$path.part" "$path"
    echo "ok $path $bytes"
done < config/downloads_b6_dna_check.tsv
[ "$n" -gt 0 ] || { echo "nothing listed for $kind $s"; exit 1; }
echo "done: $kind $s, $n files"
