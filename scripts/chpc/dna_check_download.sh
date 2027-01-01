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
#
# EBI refused every connection for a while on Jan 1 2027, and curl's own
# --retry does not cover that. So each request is tried up to DNACHK_TRIES
# times (default 20), waiting 1, 2, 4 ... and then 30 minutes in between
# (about 8 hours in all), and a broken transfer goes on from where it stopped.
# A missing file (an HTTP error such as 404) gives up after 3 tries. To see at
# once whether a node can reach EBI:
#   sbatch --array=1 --export=ALL,DNACHK_TRIES=1 scripts/chpc/dna_check_download.sh rna
set -euo pipefail
tries=${DNACHK_TRIES:-20}
unit=${DNACHK_WAIT:-60}          # seconds before the first retry

# fetch URL ARGS...: curl with retries; messages go to stderr
fetch() {
    local url=$1 i=1 rc wait=$unit
    shift
    while :; do
        rc=0
        curl -fsSL --connect-timeout 30 --speed-limit 1000 --speed-time 300 "$@" "$url" || rc=$?
        [ "$rc" -ne 0 ] || return 0
        echo "$(date '+%F %T') $(hostname -s): curl error $rc, try $i of $tries: $url" >&2
        if [ "$i" -ge "$tries" ] || { [ "$rc" -eq 22 ] && [ "$i" -ge 3 ]; }; then return "$rc"; fi
        sleep "$wait"
        i=$((i + 1)); wait=$((wait * 2)); [ "$wait" -le $((unit * 30)) ] || wait=$((unit * 30))
    done
}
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
        bytes=$(fetch "$url" -I | tr -d '\r' | awk 'tolower($1) == "content-length:" {v = $2} END {print v}')
        [ -n "$bytes" ] || { echo "no size from the server for $url"; exit 1; }
    fi
    have=$(stat -c %s "$path.part" 2> /dev/null || echo 0)
    if [ "$have" -gt "$bytes" ]; then rm "$path.part"; have=0; fi
    if [ "$have" -lt "$bytes" ]; then
        fetch "$url" -C - -o "$path.part"
    fi
    have=$(stat -c %s "$path.part")
    [ "$have" = "$bytes" ] || { echo "SIZE $path: $have, expected $bytes"; exit 1; }
    gzip -t "$path.part"
    mv "$path.part" "$path"
    echo "ok $path $bytes"
done < config/downloads_b6_dna_check.tsv
[ "$n" -gt 0 ] || { echo "nothing listed for $kind $s"; exit 1; }
echo "done: $kind $s, $n files"
