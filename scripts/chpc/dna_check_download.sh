#!/usr/bin/env bash
#SBATCH --job-name=dnachk-dl
#SBATCH --account=dtn
#SBATCH --partition=redwood-dtn
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --output=logs/dna_check/%x-%A_%a.out
#
# Makes one library's FASTQs (one array task = one line of the sample sheet).
# Each run's .sra file comes from the public copy of SRA on Amazon, is checked
# against its checksum there, and is turned into FASTQ. Run from the root of
# the clone:
#   sbatch --array=1-18%4 scripts/chpc/dna_check_download.sh rna
#   sbatch --array=1-18%2 scripts/chpc/dna_check_download.sh dna
#
# Safe to resubmit: runs with both FASTQs are skipped. A cut-off transfer goes
# on from where it stopped; if the whole file then fails its checksum it is
# deleted and fetched afresh, up to 3 times. A run that fails does not stop the
# others: the task carries on, lists the failed runs and exits 1.
#
# Why not EBI: on Jan 1 2027 its server refused or cut off most connections,
# and files of the right size failed gzip -t.
#
# Needs fasterq-dump and pigz: taken from PATH, or else from the environment
# the pipeline made for fetch_sra in a popsomatic* clone next to this one.
set -euo pipefail
tries=${DNACHK_TRIES:-20}
unit=${DNACHK_WAIT:-60}          # seconds before the first retry; doubles, up to 30 times this
threads=${SLURM_CPUS_PER_TASK:-6}

if ! command -v fasterq-dump > /dev/null || ! command -v pigz > /dev/null; then
    for d in .snakemake/conda/*/bin ../popsomatic*/.snakemake/conda/*/bin; do
        if [ -x "$d/fasterq-dump" ] && [ -x "$d/pigz" ]; then PATH=$(cd "$d" && pwd):$PATH; break; fi
    done
fi
for t in fasterq-dump pigz python3 curl; do
    command -v "$t" > /dev/null || { echo "$t not found"; exit 1; }
done

# fetch URL FILE: download, resuming FILE, with retries
fetch() {
    local i=1 rc wait=$unit
    while :; do
        rc=0
        curl -fsSL --connect-timeout 30 --speed-limit 1000 --speed-time 300 -C - -o "$2" "$1" || rc=$?
        [ "$rc" -ne 0 ] || return 0
        echo "$(date '+%F %T') $(hostname -s): curl error $rc, try $i of $tries: $1"
        if [ "$i" -ge "$tries" ] || { [ "$rc" -eq 22 ] && [ "$i" -ge 3 ]; }; then return 1; fi
        sleep "$wait"
        i=$((i + 1)); wait=$((wait * 2)); [ "$wait" -le $((unit * 30)) ] || wait=$((unit * 30))
    done
}

# Amazon's checksum of a file uploaded in 8 MiB parts
etag() {
    python3 -c '
import hashlib, sys
d = []
with open(sys.argv[1], "rb") as f:
    for b in iter(lambda: f.read(8 << 20), b""):
        d.append(hashlib.md5(b).digest())
print("%s-%d" % (hashlib.md5(b"".join(d)).hexdigest(), len(d)))' "$1"
}

# get_sra URL FILE BYTES ETAG: FILE is complete and verified on success
get_sra() {
    local k have
    for k in 1 2 3; do
        have=$(stat -c %s "$2" 2> /dev/null || echo 0)
        if [ "$have" -gt "$3" ]; then rm "$2"; have=0; fi
        if [ "$have" -lt "$3" ]; then fetch "$1" "$2" || return 1; fi
        if [ "$(etag "$2")" = "$4" ]; then return 0; fi
        echo "CHECKSUM $2 is wrong (attempt $k of 3); deleted"
        rm "$2"
    done
    return 1
}

# one_run RUN FQ1 FQ2 URL BYTES ETAG
one_run() {
    local run=$1 fq1=$2 fq2=$3 dir sra tmp
    dir=$(dirname "$fq1"); sra=$dir/$run.sra.part; tmp=$dir/tmp_$run
    mkdir -p "$dir"
    get_sra "$4" "$sra" "$5" "$6" || return 1
    rm -rf "$tmp" && mkdir -p "$tmp/$run" || return 1
    ln "$sra" "$tmp/$run/$run.sra" || return 1
    fasterq-dump --split-3 -e "$threads" -t "$tmp" -O "$tmp" "$tmp/$run" || return 1
    if [ ! -s "$tmp/${run}_1.fastq" ] || [ ! -s "$tmp/${run}_2.fastq" ]; then echo "$run: not paired"; return 1; fi
    pigz -p "$threads" "$tmp/${run}_1.fastq" "$tmp/${run}_2.fastq" || return 1
    # both mates are always replaced together
    mv "$tmp/${run}_1.fastq.gz" "$fq1" && mv "$tmp/${run}_2.fastq.gz" "$fq2" || return 1
    rm -rf "$tmp" "$sra"
}

kind=$1
s=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" config/samples_b6_dna_check.tsv | cut -f1)
[ -n "$s" ] || { echo "no sample on line $SLURM_ARRAY_TASK_ID"; exit 1; }
n=0
bad=()
while IFS=$'\t' read -r k sample run fq1 fq2 url bytes sum <&3; do
    [ "$k" = "$kind" ] && [ "$sample" = "$s" ] || continue
    n=$((n + 1))
    if [ -s "$fq1" ] && [ -s "$fq2" ]; then echo "have $run"; continue; fi
    if one_run "$run" "$fq1" "$fq2" "$url" "$bytes" "$sum"; then echo "ok $run"; else echo "FAILED $run"; bad+=("$run"); fi
done 3< config/downloads_b6_dna_check.tsv
[ "$n" -gt 0 ] || { echo "nothing listed for $kind $s"; exit 1; }
if [ "${#bad[@]}" -gt 0 ]; then echo "failed: $kind $s, ${#bad[@]} of $n runs: ${bad[*]}"; exit 1; fi
echo "done: $kind $s, $n runs"
