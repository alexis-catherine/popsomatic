#!/usr/bin/env bash
#SBATCH --job-name=psm-driver
#SBATCH --account=quinlan-rw
#SBATCH --partition=quinlan-rw
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/driver/%x-%j.out
#SBATCH --signal=B:TERM@900
#SBATCH --requeue
#SBATCH --open-mode=append
#
# Run the Snakemake driver itself as a SLURM job, so that a login-node reboot
# or a dropped tmux session cannot stop a long run. Snakemake still submits
# every rule as its own SLURM job through profiles/chpc; this job only holds
# the small controlling process (2 cores, 16 GB) for up to 14 days.
#
# Submit from the root of the run's clone (that directory is the workflow
# directory, and the job's log goes to logs/driver/ there):
#
#   mkdir -p logs/driver
#   sbatch -J psm-bxd-dl scripts/chpc/run_driver.sh \
#       --configfile config/config.yaml config/bxd_all.yaml config/local_bxd.yaml \
#       --until fetch_sra --rerun-triggers mtime --resources sra_downloads=4
#
# Everything after the script name is passed to `snakemake --profile
# profiles/chpc`. Chain runs with SLURM dependencies, e.g. a second stage
# that starts only if the first one finished cleanly:
#
#   sbatch -J psm-bxd-align --dependency=afterok:<jobid> scripts/chpc/run_driver.sh ...
#
# Watchdog. Snakemake on the login node has twice stopped making progress
# with nothing left in the queue (Dec 2026). Every PSM_CHECK_MIN minutes
# this script looks for that state: no SLURM job of this run directory
# queued or running, no local child process, and no new line in Snakemake's
# log for PSM_IDLE_HOURS. Seen twice in a row, it stops Snakemake and starts
# it again (Snakemake resumes from the files already made). A run that ends
# with failed jobs is also started again, up to PSM_MAX_ATTEMPTS in all.
#
# Node failure. If the node under the driver dies (NODE_FAIL, Dec 2026),
# nothing can stop Snakemake cleanly: its lock stays, and rule jobs it had
# submitted keep running or pending with no one to record them. With
# --requeue SLURM starts this script again under the same job ID; it then
# sees SLURM_RESTART_COUNT > 0, cancels those orphaned rule jobs (Snakemake
# would redo them anyway, as their outputs were never marked complete),
# waits for them to leave the queue, unlocks and carries on. The log is
# appended to (--open-mode=append), so both attempts are in one file.
# PSM_UNLOCK=1 does the same cleanup for a driver resubmitted by hand.
#
# Settings (environment variables; pass with sbatch --export=ALL,NAME=value):
#   PSM_CONDA_ENV     conda environment with snakemake (default: popsomatic)
#   PSM_CONDA_SH      conda.sh to source (default: $HOME/miniforge3/etc/profile.d/conda.sh)
#   PSM_PROFILE       profile directory (default: profiles/chpc)
#   PSM_MAX_ATTEMPTS  Snakemake starts in all, counting the first (default: 3)
#   PSM_IDLE_HOURS    log silence that counts as a hang (default: 2)
#   PSM_CHECK_MIN     minutes between checks (default: 10)
#   PSM_UNLOCK        1 = the previous driver of this directory is dead: cancel
#                     its orphaned rule jobs and unlock before the first start
#                     (automatic when SLURM requeues this job)
set -uo pipefail

CONDA_ENV=${PSM_CONDA_ENV:-popsomatic}
CONDA_SH=${PSM_CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
PROFILE=${PSM_PROFILE:-profiles/chpc}
MAX_ATTEMPTS=${PSM_MAX_ATTEMPTS:-3}
IDLE_SEC=$(awk -v h="${PSM_IDLE_HOURS:-2}" 'BEGIN{print int(h*3600)}')
CHECK_SEC=$(awk -v m="${PSM_CHECK_MIN:-10}" 'BEGIN{print int(m*60)}')
MY_JOB=${SLURM_JOB_ID:-none}
RUN_DIR=$(pwd -P)

say() { echo "[driver $(date '+%F %T')] $*"; }

if [ ! -f workflow/Snakefile ]; then
    say "no workflow/Snakefile in $RUN_DIR: submit from the root of the clone"; exit 2
fi
# shellcheck disable=SC1090
if ! { source "$CONDA_SH" && conda activate "$CONDA_ENV"; }; then
    say "cannot activate conda env $CONDA_ENV"; exit 2
fi
say "run dir $RUN_DIR, job $MY_JOB on $(hostname), snakemake $(snakemake --version)"
say "args: $*"

# Jobs of this run: same working directory (the SLURM plugin submits with
# -D <workdir>), excluding this driver job itself.
# Prints -1 if squeue fails, so a scheduler hiccup never looks like a hang.
run_jobs() {
    local q
    q=$(squeue -u "${USER:-$(id -un)}" -h -o '%i|%Z' 2>/dev/null) || { echo -1; return; }
    printf '%s\n' "$q" | awk -F'|' -v d="$RUN_DIR" -v me="$MY_JOB" '$2==d && $1!=me' | wc -l
}

newest_log() { ls -1 .snakemake/log/*.snakemake.log 2>/dev/null | tail -1; }

SMK_PID=""
stop_snakemake() {
    # SIGINT is Snakemake's clean stop: it cancels its running SLURM jobs
    # and releases the directory lock.
    [ -n "$SMK_PID" ] || return
    kill -INT "$SMK_PID" 2>/dev/null
    for _ in $(seq 1 60); do kill -0 "$SMK_PID" 2>/dev/null || return; sleep 5; done
    say "Snakemake did not stop within 5 min of SIGINT; sending SIGTERM"
    kill -TERM "$SMK_PID" 2>/dev/null; sleep 30
    kill -KILL "$SMK_PID" 2>/dev/null
}
# The time limit (or scancel) sends TERM to this script 15 min early
# (--signal=B:TERM@900): stop Snakemake cleanly before SLURM kills the job.
on_term() { say "driver job is being stopped; stopping Snakemake"; stop_snakemake; exit 143; }
trap on_term TERM INT

# All queued/running jobs of this directory except this one, as "id|name|state".
dir_jobs() {
    squeue -u "${USER:-$(id -un)}" -h -o '%i|%j|%T|%Z' 2>/dev/null \
        | awk -F'|' -v d="$RUN_DIR" -v me="$MY_JOB" '$4==d && $1!=me {print $1"|"$2"|"$3}'
}

recover() {
    # Another driver (psm-*) in this directory is alive: it owns the lock.
    local others orphans
    others=$(dir_jobs | awk -F'|' '$2 ~ /^psm-/')
    if [ -n "$others" ]; then
        say "another driver job is running in this directory ($others); not unlocking"; exit 2
    fi
    orphans=$(dir_jobs | cut -d'|' -f1)
    if [ -n "$orphans" ]; then
        say "cancelling $(echo "$orphans" | wc -l) orphaned rule job(s) of the dead driver: $(echo $orphans)"
        # shellcheck disable=SC2086
        scancel $orphans
        for _ in $(seq 1 90); do [ -z "$(dir_jobs)" ] && break; sleep 10; done
        [ -z "$(dir_jobs)" ] || say "warning: some jobs of this directory are still in the queue"
    fi
    say "unlocking"; snakemake --profile "$PROFILE" "$@" --unlock
}

if [ "${SLURM_RESTART_COUNT:-0}" -gt 0 ]; then
    say "requeued by SLURM (restart ${SLURM_RESTART_COUNT}), e.g. after a node failure"; recover "$@"
elif [ "${PSM_UNLOCK:-0}" = 1 ]; then
    say "PSM_UNLOCK=1: previous driver treated as dead"; recover "$@"
elif [ -n "$(ls -A .snakemake/locks 2>/dev/null)" ]; then
    say "this directory is locked: another Snakemake is running here, or one was killed."
    say "Stop the other one first; if none is running, resubmit with --export=ALL,PSM_UNLOCK=1"
    exit 2
fi


attempt=0
rc=1
while [ "$attempt" -lt "$MAX_ATTEMPTS" ]; do
    attempt=$((attempt + 1))
    say "Snakemake start $attempt of $MAX_ATTEMPTS"
    # The SLURM plugin also clears SLURM_* when it runs inside a job; doing it
    # here keeps this job's settings (cpus, mem) out of every rule's sbatch.
    ( for v in ${!SLURM_@}; do unset "$v"; done
      # A non-interactive shell starts background jobs with SIGINT ignored,
      # and Python then never turns SIGINT into Snakemake's clean stop:
      # reset it to the default before exec'ing Snakemake.
      exec python -c 'import os, signal, sys
signal.signal(signal.SIGINT, signal.SIG_DFL)
os.execvp(sys.argv[1], sys.argv[1:])' snakemake --profile "$PROFILE" "$@" ) &
    SMK_PID=$!
    hung=0 idle_checks=0
    while kill -0 "$SMK_PID" 2>/dev/null; do
        sleep "$CHECK_SEC" & wait $!
        kill -0 "$SMK_PID" 2>/dev/null || break
        log=$(newest_log)
        age=$(( $(date +%s) - $(stat -c %Y "${log:-/dev/null}" 2>/dev/null || date +%s) ))
        nq=$(run_jobs)
        nchild=$(pgrep -P "$SMK_PID" | wc -l)
        if [ "$nq" -eq 0 ] && [ "$nchild" -eq 0 ] && [ "$age" -ge "$IDLE_SEC" ]; then
            idle_checks=$((idle_checks + 1))
            say "no queued jobs, no local jobs, log silent for $((age / 60)) min (check $idle_checks of 2)"
            if [ "$idle_checks" -ge 2 ]; then hung=1; break; fi
        else
            idle_checks=0
        fi
    done
    if [ "$hung" = 1 ]; then
        say "Snakemake looks hung; stopping it and starting again"
        stop_snakemake
        wait "$SMK_PID" 2>/dev/null
        snakemake --profile "$PROFILE" "$@" --unlock >/dev/null 2>&1
        continue
    fi
    wait "$SMK_PID"; rc=$?
    SMK_PID=""
    if [ "$rc" -eq 0 ]; then
        say "Snakemake finished cleanly"; exit 0
    fi
    say "Snakemake exited with code $rc (failed jobs are listed in $(newest_log))"
done
say "giving up after $MAX_ATTEMPTS starts"
exit "$rc"
