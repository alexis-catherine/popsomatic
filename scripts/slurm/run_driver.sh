#!/usr/bin/env bash
#SBATCH --job-name=psm-driver
#SBATCH --time=14-00:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --output=logs/driver/%x-%j.out
#SBATCH --signal=B:TERM@900
#
# Run the Snakemake driver itself as a long, small SLURM job, so that a
# login-node reboot or a dropped ssh/tmux session cannot stop a long run.
# Snakemake still submits every rule as its own SLURM job through the
# profile; this job only holds the controlling process (2 cores, 16 GB) for
# up to 14 days. Generic version of scripts/chpc/run_driver.sh.
#
# Submit from the project folder (the folder with config/ and profiles/),
# with your account and partition on the command line. Check first that your
# cluster lets jobs submit jobs and allows a 14-day job (else lower --time).
#
#   mkdir -p logs/driver
#   sbatch -A <account> -p <partition> /path/to/popsomatic/scripts/slurm/run_driver.sh
#   sbatch -A <account> -p <partition> /path/to/popsomatic/scripts/slurm/run_driver.sh \
#       --configfile config/config.yaml config/overlay.yaml --until fetch_sra
#
# Everything after the script name is passed to
# `snakemake -s <Snakefile> --profile <profile>`. Chain runs with SLURM
# dependencies, e.g. a second stage that starts only if the first finished
# cleanly:
#
#   sbatch -A <account> -p <partition> --dependency=afterok:<jobid> .../run_driver.sh ...
#
# Watchdog. Snakemake has been seen to stop making progress with nothing
# left in the queue. Every PSM_CHECK_MIN minutes this script looks for that
# state: no SLURM job of this run directory queued or running, no local
# child process, and no new line in Snakemake's log for PSM_IDLE_HOURS. Seen
# twice in a row, it stops Snakemake and starts it again (Snakemake resumes
# from the files already made). A run that ends with failed jobs is also
# started again, up to PSM_MAX_ATTEMPTS in all.
#
# Settings (environment variables; pass with sbatch --export=ALL,NAME=value):
#   PSM_SNAKEFILE     workflow Snakefile (default: the repository this script is in)
#   PSM_CONDA_ENV     conda environment with snakemake, name or path (default: popsomatic)
#   PSM_CONDA_SH      conda.sh to source (default: $HOME/miniforge3/etc/profile.d/conda.sh)
#   PSM_PROFILE       profile directory (default: profiles/slurm)
#   PSM_MAX_ATTEMPTS  Snakemake starts in all, counting the first (default: 3)
#   PSM_IDLE_HOURS    log silence that counts as a hang (default: 2)
#   PSM_CHECK_MIN     minutes between checks (default: 10)
#   PSM_UNLOCK        1 = run `snakemake --unlock` before the first start
#                     (only when no other Snakemake is using this directory)
set -uo pipefail

CONDA_ENV=${PSM_CONDA_ENV:-popsomatic}
CONDA_SH=${PSM_CONDA_SH:-$HOME/miniforge3/etc/profile.d/conda.sh}
PROFILE=${PSM_PROFILE:-profiles/slurm}
MAX_ATTEMPTS=${PSM_MAX_ATTEMPTS:-3}
IDLE_SEC=$(awk -v h="${PSM_IDLE_HOURS:-2}" 'BEGIN{print int(h*3600)}')
CHECK_SEC=$(awk -v m="${PSM_CHECK_MIN:-10}" 'BEGIN{print int(m*60)}')
MY_JOB=${SLURM_JOB_ID:-none}
RUN_DIR=$(pwd -P)
# SLURM runs a spooled copy of this script, so take the repository from the
# submitted script path (scontrol), else from this file, else ./workflow.
submitted=$(scontrol show job "${SLURM_JOB_ID:-0}" 2>/dev/null | sed -n 's/^ *Command=\([^ ]*\).*/\1/p')
SCRIPT_REPO=""
for d in "$(dirname "${submitted:-/nonexistent/x}")/../.." "$(dirname "${BASH_SOURCE[0]}")/../.." "."; do
    if [ -f "$d/workflow/Snakefile" ]; then SCRIPT_REPO=$(cd "$d" && pwd -P); break; fi
done
SNAKEFILE=${PSM_SNAKEFILE:-$SCRIPT_REPO/workflow/Snakefile}

say() { echo "[driver $(date '+%F %T')] $*"; }

if [ ! -f "$SNAKEFILE" ]; then
    say "workflow Snakefile not found ($SNAKEFILE): set PSM_SNAKEFILE"; exit 2
fi
if [ ! -d "$PROFILE" ]; then
    say "no profile directory $PROFILE under $RUN_DIR: set PSM_PROFILE"; exit 2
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

if [ "${PSM_UNLOCK:-0}" = 1 ]; then
    say "unlocking (PSM_UNLOCK=1)"; snakemake -s "$SNAKEFILE" --profile "$PROFILE" "$@" --unlock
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
os.execvp(sys.argv[1], sys.argv[1:])' snakemake -s "$SNAKEFILE" --profile "$PROFILE" "$@" ) &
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
        snakemake -s "$SNAKEFILE" --profile "$PROFILE" "$@" --unlock >/dev/null 2>&1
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
