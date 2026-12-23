#!/usr/bin/env bash
# this line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : submit_homer_job.sh
# PURPOSE: submit exactly ONE HOMER analysis to SLURM. this is the helper that
#          modify_this.sh dispatches to — once in single mode, once per CSV row
#          in csv mode. it never loops and never knows about csv mode: it always
#          handles a single analysis defined by its three positional arguments.
#
#          this script is also re-sourced by run_homer.sh on the compute node
#          (via "source submit_homer_job.sh") so that the SLURM job can recover
#          all variables even if --export=ALL is stripped by the cluster. the
#          sbatch call at the bottom is guarded by a BASH_SOURCE check so that
#          re-sourcing never re-submits a job — it only fires when this script
#          is executed directly with bash.
#
# USAGE  : do NOT run this script by hand. modify_this.sh calls it for you:
#            bash submit_homer_job.sh <analysis_name> <input_bed> <background_bed>
#
# ARGS   :
#   $1 : analysis_name  — label for this analysis; names the output subdirectory
#                         and the SLURM job. letters, numbers, underscores only.
#   $2 : input_bed      — absolute path to the foreground BED file.
#   $3 : background_bed — absolute path to the background BED file.
#
# INHERITS (exported by modify_this.sh before calling this helper):
#   pipeline_dir, output_dir, genome, homer_threads, email,
#   homer_env, perl_bin, find_motifs_bin,
#   figures_in_r, top_n, qval_cutoff,
#   r_plot_env, rscript_bin, r_script.
#
# OUTPUTS: submits one SLURM job (run_homer.sh) and prints its job ID.
#          no analysis output is produced here — that happens inside the job.
#
# TOOLS  : sbatch (SLURM). no conda tools are called from this script.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : exit immediately if any command returns a non-zero exit code.
# set -u        : treat unset variables as errors and exit. this is what makes a
#                 missing inherited variable (e.g. output_dir) fail loudly here
#                 rather than silently expanding to empty downstream.
# set -o pipefail: if any command in a pipe fails, the whole pipe fails.

trap 'echo "SUBMIT_HOMER_JOB FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# register an error handler that prints the line number and exit code on failure.
# ERR fires whenever a command exits non-zero. ${LINENO}: current line number.
# $?: exit code of the command that just failed.

# ── PER-ANALYSIS ARGUMENTS ────────────────────────────────────────────────────
# we capture the three positional arguments into named variables and export
# them. these are the ONLY values that differ between analyses. exporting them
# (rather than leaving them as positional args) makes them available to the
# SLURM job environment via --export=ALL, and to this script's own re-source.

analysis_name="${1:?ERROR: analysis_name (arg 1) is required}"
# ${1:?msg}: expand arg 1, but if it is unset or empty, print msg and exit.
# this guarantees the helper was called with an analysis name.

input_bed="${2:?ERROR: input_bed (arg 2) is required}"
# arg 2: absolute path to the foreground BED file for this analysis.

background_bed="${3:?ERROR: background_bed (arg 3) is required}"
# arg 3: absolute path to the background BED file for this analysis.

input_bed_raw="${4:?ERROR: input_bed_raw (arg 4) is required}"
# arg 4: NEW IN THIS COPY. absolute path to the foreground BED BEFORE chr
# stripping. STEP 6 needs it to recover chr-prefixed coordinates for each
# peak_N name, so the per-peak motif table can be joined to the project's
# DESeq2 results tables (whose region IDs are chr-prefixed).
#
# Why it must be passed rather than derived: detect_and_strip_chr renames the
# stripped copy to <base>_<md5-8>_nochr.bed, which cannot be reversed, and the
# pipeline steps are siblings under run_homer.sh — their exports do not reach
# each other. peak_N names are identical in both files, because the strip is
# `sed 's/^chr//'` and touches only column 1, so the join key is safe.

# this job always runs as a single analysis. run_homer.sh and its subscripts
# branch on input_mode, so we set it to "single" explicitly here. the per-row
# fan-out already happened in modify_this.sh — by this point there is only ever
# one analysis to process.
input_mode="single"

export analysis_name input_bed background_bed input_bed_raw input_mode
# export: make these visible to the SLURM job (with --export=ALL) and to any
# re-source of this file on the compute node.

# ── VERIFY INHERITED CONFIGURATION ────────────────────────────────────────────
# we confirm the variables that modify_this.sh is supposed to have exported are
# actually present. with set -u an unset variable would already error, but an
# exported-but-EMPTY variable would slip through — so we check explicitly for a
# few that must be non-empty for submission to make sense.

: "${pipeline_dir:?ERROR: pipeline_dir not set — call this via modify_this.sh}"
: "${output_dir:?ERROR: output_dir not set — call this via modify_this.sh}"
: "${homer_threads:?ERROR: homer_threads not set — call this via modify_this.sh}"
: "${email:?ERROR: email not set — call this via modify_this.sh}"
# : "${var:?msg}" — the colon is the no-op builtin; the parameter expansion
# ${var:?msg} aborts with msg if var is unset OR empty. together this is a
# compact "assert non-empty" for each required inherited variable.

# ── DERIVED SUBMISSION VALUES ─────────────────────────────────────────────────
# values computed here for the sbatch call. kept out of the config block above
# because they depend on the per-analysis arguments.

slurm_script="${pipeline_dir}/run_homer.sh"
# full path to the SLURM job script that this helper submits.
# derived from pipeline_dir so the pipeline is relocatable as a whole.

job_name="homer_${analysis_name}"
# SLURM job name shown in squeue. prefixed so all pipeline jobs are easy to spot
# and the analysis is identifiable at a glance when many rows are submitted.

log_dir="${output_dir}/logs"
# directory for the SLURM .out/.err logs. created below before submission so the
# scheduler does not fail trying to write into a non-existent directory.

# ── VERIFY SLURM SCRIPT EXISTS ────────────────────────────────────────────────
# we confirm the job script is present before calling sbatch, so a missing file
# fails here with a clear message rather than as an opaque sbatch error.

if [[ ! -f "${slurm_script}" ]]; then
  # -f: true if the path exists and is a regular file.
  echo "ERROR: SLURM job script not found: ${slurm_script}" >&2
  exit 1
fi

# ── ENSURE LOG DIRECTORY EXISTS ───────────────────────────────────────────────
# run_homer.sh writes its #SBATCH --output/--error logs into ${output_dir}/logs.
# SLURM does not create this directory itself, so we create it now.

mkdir -p "${log_dir}"
# mkdir -p: create the directory and any missing parents; do not fail if it exists.

# ── SUBMIT (guarded so re-sourcing never re-submits) ──────────────────────────
# the BASH_SOURCE guard distinguishes direct execution from being sourced:
#   - run with "bash submit_homer_job.sh ..."  → BASH_SOURCE[0] == $0 → submit.
#   - "source submit_homer_job.sh" from run_homer.sh on the node → differ → skip.
# this lets run_homer.sh safely re-source this file to recover variables without
# accidentally submitting another job.

if [[ "${BASH_SOURCE[0]}" == "${0}" ]]; then
  # BASH_SOURCE[0]: path of this script file.
  # $0: name of the running process. they match only on direct execution.

  sbatch \
    --job-name="${job_name}"             \
    --cpus-per-task="${homer_threads}"   \
    --mail-user="${email}"               \
    --output="${log_dir}/slurm_${analysis_name}_%j.out" \
    --error="${log_dir}/slurm_${analysis_name}_%j.err"  \
    "${slurm_script}"
  # sbatch: submit run_homer.sh as a SLURM batch job for this one analysis.
  # --job-name: override the static #SBATCH name with our per-analysis name.
  # --cpus-per-task: override the #SBATCH fallback so SLURM allocates exactly as
  #   many CPUs as HOMER is told to use via -p (homer_threads). flags passed on
  #   the sbatch command line always take precedence over #SBATCH directives.
  # --mail-user: override the placeholder email in run_homer.sh with the user's.
  # --output/--error: per-analysis log filenames. %j is replaced by SLURM with
  #   the job ID, so retries or same-named reruns never overwrite an old log.
  #   embedding ${analysis_name} keeps each row's logs distinguishable at a glance.
  # the job ID is printed by SLURM on the line following this call.

fi
