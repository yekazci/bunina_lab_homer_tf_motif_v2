#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : 02_strip_chr.sh
# PURPOSE: Verify this job's input/background BED files and record a one-row
#          audit CSV of exactly which paths the job will analyze.
#
#          NOTE ON CHR STRIPPING: chromosome-prefix stripping is NOT done here.
#          It is performed once on the login node by modify_this.sh, before any
#          job is submitted, and the FINAL (already-stripped, or already
#          Ensembl-style) paths are passed into this job as input_bed and
#          background_bed. Stripping was moved out of the per-job step because
#          the same background BED is often reused across many CSV rows; letting
#          parallel jobs each strip the same file would race to write the same
#          output. Stripping once, up front, removes that race. By the time this
#          script runs, the BED paths it receives are final and ready for HOMER.
#
#          This script always operates on a SINGLE analysis. The csv fan-out
#          happens in modify_this.sh, which submits one job per CSV row.
#
# INPUTS : All inputs inherited from run_homer.sh via exported variables:
#   - analysis_name     : label for this analysis (names the output subdirectory).
#   - input_bed         : FINAL path to the input (foreground) BED file.
#   - background_bed    : FINAL path to the background BED file.
#   - output_dir        : pipeline output directory.
#
# OUTPUTS:
#   - exports input_bed_final and background_bed_final (identical to the inputs;
#     re-exported under the _final names that 03_run_homer.sh expects).
#   - writes ${output_dir}/${analysis_name}/processed_comparisons.csv — a single
#     row recording analysis_name plus the final input/background paths for this
#     job. This is an audit trail: it lets you confirm after the fact exactly
#     which paths each job processed. Written into the job's own analysis
#     subdirectory so parallel jobs never collide on a shared file.
#
# TOOLS  : standard bash utilities only — no conda tools, no sed stripping.
#
# USAGE  : Called automatically by run_homer.sh. Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : Exit immediately if any command returns a non-zero exit code.
# set -u        : Treat unset variables as errors and exit.
# set -o pipefail: If any command in a pipe fails, the whole pipe fails.

trap 'echo "STRIP_CHR FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler that prints the line number and exit code on failure.

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

log_progress() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : Print a timestamped progress message to stdout.
  #   param 1 : message — string — the message to print.
  #   returns : Nothing. Side effect: prints one line to stdout.
  # ─────────────────────────────────────────────────────────────────────────────
  local message="${1}"
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "02_strip_chr.sh STARTED."
log_progress "Analysis: ${analysis_name}."

# ── ADOPT THE FINAL PATHS ─────────────────────────────────────────────────────
# Chr stripping already happened on the login node (modify_this.sh). The paths
# we receive in input_bed and background_bed are final. We simply re-publish them
# under the _final names that 03_run_homer.sh reads, so the downstream contract
# is unchanged.

input_bed_final="${input_bed}"
# input_bed is already the final, HOMER-ready path. Adopt it as-is.

background_bed_final="${background_bed}"
# background_bed is already the final, HOMER-ready path. Adopt it as-is.

export input_bed_final background_bed_final
# export: make these available to 03_run_homer.sh, which is called next.

log_progress "  Input BED final path      : ${input_bed_final}."
log_progress "  Background BED final path : ${background_bed_final}."

# ── VERIFY THE FINAL BED FILES EXIST ──────────────────────────────────────────
# A defensive re-check inside the job: confirm the final BEDs are present and
# non-empty before HOMER is invoked. They were verified on the login node, but a
# file could have been moved or a stripped copy removed between submission and
# execution, so we check again here.

if [[ ! -s "${input_bed_final}" ]]; then
  # -s: true if the path exists and has size greater than zero.
  echo "ERROR: Final input BED file not found or empty: ${input_bed_final}" >&2
  exit 1
fi

if [[ ! -s "${background_bed_final}" ]]; then
  echo "ERROR: Final background BED file not found or empty: ${background_bed_final}" >&2
  exit 1
fi

# ── WRITE PER-JOB AUDIT CSV ───────────────────────────────────────────────────
# We record exactly which paths this job analyzed into a one-row CSV inside the
# job's own analysis subdirectory. After the run, this file confirms which final
# BED paths were fed to HOMER for this analysis. Because it lives under
# ${output_dir}/${analysis_name}/ — unique to this analysis — parallel jobs from
# different CSV rows never collide on it.

analysis_out_dir="${output_dir}/${analysis_name}"
# The output subdirectory for this analysis. HOMER (03_run_homer.sh) writes its
# results here too, so the audit CSV sits alongside them.

mkdir -p "${analysis_out_dir}"
# mkdir -p: create the directory and any missing parents; do not fail if it
# already exists. HOMER also creates it, but we need it now to write the CSV.

processed_csv="${analysis_out_dir}/processed_comparisons.csv"
# Path to this job's one-row audit CSV.

export processed_csv
# Export in case a later step wants to reference the audit file by path.

# Write the header and the single data row recording the final paths.
{
  echo "analysis_name,input_bed,background_bed"
  # Header row naming the three columns.
  echo "${analysis_name},${input_bed_final},${background_bed_final}"
  # The single data row for this job: the analysis label and the two final paths.
} > "${processed_csv}"
# { ... } > file: group both echoes so a single redirection writes the whole
# file at once. >: create or overwrite — a re-run regenerates a clean one-row CSV.

log_progress "Audit CSV written: ${processed_csv}."

# ── VERIFY AUDIT CSV ──────────────────────────────────────────────────────────

if [[ ! -s "${processed_csv}" ]]; then
  # -s: true if the file exists and has size greater than zero.
  echo "ERROR: Per-job audit CSV is missing or empty: ${processed_csv}" >&2
  exit 1
fi

log_progress "02_strip_chr.sh COMPLETE. BED files are ready for HOMER."
log_progress "Proceeding to 03_run_homer.sh."
