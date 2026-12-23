#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

#SBATCH --job-name=homer_motif
# Fallback job name shown in squeue. Overridden dynamically by submit_homer_job.sh
# via: sbatch --job-name="homer_${analysis_name}" ... so each per-analysis job is
# identifiable in the queue. The command-line value always wins over this directive.

#SBATCH --output=logs/slurm_%j.out
# Fallback stdout log path. Overridden dynamically by submit_homer_job.sh via:
#   sbatch --output="${output_dir}/logs/slurm_${analysis_name}_%j.out" ...
# so parallel jobs from different analyses write to distinct log files.
# %j is replaced by the SLURM job ID. The logs/ directory is created by
# submit_homer_job.sh before submission.

#SBATCH --error=logs/slurm_%j.err
# Fallback stderr log path. Overridden dynamically by submit_homer_job.sh via:
#   sbatch --error="${output_dir}/logs/slurm_${analysis_name}_%j.err" ...
# Kept separate from stdout so errors are easy to find.

#SBATCH --time=24:00:00
# Maximum wall-clock time this job may run before SLURM kills it.
# Format: HH:MM:SS. HOMER motif finding is CPU-bound; 24 hours is a safe upper bound
# for typical ATAC-seq peak sets. Reduce if running a single small analysis.

#SBATCH --mem=32G
# Total RAM requested for this job. HOMER loads genome sequence into memory
# during motif finding. 32G is sufficient for hg38 with typical BED file sizes.

#SBATCH --cpus-per-task=4
# Default fallback value — overridden dynamically by modify_this.sh via:
#   sbatch --cpus-per-task="${homer_threads}" ...
# The value passed on the sbatch command line always takes precedence over
# this directive. This default of 4 matches homer_threads default in modify_this.sh.

#SBATCH --gres=localtmp:10G
# Local temporary disk space on the compute node.
# HOMER writes temporary files during motif scanning. 10G is sufficient for
# typical analyses. The default (100 MB) is far too small and will cause job failure.

#SBATCH --mail-type=BEGIN,END,FAIL
# Send email notifications when the job starts, ends, or fails.
# BEGIN: confirms the job reached a compute node and started running.
# END: confirms the job completed (check the log to verify success).
# FAIL: alerts you immediately if the job is killed or errors out.

#SBATCH --mail-user=your.email@mdc-berlin.de
# Default fallback email — overridden dynamically by modify_this.sh via:
#   sbatch --mail-user="${email}" ...
# The value passed on the sbatch command line always takes precedence over
# this directive. Update this line if you want a persistent default.

#SBATCH --export=ALL
# Carry the full environment from the submission shell to the compute node.
# This ensures all variables exported by modify_this.sh are available here.

#SBATCH --chdir=./
# Set the working directory for the job to the directory from which sbatch
# was called (the pipeline directory). This ensures relative paths resolve correctly.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : run_homer.sh
# PURPOSE: SLURM job script for the Bunina Lab HOMER TF motif enrichment
#          pipeline. Processes exactly ONE analysis per job: the per-row fan-out
#          for csv mode happens in modify_this.sh, which submits one job per CSV
#          row. This script inherits its parameters from the submitting
#          environment (via sbatch --export=ALL — no file is sourced) and calls
#          the pipeline subscripts in order:
#            01_preflight.sh  — verify environment, tools, and input files.
#            02_strip_chr.sh  — detect and strip chr prefix; write per-job audit CSV.
#            03_run_homer.sh  — run findMotifsGenome.pl for this analysis.
#            04_plot_results.sh — generate R dot plot figures (if figures_in_r=true).
#
# INPUTS : all parameters inherited from the submission chain
#          (modify_this.sh → submit_homer_job.sh → sbatch --export=ALL).
#          Key per-analysis variables: analysis_name, input_bed, background_bed.
#
# OUTPUTS: one subdirectory ${output_dir}/${analysis_name} containing HOMER's
#          full output (knownResults.txt, etc.), the per-job audit CSV, and the
#          dot plot figures (if figures_in_r=true).
#          SLURM logs: ${output_dir}/logs/slurm_${analysis_name}_<job_id>.out/.err
#
# TOOLS  : HOMER 5.1 (bioconda), perl 5.32 — both via full paths from homer_env.
#
# USAGE  : do not run this script directly, and do not submit it with sbatch
#          by hand. run bash modify_this.sh instead — it submits this script
#          (one job per analysis) via the submit_homer_job.sh helper.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e  : Exit immediately if any command returns a non-zero exit code.
#           Without this, bash continues past failures silently.
# set -u  : Treat unset variables as errors and exit.
#           Without this, a typo in a variable name silently expands to empty string.
# set -o pipefail : If any command in a pipe fails, the whole pipe fails.
#           Without this, a failing upstream command is masked by a succeeding downstream one.
# Together these three settings make bash behave safely by default.

trap 'echo "SCRIPT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler that fires automatically if any command exits with a
# non-zero status. Prints the line number and exit code so the failure point is
# immediately visible in the SLURM error log without searching through the output.
# trap  : built-in bash command that registers a handler for a signal or condition.
# ERR   : the condition — fires whenever a command exits with a non-zero status.
# ${LINENO}: special bash variable holding the current line number at time of failure.
# $?    : the exit code of the command that just failed.

# ── CONFIGURATION ─────────────────────────────────────────────────────────────
# All parameters are inherited from the submitting environment. modify_this.sh
# exports the fixed configuration and submit_homer_job.sh exports the three
# per-analysis values (analysis_name, input_bed, background_bed) plus
# input_mode=single, all of which reach this job via the sbatch --export=ALL
# directive in the SLURM header above. Nothing is hardcoded or sourced here.
# ── END CONFIGURATION ─────────────────────────────────────────────────────────

# ── INHERITED PARAMETERS ──────────────────────────────────────────────────────
# We do NOT source any file here. Every variable this job needs was exported by
# the submission chain (modify_this.sh → submit_homer_job.sh → sbatch) and is
# carried onto the compute node by --export=ALL. Re-sourcing the parameter file
# would be both unnecessary and unsafe: modify_this.sh now contains the csv
# fan-out loop, and submit_homer_job.sh needs positional arguments we do not
# have here — so we trust the exported environment instead.
#
# With set -u in effect, any variable that failed to propagate will trigger a
# clear unbound-variable error the first time it is used, rather than silently
# expanding to empty — so a broken environment fails loudly, not quietly.

# ── DERIVED PATHS ─────────────────────────────────────────────────────────────
# These paths are computed from the variables inherited from modify_this.sh.
# Do not edit these directly — edit modify_this.sh instead.

log_dir="${output_dir}/logs"
# Directory for pipeline log files. One directory for all runs of this analysis.

scripts_dir="${pipeline_dir}/scripts"
# Directory containing the pipeline subscripts (01_preflight.sh etc.).
# Derived from pipeline_dir so the pipeline is relocatable as a whole.

timestamp=$(date +"%Y%m%d_%H%M%S")
# Current date and time formatted as YYYYMMDD_HHMMSS.
# Used to tag the pipeline run log so each submission produces a unique log file.

pipeline_log="${log_dir}/pipeline_run_${analysis_name}_${timestamp}.log"
# Full path to the log file for this pipeline run.
# Captures all stdout from this script and the subscripts it calls.
#
# FIXED IN THIS COPY. The original used pipeline_run_${timestamp}.log only.
# Because jobs submitted in the same second share a timestamp, and the whole
# script body is piped through `tee -a`, multiple concurrent jobs appended to
# the SAME file and their output interleaved — six jobs collapsed into two
# unreadable logs in the previous run. The defect and this exact fix are
# described in the original pipeline's
# source pipeline's own logs/READ_ME_about_pipeline_logs.txt,
# but the fix was never applied there. Including ${analysis_name} makes the
# log name unique per analysis regardless of submission timing.

# ── END DERIVED PATHS ─────────────────────────────────────────────────────────

# ── SETUP ─────────────────────────────────────────────────────────────────────
# Create required directories before any logging or tool calls begin.

mkdir -p "${log_dir}"
# mkdir -p: create the log directory and all missing parent directories.
# Must succeed before we attempt to write the pipeline log file below.

mkdir -p "${output_dir}"
# Ensure the output directory exists. modify_this.sh also creates it, but we
# create it again here in case the job environment differs from the submission shell.

export PATH="${homer_env}/bin:${PATH}"
# Prepend the HOMER conda env bin directory to PATH.
# HOMER's findMotifsGenome.pl internally calls helper scripts (bed2pos.pl,
# homer2, homerTools etc.) via bare names through sh — it does not use
# full paths. These helpers must be findable on PATH at runtime.
# We prepend rather than replace PATH so system utilities (bash, grep,
# sed etc.) remain available alongside HOMER's tools.

# ── HELPER FUNCTIONS ──────────────────────────────────────────────────────────

log_progress() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : log_progress
  #   purpose : Print a timestamped progress message to stdout.
  #             Stdout is captured to ${pipeline_log} by the tee call below.
  #   param 1 : message — string — the message to print.
  #   returns : Nothing. Side effect: prints one line to stdout.
  # ─────────────────────────────────────────────────────────────────────────────
  local message="${1}"
  # local: declares this variable as local to the function, not visible outside it.
  # ${1}: the first argument passed to the function.

  echo "[$(date '+%Y-%m-%d %H:%M:%S')] ${message}"
  # date '+%Y-%m-%d %H:%M:%S' prints the current timestamp in a readable format.
  # Example output: [2025-04-15 14:32:07] STEP 1 STARTED: running preflight checks.
}

verify_file() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : verify_file
  #   purpose : Confirm a file exists and is non-empty. Exit with an error if not.
  #   param 1 : filepath — string — the path to check.
  #   param 2 : label    — string — human-readable name used in error messages.
  #   returns : Nothing on success. Exits the script with code 1 on failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local filepath="${1}"
  local label="${2}"

  if [[ ! -f "${filepath}" ]]; then
    # -f: true if the path exists and is a regular file (not a directory or symlink).
    echo "ERROR: ${label} not found: ${filepath}" >&2
    exit 1
  fi

  if [[ ! -s "${filepath}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    echo "ERROR: ${label} exists but is empty: ${filepath}" >&2
    exit 1
  fi

  log_progress "OK: ${label} verified — ${filepath}."
}

verify_executable() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : verify_executable
  #   purpose : Confirm a file exists and is executable. Exit with error if not.
  #   param 1 : filepath   — string — full path to the executable to check.
  #   param 2 : label      — string — human-readable name for error messages.
  #   returns : Nothing on success. Exits the script with code 1 on failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local filepath="${1}"
  local label="${2}"

  if [[ ! -x "${filepath}" ]]; then
    # -x: true if the file exists and is executable.
    echo "ERROR: ${label} not found or not executable: ${filepath}" >&2
    exit 1
  fi

  log_progress "OK: ${label} found — ${filepath}."
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

# ── MAIN PIPELINE ─────────────────────────────────────────────────────────────
# All stdout from this point is captured to the pipeline log via tee.
# tee: reads from stdin and writes to both stdout and a file simultaneously.
# This means progress messages appear in the SLURM output log AND in the
# dedicated pipeline log file for this run.

{

log_progress "SCRIPT STARTED: run_homer.sh. SLURM job ID: ${SLURM_JOB_ID}."
log_progress "Pipeline directory : ${pipeline_dir}."
log_progress "Output directory   : ${output_dir}."
log_progress "Analysis name      : ${analysis_name}."
# Every job is a single analysis; the per-row fan-out happened in modify_this.sh.
log_progress "Genome             : ${genome}."
log_progress "HOMER threads      : ${homer_threads}."
log_progress "Figures in R       : ${figures_in_r}."

# ── BLOCK 1: verify executables ───────────────────────────────────────────────
# Before doing any work, we confirm that the required tools exist at their
# expected paths. A missing tool here would cause a cryptic failure later.

log_progress "STEP 1 STARTED: verifying pipeline tools and subscripts."

verify_executable "${perl_bin}"          "perl (conda env)"
verify_executable "${find_motifs_bin}"   "findMotifsGenome.pl (HOMER)"
verify_file       "${scripts_dir}/01_preflight.sh"  "01_preflight.sh"
verify_file       "${scripts_dir}/02_strip_chr.sh"  "02_strip_chr.sh"
verify_file       "${scripts_dir}/03_run_homer.sh"  "03_run_homer.sh"
verify_file       "${scripts_dir}/04_plot_results.sh" "04_plot_results.sh"
verify_file       "${scripts_dir}/05_peak_motifs.sh"  "05_peak_motifs.sh"
# NEW IN THIS COPY: STEP 6 script.

if [[ "${figures_in_r}" == "true" ]]; then
  # Only verify R tools if figure generation is enabled.
  verify_executable "${rscript_bin}"   "Rscript (R plot conda env)"
  verify_file       "${r_script}"      "homer_motif_dotplot.R"
fi

# NEW IN THIS COPY: STEP 6 always runs, so its tools are always verified.
verify_executable "${annotate_peaks_bin}"   "annotatePeaks.pl (HOMER)"
verify_executable "${rscript_bin}"          "Rscript (R plot conda env)"
verify_file       "${r_peak_motif_script}"  "peak_motif_table.R"
verify_file       "${motif_lib}"            "known motif library (vertebrates)"

log_progress "STEP 1 COMPLETE: all tools and subscripts verified."

# ── BLOCK 2: run preflight checks ─────────────────────────────────────────────
# 01_preflight.sh validates input files, checks disk space, and confirms
# the HOMER genome is installed. It exits with a non-zero code if anything
# is wrong, which causes set -e to abort this script immediately.

log_progress "STEP 2 STARTED: running preflight checks."

bash "${scripts_dir}/01_preflight.sh"
# bash: run the subscript in a child shell.
# The child shell inherits all exported variables from this script's environment.
# If 01_preflight.sh exits with a non-zero code, set -e aborts this script here.

log_progress "STEP 2 COMPLETE: preflight checks passed."

# ── BLOCK 3: strip chr prefix ─────────────────────────────────────────────────
# 02_strip_chr.sh inspects each input BED file and strips the chr prefix
# if present. HOMER's hg38 genome uses Ensembl-style chromosome naming
# (no chr prefix), so chr-prefixed BED files must be converted before
# findMotifsGenome.pl is called.

log_progress "STEP 3 STARTED: detecting and stripping chr prefix from BED files."

bash "${scripts_dir}/02_strip_chr.sh"
# If 02_strip_chr.sh exits with a non-zero code, set -e aborts this script here.
# 02_strip_chr.sh exports input_bed_final and background_bed_final for HOMER, and
# writes a one-row audit CSV to ${output_dir}/${analysis_name}/processed_comparisons.csv
# recording exactly which final paths this job will analyze. We do not reconstruct
# any shared CSV here — each job owns its own audit file under its analysis dir.

log_progress "STEP 3 COMPLETE: BED files ready for HOMER."

# ── BLOCK 4: run HOMER motif enrichment ───────────────────────────────────────
# 03_run_homer.sh calls findMotifsGenome.pl for this analysis's input +
# background pair (the final, post-stripping paths exported by 02_strip_chr.sh).

log_progress "STEP 4 STARTED: running HOMER findMotifsGenome.pl."

bash "${scripts_dir}/03_run_homer.sh"
# If 03_run_homer.sh exits with a non-zero code, set -e aborts this script here.

log_progress "STEP 4 COMPLETE: HOMER motif enrichment finished."

# ── BLOCK 5: generate R figures ───────────────────────────────────────────────
# If figures_in_r=true in modify_this.sh, we call 04_plot_results.sh to
# produce dot plot figures (PDF and PNG) for each completed analysis.
# If figures_in_r=false, we skip this step and log the location of the
# R script for users who want to generate figures interactively.

log_progress "STEP 5 STARTED: R figure generation."

if [[ "${figures_in_r}" == "true" ]]; then

  bash "${scripts_dir}/04_plot_results.sh"
  # If 04_plot_results.sh exits with a non-zero code, set -e aborts here.

  log_progress "STEP 5 COMPLETE: R figures generated."

else

  log_progress "STEP 5 SKIPPED: figures_in_r=false."
  log_progress "  To generate figures interactively, see: ${pipeline_dir}/how_to_plot_results.R"

fi

# ── STEP 6: PER-PEAK MOTIF RECOVERY ──────────────────────────── NEW IN THIS COPY
# knownResults.txt reports only the PERCENTAGE of target and background regions
# carrying each motif, never which peaks. This step re-scans the foreground with
# the same known-motif library and writes a table of one row per
# (peak x significant motif), so an enriched motif can be traced to coordinates
# and joined to this project's DESeq2 statistics.
#
# Unconditional: unlike STEP 5 there is no on/off switch, only a choice of tool
# via motif_position. The step is cheap relative to the HOMER scan (~15 s for
# the matrix, ~65 s for site-level) and is resumable — it skips whatever already
# exists, exactly like STEPS 4 and 5.

log_progress "STEP 6 STARTED: per-peak motif recovery."

bash "${scripts_dir}/05_peak_motifs.sh"
# If 05_peak_motifs.sh exits with a non-zero code, set -e aborts here.

log_progress "STEP 6 COMPLETE: per-peak motif table written."

# ── PIPELINE COMPLETE ─────────────────────────────────────────────────────────

log_progress "PIPELINE COMPLETE. Results are in: ${output_dir}."
log_progress "Pipeline log written to: ${pipeline_log}."

# ── RE-ENTRY STATE SUMMARY ────────────────────────────────────────────────────
# If you are returning to this pipeline after an interruption, read this block.
#
# What this pipeline produced:
#   - One subdirectory per analysis inside ${output_dir}/:
#       ${output_dir}/<analysis_name>/knownResults.txt        — known motif results.
#       ${output_dir}/<analysis_name>/homerResults.html       — de novo motif results.
#       ${output_dir}/<analysis_name>/knownResults/           — per-motif files.
#       ${output_dir}/<analysis_name>/<name>_motif_dotplot.pdf — dot plot (if figures_in_r=true).
#       ${output_dir}/<analysis_name>/<name>_motif_dotplot.png — dot plot (if figures_in_r=true).
#
# To check which analyses completed, run:
#   ls ${output_dir}/*/knownResults.txt
#
# To check which figures were produced, run:
#   ls ${output_dir}/*/*.pdf
#
# To re-run a failed analysis:
#   set dryRun=false in modify_this.sh and re-run: bash modify_this.sh
#   completed analyses will be skipped automatically (output directory exists).
#
# For interactive R figure customization, see: ${pipeline_dir}/how_to_plot_results.R
# ─────────────────────────────────────────────────────────────────────────────

} 2>&1 | tee -a "${pipeline_log}"
# { ... }: a command group — all stdout from the block above is piped to tee.
# 2>&1: redirect stderr into stdout so both are captured by tee.
# tee -a: write to both stdout (visible in SLURM log) and append to pipeline_log.
# -a: append mode — does not overwrite the log if it already exists from a prior run.
