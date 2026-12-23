#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : 04_plot_results.sh
# PURPOSE: Call homer_motif_dotplot.R for this job's single analysis to produce
#          dot plot figures (PDF and PNG) of TF motif enrichment results. One
#          figure pair is produced. Every job plots exactly one analysis — the
#          per-row fan-out for csv mode happens in modify_this.sh. This script
#          is only called when figures_in_r=true in modify_this.sh.
#
# INPUTS : All inputs inherited from run_homer.sh via exported variables:
#   - analysis_name     : analysis label (names the output subdirectory).
#   - output_dir        : pipeline output root directory.
#   - pipeline_dir      : pipeline root directory.
#   - rscript_bin       : absolute path to Rscript in the R conda env.
#   - r_script          : absolute path to homer_motif_dotplot.R.
#   - top_n             : number of top motifs to plot.
#   - qval_cutoff       : q-value significance cutoff.
#
# OUTPUTS: Inside ${output_dir}/${analysis_name}/:
#   - ${analysis_name}_motif_dotplot.pdf
#   - ${analysis_name}_motif_dotplot.png
#
# TOOLS  : Rscript from the R homer plot conda environment — full absolute path.
#
# USAGE  : Called automatically by run_homer.sh when figures_in_r=true.
#          Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : Exit immediately if any command returns a non-zero exit code.
# set -u        : Treat unset variables as errors and exit.
# set -o pipefail: If any command in a pipe fails, the whole pipe fails.

trap 'echo "PLOT_RESULTS FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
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

run_plot_for_analysis() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : run_plot_for_analysis
  #   purpose : Call homer_motif_dotplot.R for one analysis via Rscript.
  #             Verifies that knownResults.txt exists before calling R,
  #             and verifies that PDF and PNG were produced after.
  #             Skips if both output figures already exist from a prior run.
  #   param 1 : name — string — analysis name, used for paths and labels.
  #   returns : Nothing on success. Exits with code 1 on failure.
  #   assumes : rscript_bin, r_script, output_dir, top_n, qval_cutoff
  #             are all set and exported by the calling environment.
  # ─────────────────────────────────────────────────────────────────────────────
  local name="${1}"

  local analysis_out_dir="${output_dir}/${name}"
  # Output directory for this analysis — same directory HOMER wrote results to.

  local known_results="${analysis_out_dir}/knownResults.txt"
  # Primary HOMER output file — must exist before we attempt to plot.

  local pdf_out="${analysis_out_dir}/${name}_motif_dotplot.pdf"
  local png_out="${analysis_out_dir}/${name}_motif_dotplot.png"
  # Expected output figure paths — used for skip check and verification.

  # ── Skip check ──────────────────────────────────────────────────────────────
  # If both figures already exist from a prior run, skip this analysis.
  if [[ -s "${pdf_out}" && -s "${png_out}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    # &&: both files must exist and be non-empty to skip.
    log_progress "SKIPPING ${name}: figures already exist."
    return 0
    # return 0: exit this function call successfully without re-running R.
  fi

  # ── Verify HOMER output exists ───────────────────────────────────────────────
  if [[ ! -s "${known_results}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    echo "ERROR: knownResults.txt not found or empty for ${name}: ${known_results}" >&2
    echo "       Run HOMER (Step 4) before attempting to plot." >&2
    exit 1
  fi

  log_progress "PLOT STARTED: ${name}."
  log_progress "  knownResults.txt : ${known_results}."
  log_progress "  Output dir       : ${analysis_out_dir}."

  # ── Tool contract ─────────────────────────────────────────────────────────────
  #   tool    : Rscript (R 4.5.3, conda env r_homer_plot_env)
  #   purpose : Parse knownResults.txt, filter motifs, produce dot plot figures.
  #   input   : knownResults.txt for this analysis.
  #   output  : PDF and PNG dot plot figures in ${analysis_out_dir}.
  #   script  : homer_motif_dotplot.R — located in ${pipeline_dir}/scripts/.
  #   flags   : documented inline below.
  #   assumes : R packages ggplot2, dplyr, stringr, readr, glue, optparse
  #             are installed in the r_homer_plot_env_rlibs directory.
  # ─────────────────────────────────────────────────────────────────────────────

  "${rscript_bin}"           \
    --vanilla                \
    "${r_script}"            \
    --input   "${known_results}"      \
    --outdir  "${analysis_out_dir}"   \
    --label   "${name}"               \
    --top_n   "${top_n}"              \
    --qval    "${qval_cutoff}"

  # "${rscript_bin}": absolute path to Rscript in the R homer plot conda env.
  #   Never relies on PATH — full path guarantees the correct R version and
  #   library paths are used.

  # --vanilla: run R without reading any startup files (.Rprofile, .Renviron).
  #   Ensures clean, reproducible execution regardless of user R configuration.
  #   The script sets .libPaths() internally so --vanilla does not affect
  #   package availability.

  # "${r_script}": absolute path to homer_motif_dotplot.R.
  #   Passed as the script for Rscript to execute.

  # --input "${known_results}": path to HOMER knownResults.txt for this analysis.

  # --outdir "${analysis_out_dir}": directory where figures will be saved.

  # --label "${name}": analysis name used in figure title and output filenames.

  # --top_n "${top_n}": number of top motifs to show. Inherited from modify_this.sh.

  # --qval "${qval_cutoff}": q-value significance cutoff. Inherited from modify_this.sh.

  # ── Verify output figures ────────────────────────────────────────────────────
  # We confirm both figures were produced before logging success.
  # Rscript can exit with code 0 even if ggsave failed silently.

  if [[ ! -s "${pdf_out}" ]]; then
    echo "ERROR: PDF figure not produced for ${name}: ${pdf_out}" >&2
    exit 1
  fi

  if [[ ! -s "${png_out}" ]]; then
    echo "ERROR: PNG figure not produced for ${name}: ${png_out}" >&2
    exit 1
  fi

  log_progress "PLOT COMPLETE: ${name}."
  log_progress "  PDF : ${pdf_out}."
  log_progress "  PNG : ${png_out}."
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "04_plot_results.sh STARTED."
log_progress "Analysis: ${analysis_name}."

# ── PLOT THIS ANALYSIS ────────────────────────────────────────────────────────
# This job produces one figure pair for its single analysis. run_plot_for_analysis
# verifies knownResults.txt exists, calls the R dot plot script, and verifies the
# PDF and PNG were produced.

run_plot_for_analysis "${analysis_name}"

log_progress "04_plot_results.sh COMPLETE."
log_progress "Figures written to: ${output_dir}/${analysis_name}."
