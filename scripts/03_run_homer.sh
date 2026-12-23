#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : 03_run_homer.sh
# PURPOSE: Run HOMER findMotifsGenome.pl for this job's single analysis, using
#          the final BED paths produced by 02_strip_chr.sh. Every job processes
#          exactly one analysis — the per-row fan-out for csv mode happens in
#          modify_this.sh, which submits one job per CSV row.
#
#          Results are written to ${output_dir}/${analysis_name}. If that
#          directory already contains a non-empty knownResults.txt, the analysis
#          is skipped — allowing a failed run to resume without repeating work.
#
# INPUTS : All inputs inherited from run_homer.sh via exported variables:
#   - analysis_name      : analysis label (names the output subdirectory).
#   - input_bed          : final input BED path (post-stripping, from the helper).
#   - background_bed     : final background BED path (post-stripping, from the helper).
#   - output_dir         : pipeline output root directory.
#   - genome             : HOMER genome label (e.g. "hg38").
#   - homer_threads      : number of CPU threads for findMotifsGenome.pl (-p).
#   - perl_bin           : absolute path to perl in the HOMER conda env.
#   - find_motifs_bin    : absolute path to findMotifsGenome.pl.
#
# OUTPUTS: Inside ${output_dir}/${analysis_name}/:
#   - knownResults.txt   : tab-separated table of known motif enrichment results.
#   - knownResults/      : directory of per-motif files for known motifs.
#   - homerResults.html  : de novo motif discovery results summary.
#   - homerMotifs.motifs : de novo motif files.
#   - homerMotifs.all.motifs: all motifs combined.
#   - Motif*             : individual motif logo files.
#   - homer.log          : HOMER's own log for this analysis (stderr captured).
#
# TOOLS  : HOMER 5.1 (findMotifsGenome.pl) via perl — both via full absolute paths.
#
# USAGE  : Called automatically by run_homer.sh. Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : Exit immediately if any command returns a non-zero exit code.
# set -u        : Treat unset variables as errors and exit.
# set -o pipefail: If any command in a pipe fails, the whole pipe fails.

trap 'echo "RUN_HOMER FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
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

run_homer_for_analysis() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : run_homer_for_analysis
  #   purpose : Run findMotifsGenome.pl for one analysis (one input + background
  #             BED pair). Creates the output directory, skips if already done,
  #             calls findMotifsGenome.pl with exact flags from the user's original
  #             command, verifies the output, and logs progress throughout.
  #   param 1 : name   — string — analysis name, used for output subdirectory.
  #   param 2 : input  — string — absolute path to the final input BED file
  #                               (chr-stripped if needed by 02_strip_chr.sh).
  #   param 3 : bg     — string — absolute path to the final background BED file
  #                               (chr-stripped if needed by 02_strip_chr.sh).
  #   returns : Nothing on success. Exits with code 1 on failure.
  #   assumes : perl_bin, find_motifs_bin, genome, homer_threads, output_dir
  #             are all set and exported by the calling environment.
  # ─────────────────────────────────────────────────────────────────────────────
  local name="${1}"
  local input="${2}"
  local bg="${3}"

  local analysis_out_dir="${output_dir}/${name}"
  # Output subdirectory for this analysis. One directory per analysis_name.
  # HOMER writes all its output files (knownResults.txt, homerResults.html etc.)
  # into this directory.

  local homer_log="${analysis_out_dir}/homer.log"
  # Path for HOMER's stderr output for this analysis. HOMER writes its progress
  # and internal diagnostics to stderr — we capture it here for diagnostics.

  local known_results="${analysis_out_dir}/knownResults.txt"
  # The primary output file we verify after HOMER completes. If this file exists
  # from a previous run, we skip re-running HOMER for this analysis.

  # ── Skip check ──────────────────────────────────────────────────────────────
  # We check whether this analysis was already completed in a prior run.
  # If knownResults.txt already exists and is non-empty, we skip it.
  # This allows a failed pipeline run to resume without repeating finished analyses.

  if [[ -s "${known_results}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    log_progress "SKIPPING ${name}: knownResults.txt already exists at ${known_results}."
    return 0
    # return 0: exit this function call successfully without running HOMER.
    # Execution continues to the next analysis in the loop.
  fi

  # ── Create output directory ──────────────────────────────────────────────────
  mkdir -p "${analysis_out_dir}"
  # mkdir -p: create the output directory and all missing parents.
  # Do not fail if the directory already exists (e.g. from a partial prior run).

  log_progress "HOMER STARTED: ${name}."
  log_progress "  Input BED      : ${input}."
  log_progress "  Background BED : ${bg}."
  log_progress "  Output dir     : ${analysis_out_dir}."
  log_progress "  Genome         : ${genome}."
  log_progress "  Threads (-p)   : ${homer_threads}."

  # ── Tool contract ────────────────────────────────────────────────────────────
  #   tool    : findMotifsGenome.pl (HOMER 5.1, bioconda)
  #   purpose : Find enriched known and de novo TF binding motifs in the input
  #             chromatin regions relative to the background regions.
  #   input   : BED file of input (foreground) regions; BED file of background
  #             regions; HOMER internal hg38 genome (Ensembl GRCh38, v7.0).
  #   output  : knownResults.txt — enrichment statistics for all known motifs.
  #             homerResults.html — de novo motif discovery results.
  #             All output files written to ${analysis_out_dir}/.
  #   flags   : documented inline below.
  #   assumes : Chromosome names in both BED files match HOMER's genome naming
  #             (Ensembl-style, no chr prefix) — guaranteed by 02_strip_chr.sh.
  #             HOMER hg38 genome is installed at:
  #             ${homer_env}/share/homer/data/genomes/hg38/
  # ────────────────────────────────────────────────────────────────────────────

  # ── de novo switch — NEW IN THIS COPY ──────────────────────────────────────
  # The original pipeline never passed -nomotif, so de novo discovery always
  # ran (lengths 8/10/12) and dominated runtime. Here it is a parameter.
  #
  # -nomotif disables de novo discovery ONLY. Known-motif enrichment
  # (knownResults.txt) is computed independently and is unaffected — this is
  # asserted by the validation run, not assumed.
  local denovo_flags=()
  if [[ "${de_novo}" == "true" ]]; then
    log_progress "de_novo=true  — running de novo discovery in addition to known motifs (slow)."
  else
    denovo_flags+=( -nomotif )
    log_progress "de_novo=false — known motifs only (-nomotif). De novo discovery skipped."
  fi

  "${perl_bin}" "${find_motifs_bin}"                    \
    "${input}"                                          \
    "${genome}"                                         \
    "${analysis_out_dir}/"                              \
    -size given                                         \
    -bg "${bg}"                                         \
    -p  "${homer_threads}"                              \
    "${denovo_flags[@]+"${denovo_flags[@]}"}"           \
    2> "${homer_log}"

  # "${denovo_flags[@]+...}": expands to -nomotif when de_novo=false, and to
  #   NOTHING when de_novo=true. The ${arr[@]+...} form is required because
  #   this script runs under `set -u`, where expanding an empty array directly
  #   would abort the job on older bash.

  # "${perl_bin}": absolute path to perl inside the HOMER conda environment.
  #   We always call perl explicitly — never rely on PATH — to guarantee the
  #   conda env's perl is used and all HOMER perl dependencies resolve correctly.

  # "${find_motifs_bin}": absolute path to findMotifsGenome.pl inside the conda env.
  #   Passed as the first argument to perl — perl executes this script.

  # "${input}": the foreground BED file for this analysis.
  #   Contains the chromatin regions to test for motif enrichment.
  #   Chromosome names must match the genome (no chr prefix for hg38 here).

  # "${genome}": the genome label ("hg38").
  #   HOMER uses this to locate its internal genome files at:
  #   ${homer_env}/share/homer/data/genomes/hg38/
  #   The genome must be installed — verified by 01_preflight.sh.

  # "${analysis_out_dir}/": the output directory for this analysis.
  #   HOMER writes all output files here. The trailing slash is required by HOMER.

  # -size given: use the actual sizes of the regions provided in the BED file.
  #   Without this flag, HOMER resizes all regions to a fixed window (default 200bp)
  #   centered on the midpoint. "-size given" preserves the original region
  #   boundaries — essential for ATAC-seq peaks which have biologically meaningful
  #   widths representing accessible chromatin.

  # -bg "${bg}": the background BED file for this analysis.
  #   HOMER computes motif enrichment by comparing motif frequency in the input
  #   regions against motif frequency in these background regions. The background
  #   should represent the null distribution — e.g. all accessible peaks in the
  #   experiment regardless of differential accessibility.
  #   Without -bg, HOMER would use a random genomic background which is not
  #   appropriate for ATAC-seq data with GC-biased open chromatin.

  # -p "${homer_threads}": number of parallel CPU threads for motif scanning.
  #   Set by the user in modify_this.sh (default: 4). Must not exceed the number
  #   of CPUs allocated to the SLURM job via --cpus-per-task.

  # 2> "${homer_log}": redirect HOMER's stderr to the analysis log file.
  #   HOMER writes all its internal progress messages to stderr, not stdout.
  #   Capturing stderr to a file makes it available for debugging without
  #   cluttering the pipeline's main progress log.

  # ── Verify output ────────────────────────────────────────────────────────────
  # We confirm HOMER produced the expected primary output file before continuing.
  # HOMER can exit with code 0 even when it fails to produce complete output,
  # so we check the file directly.

  if [[ ! -f "${known_results}" ]]; then
    # -f: true if the path exists and is a regular file.
    echo "ERROR: HOMER did not produce knownResults.txt for ${name}." >&2
    echo "       Expected at: ${known_results}" >&2
    echo "       Check HOMER log for details: ${homer_log}" >&2
    exit 1
  fi

  if [[ ! -s "${known_results}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    echo "ERROR: knownResults.txt exists but is empty for ${name}." >&2
    echo "       Check HOMER log for details: ${homer_log}" >&2
    exit 1
  fi

  # Count the number of motif result rows for a quick sanity check.
  n_motif_rows=$(tail -n +2 "${known_results}" | wc -l)
  # tail -n +2: skip the header row of knownResults.txt.
  # wc -l: count the number of data rows — each row is one known motif result.

  log_progress "HOMER COMPLETE: ${name}."
  log_progress "  knownResults.txt: ${n_motif_rows} motif rows."
  log_progress "  HOMER log       : ${homer_log}."
  log_progress "  Output dir      : ${analysis_out_dir}."
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "03_run_homer.sh STARTED."
log_progress "Analysis: ${analysis_name}."

# ── RUN HOMER FOR THIS ANALYSIS ───────────────────────────────────────────────
# This job runs exactly one analysis. The BED paths are already final: chr
# stripping happened on the login node (modify_this.sh), and the helper passed
# the final paths into this job as input_bed and background_bed via --export=ALL.
# We use those inherited variables directly. We deliberately do NOT rely on
# input_bed_final / background_bed_final from 02_strip_chr.sh: 02 runs as a child
# process of run_homer.sh, so its exports do not propagate back to this sibling
# step. input_bed and background_bed are the authoritative final paths here.

run_homer_for_analysis \
  "${analysis_name}"   \
  "${input_bed}"       \
  "${background_bed}"

log_progress "03_run_homer.sh COMPLETE."
log_progress "HOMER results written to: ${output_dir}/${analysis_name}."
log_progress "Re-entry: to confirm this analysis completed, run:"
log_progress "  ls ${output_dir}/${analysis_name}/knownResults.txt"
