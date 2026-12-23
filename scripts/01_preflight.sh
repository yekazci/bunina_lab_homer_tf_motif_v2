#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : 01_preflight.sh
# PURPOSE: Verify that all preconditions for the HOMER motif enrichment pipeline
#          are met before any work begins. Checks that required tools exist and
#          are executable, that input BED files exist and are non-empty, that
#          the HOMER hg38 genome is installed, and that the output directory
#          is writable. Exits with a non-zero code if any check fails, causing
#          run_homer.sh to abort immediately via set -e.
#
# INPUTS : All inputs are inherited from run_homer.sh via exported variables:
#   - perl_bin          : full path to perl in the HOMER conda env.
#   - find_motifs_bin   : full path to findMotifsGenome.pl.
#   - homer_env         : path to the HOMER conda environment root.
#   - genome            : genome label (e.g. "hg38").
#   - input_mode        : always "single" in a running job (csv fans out in
#                         modify_this.sh, which submits one single job per row).
#   - analysis_name     : analysis label for this job.
#   - input_bed         : path to this job's input BED file.
#   - background_bed    : path to this job's background BED file.
#   - output_dir        : path to the pipeline output directory.
#
# OUTPUTS: No files produced. Side effects: prints pass/fail status for each
#          check to stdout. Exits with code 1 on any failed check.
#
# TOOLS  : None beyond standard bash and the HOMER conda env tools verified here.
#
# USAGE  : Called automatically by run_homer.sh. Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : Exit immediately if any command returns a non-zero exit code.
# set -u        : Treat unset variables as errors and exit.
# set -o pipefail: If any command in a pipe fails, the whole pipe fails.

trap 'echo "PREFLIGHT FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
# Register an error handler that prints the line number and exit code if any
# command in this script exits with a non-zero status.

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

check_file() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : check_file
  #   purpose : Verify that a file exists and is non-empty. Exit with error if not.
  #   param 1 : filepath — string — full path to the file to check.
  #   param 2 : label    — string — human-readable description for error messages.
  #   returns : Nothing on success. Exits with code 1 on failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local filepath="${1}"
  local label="${2}"

  if [[ ! -f "${filepath}" ]]; then
    # -f: true if the path exists and is a regular file.
    echo "ERROR: ${label} not found: ${filepath}" >&2
    # >&2: redirect error message to stderr so it appears in error logs.
    exit 1
  fi

  if [[ ! -s "${filepath}" ]]; then
    # -s: true if the file exists and has size greater than zero.
    echo "ERROR: ${label} exists but is empty: ${filepath}" >&2
    exit 1
  fi

  log_progress "OK: ${label} — ${filepath}."
}

check_executable() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : check_executable
  #   purpose : Verify that a file exists and is executable. Exit with error if not.
  #   param 1 : filepath — string — full path to the executable to check.
  #   param 2 : label    — string — human-readable description for error messages.
  #   returns : Nothing on success. Exits with code 1 on failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local filepath="${1}"
  local label="${2}"

  if [[ ! -x "${filepath}" ]]; then
    # -x: true if the file exists and the execute permission bit is set.
    echo "ERROR: ${label} not found or not executable: ${filepath}" >&2
    exit 1
  fi

  log_progress "OK: ${label} — ${filepath}."
}

check_dir_writable() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : check_dir_writable
  #   purpose : Verify that a directory exists and is writable by the current user.
  #             Exit with error if not.
  #   param 1 : dirpath — string — full path to the directory to check.
  #   param 2 : label   — string — human-readable description for error messages.
  #   returns : Nothing on success. Exits with code 1 on failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local dirpath="${1}"
  local label="${2}"

  if [[ ! -d "${dirpath}" ]]; then
    # -d: true if the path exists and is a directory.
    echo "ERROR: ${label} directory does not exist: ${dirpath}" >&2
    exit 1
  fi

  if [[ ! -w "${dirpath}" ]]; then
    # -w: true if the current user has write permission on this path.
    echo "ERROR: ${label} directory exists but is not writable: ${dirpath}" >&2
    exit 1
  fi

  log_progress "OK: ${label} is writable — ${dirpath}."
}

# ── END HELPER FUNCTIONS ──────────────────────────────────────────────────────

log_progress "01_preflight.sh STARTED."

# ── CHECK 1: required tool executables ────────────────────────────────────────
# We confirm that perl and findMotifsGenome.pl exist at their expected absolute
# paths inside the HOMER conda environment. A missing tool here would cause a
# cryptic failure deep inside the pipeline.

log_progress "CHECK 1: Verifying required tool executables."

check_executable "${perl_bin}" \
  "perl (HOMER conda env)"
# The perl binary inside the conda env must be used — never the system perl.
# The conda env perl has HOMER's perl module dependencies available on its path.

check_executable "${find_motifs_bin}" \
  "findMotifsGenome.pl (HOMER)"
# The full path to the HOMER motif finding script inside the conda env.

log_progress "CHECK 1 PASSED: All required executables found."

# ── CHECK 2: HOMER genome installation ────────────────────────────────────────
# We confirm that the requested genome is installed inside the HOMER conda env.
# HOMER requires its own internal genome directory — it cannot use external FASTA
# files unless explicitly configured. If the genome directory is missing, HOMER
# will fail with a confusing error about not finding the genome.

log_progress "CHECK 2: Verifying HOMER genome installation."

homer_genome_dir="${homer_env}/share/homer/data/genomes/${genome}"
# Construct the expected path to the genome directory inside the HOMER conda env.
# ${genome}: the genome label set by the user in modify_this.sh (default: hg38).
# HOMER stores each installed genome in this fixed directory structure.

if [[ ! -d "${homer_genome_dir}" ]]; then
  # -d: true if the path exists and is a directory.
  echo "ERROR: HOMER genome '${genome}' not found at: ${homer_genome_dir}" >&2
  echo "       The genome must be installed inside the HOMER conda environment." >&2
  echo "       Contact the lab administrator to install it." >&2
  exit 1
fi

genome_fa="${homer_genome_dir}/genome.fa"
# The genome FASTA file that HOMER uses for sequence extraction during motif finding.

check_file "${genome_fa}" "HOMER genome FASTA (${genome})"

log_progress "CHECK 2 PASSED: HOMER genome '${genome}' is installed."

# ── CHECK 3: input files ───────────────────────────────────────────────────────
# This job validates exactly one analysis: its input_bed and background_bed.
# The csv fan-out happens in modify_this.sh, which submits one job per CSV row,
# so each job only ever sees a single input/background pair here.

log_progress "CHECK 3: Verifying input files for analysis '${analysis_name}'."

check_file "${input_bed}"      "Input BED file"
check_file "${background_bed}" "Background BED file"

log_progress "CHECK 3 PASSED: Input and background BED files verified."

# ── CHECK 4: output directory writable ────────────────────────────────────────
# We confirm the output directory exists and is writable before HOMER tries to
# write results there. HOMER does not produce a helpful error if it cannot write.

log_progress "CHECK 4: Verifying output directory is writable."

check_dir_writable "${output_dir}" "Output directory"

log_progress "CHECK 4 PASSED: Output directory is writable."

# ── ALL CHECKS PASSED ─────────────────────────────────────────────────────────

log_progress "01_preflight.sh COMPLETE. All preflight checks passed."
log_progress "Proceeding to 02_strip_chr.sh."
