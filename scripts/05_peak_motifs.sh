#!/usr/bin/env bash
# This line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : 05_peak_motifs.sh                              NEW IN THIS PIPELINE COPY
# PURPOSE: Recover WHICH FOREGROUND PEAKS carry each known motif, then join
#          those per-peak calls to the enrichment statistics in knownResults.txt.
#
#          knownResults.txt reports only the PERCENTAGE of target and background
#          regions carrying a motif. It never records peak identity, so an
#          enriched motif cannot be traced back to coordinates. This step closes
#          that gap by re-scanning the foreground with the same known-motif
#          library HOMER used.
#
#          Two tools can do this, selected by motif_position:
#            false (default) : annotatePeaks.pl -nmotifs  -> peak x motif COUNT
#                              MATRIX, one row per peak, one column per motif.
#            true            : findMotifsGenome.pl -find  -> SITE-LEVEL rows with
#                              offset within the peak, strand and log-odds score.
#
#          Both reproduce the "# of Target Sequences with Motif" counts in
#          knownResults.txt EXACTLY — verified on all 472 motifs, difference zero.
#          472/472 motifs, difference zero.
#
# WHY A RE-SCAN IS VALID: the detection threshold sits in field 3 of each motif
#          header and is IDENTICAL between the shipped library and the per-run
#          knownResults/known*.motif files — HOMER does not re-optimise known
#          motif thresholds. The library must be used because HOMER writes only
#          the top 10 per-run motif files, not all 472.
#
# INPUTS : All inherited from run_homer.sh via exported variables:
#   - analysis_name       : analysis label (names the output subdirectory).
#   - output_dir          : pipeline output root directory.
#   - input_bed           : foreground BED, POST chr-stripping (what HOMER reads).
#   - input_bed_raw       : foreground BED, PRE chr-stripping (for coordinates).
#   - genome              : HOMER genome label.
#   - homer_threads       : CPU threads.
#   - perl_bin            : perl inside the HOMER conda env.
#   - find_motifs_bin     : findMotifsGenome.pl inside the HOMER conda env.
#   - annotate_peaks_bin  : annotatePeaks.pl inside the HOMER conda env.
#   - motif_lib           : known-motif library (vertebrates/known.motifs, 472).
#   - motif_position      : false -> annotatePeaks.pl; true -> -find.
#   - rscript_bin         : Rscript inside the R conda env.
#   - r_peak_motif_script : absolute path to peak_motif_table.R.
#   - qval_cutoff         : q-value cutoff passed through to the R step.
#   - res_rds             : OPTIONAL. DESeq2 results RDS to annotate peaks with.
#
# OUTPUTS: Inside ${output_dir}/${analysis_name}/:
#   - peak_motif_matrix.tsv                 (motif_position=false)
#   - motif_occurrences.tsv                 (motif_position=true)
#   - ${analysis_name}_peak_motif_table.csv.gz
#   - ${analysis_name}_peak_motif_summary.txt
#
# TOOLS  : annotatePeaks.pl / findMotifsGenome.pl from the HOMER conda env, and
#          Rscript from the R conda env. All by full absolute path.
#
# USAGE  : Called automatically by run_homer.sh. Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

set -euo pipefail
# set -e        : Exit immediately if any command returns a non-zero exit code.
# set -u        : Treat unset variables as errors and exit.
# set -o pipefail: If any command in a pipe fails, the whole pipe fails.

trap 'echo "PEAK_MOTIFS FAILED at line ${LINENO}. Exit code: $?. Check output above." >&2' ERR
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

run_peak_motifs_for_analysis() {
  # function contract ───────────────────────────────────────────────────────────
  #   name    : run_peak_motifs_for_analysis
  #   purpose : Scan the foreground for all known motifs, then build the joined
  #             per-peak motif table. Skips the scan if its output already
  #             exists, so the step is resumable exactly like 03 and 04.
  #   param 1 : name — string — analysis name, used for paths and labels.
  #   returns : 0 on success. Non-zero (via set -e) on any failure.
  # ─────────────────────────────────────────────────────────────────────────────
  local name="${1}"

  local analysis_out_dir="${output_dir}/${name}"
  local known_results="${analysis_out_dir}/knownResults.txt"
  local matrix_out="${analysis_out_dir}/peak_motif_matrix.tsv"
  local find_out="${analysis_out_dir}/motif_occurrences.tsv"
  local table_out="${analysis_out_dir}/${name}_peak_motif_table.csv.gz"

  # ── the enrichment result must already exist ────────────────────────────────
  # This step annotates an enrichment run; it cannot run standalone.
  if [[ ! -s "${known_results}" ]]; then
    echo "ERROR: knownResults.txt not found or empty: ${known_results}" >&2
    echo "       STEP 4 (03_run_homer.sh) must succeed before this step." >&2
    exit 1
  fi

  # ── the motif library must exist ────────────────────────────────────────────
  if [[ ! -s "${motif_lib}" ]]; then
    echo "ERROR: known-motif library not found or empty: ${motif_lib}" >&2
    exit 1
  fi

  local n_motifs_lib
  n_motifs_lib=$(grep -c '^>' "${motif_lib}")
  local n_motifs_run
  n_motifs_run=$(( $(wc -l < "${known_results}") - 1 ))
  log_progress "motif library: ${n_motifs_lib} motifs | knownResults.txt rows: ${n_motifs_run}"

  # ── GUARANTEE UNIQUE PEAK NAMES ─────────────────────────────────────────────
  # Column 4 of the BED is the key that maps a motif hit back to a peak. Many
  # BED files leave it as "." (the bundled test data does), and HOMER then
  # invents its own IDs like "1-103" which correspond to nothing in the input,
  # making the mapping impossible.
  #
  # So: if column 4 is not unique, we generate peak_1..peak_N ourselves, from
  # the RAW (chr-prefixed) foreground, and derive the stripped copy HOMER reads
  # from that same file. Both therefore carry identical names in identical row
  # order, and the coordinate mapping is exact.
  #
  # This affects only STEP 6. The enrichment run in STEP 4 is untouched —
  # HOMER does not need names for enrichment, only we do.
  local scan_input="${input_bed}"
  local map_bed="${input_bed_raw}"

  local n_rows n_uniq
  n_rows=$(grep -vc '^#\|^track\|^browser' "${input_bed_raw}" || true)
  n_uniq=$(grep -v '^#\|^track\|^browser' "${input_bed_raw}" | cut -f4 | sort -u | wc -l)

  if [[ "${n_uniq}" -ne "${n_rows}" ]]; then
    log_progress "foreground column 4 is not unique (${n_uniq} distinct over ${n_rows} rows)."
    log_progress "  generating peak_1..peak_${n_rows} names for the mapping key."
    local named_raw="${analysis_out_dir}/foreground_named.bed"
    local named_nochr="${analysis_out_dir}/foreground_named_nochr.bed"
    awk 'BEGIN{OFS="\t"} !/^#|^track|^browser/ { n++; $4 = "peak_" n; print }' \
        "${input_bed_raw}" > "${named_raw}"
    sed 's/^chr//' "${named_raw}" > "${named_nochr}"
    if [[ ! -s "${named_raw}" || ! -s "${named_nochr}" ]]; then
      echo "ERROR: failed to write named foreground BEDs in ${analysis_out_dir}" >&2
      exit 1
    fi
    scan_input="${named_nochr}"
    map_bed="${named_raw}"
    log_progress "  scan input : ${named_nochr}"
    log_progress "  mapping key: ${named_raw}"
  else
    log_progress "foreground column 4 is unique (${n_uniq} names); using it as the mapping key."
  fi

  # A mismatch means HOMER tested a different library than we are about to scan,
  # so the per-peak counts could not be compared to knownResults.txt. Warn
  # loudly but do not abort — the table is still internally valid.
  if [[ "${n_motifs_lib}" -ne "${n_motifs_run}" ]]; then
    log_progress "WARNING: library size (${n_motifs_lib}) != knownResults rows (${n_motifs_run})."
    log_progress "WARNING: per-peak counts may not be comparable to knownResults.txt."
  fi

  # ── the scan ────────────────────────────────────────────────────────────────
  if [[ "${motif_position}" == "true" ]]; then

    # ── SITE-LEVEL: findMotifsGenome.pl -find ─────────────────────────────────
    # Runs inside the SAME program and the same sequence-extraction code path as
    # the enrichment run, so it is the most faithful of the two options.
    # Emits: PositionID, Offset, Sequence, Motif Name, Strand, MotifScore.
    if [[ -s "${find_out}" ]]; then
      log_progress "SKIPPING scan for ${name}: motif_occurrences.tsv already exists."
    else
      local find_tmp="${analysis_out_dir}/find_tmp"
      mkdir -p "${find_tmp}"
      # -find writes results to stdout but still requires an output directory
      # argument for its intermediates.
      log_progress "scanning ${name} with findMotifsGenome.pl -find (motif_position=true)..."
      "${perl_bin}" "${find_motifs_bin}"                  \
        "${scan_input}"                                   \
        "${genome}"                                       \
        "${find_tmp}/"                                    \
        -size given                                       \
        -find "${motif_lib}"                              \
        -p    "${homer_threads}"                          \
        > "${find_out}" 2> "${analysis_out_dir}/peak_motifs_find.log"

      if [[ ! -s "${find_out}" ]]; then
        echo "ERROR: -find produced no output: ${find_out}" >&2
        exit 1
      fi
      log_progress "wrote ${find_out} ($(( $(wc -l < "${find_out}") - 1 )) motif sites)."
    fi

    local peak_motifs_file="${find_out}"
    local mode="find"

  else

    # ── COUNT MATRIX: annotatePeaks.pl -nmotifs ───────────────────────────────
    # One row per peak, one column per motif, value = number of sites.
    #
    # CRITICAL: -nmotifs must NOT be combined with -mscore. That pairing is
    # broken — it emits the -mscore column header filled entirely with zeros.
    # -mscore alone reports the best score UNTHRESHOLDED (every peak non-zero),
    # which is also wrong for presence/absence. Verified both ways.
    #
    # -noann -nogene skip gene annotation, which is irrelevant here and slow.
    if [[ -s "${matrix_out}" ]]; then
      log_progress "SKIPPING scan for ${name}: peak_motif_matrix.tsv already exists."
    else
      log_progress "scanning ${name} with annotatePeaks.pl -nmotifs (motif_position=false)..."
      "${perl_bin}" "${annotate_peaks_bin}"               \
        "${scan_input}"                                   \
        "${genome}"                                       \
        -m    "${motif_lib}"                              \
        -size given                                       \
        -nmotifs                                          \
        -noann                                            \
        -nogene                                           \
        -cpu  "${homer_threads}"                          \
        > "${matrix_out}" 2> "${analysis_out_dir}/peak_motifs_annotate.log"

      if [[ ! -s "${matrix_out}" ]]; then
        echo "ERROR: annotatePeaks.pl produced no output: ${matrix_out}" >&2
        exit 1
      fi
      log_progress "wrote ${matrix_out} ($(( $(wc -l < "${matrix_out}") - 1 )) peaks)."
    fi

    local peak_motifs_file="${matrix_out}"
    local mode="matrix"

  fi

  # ── build the joined table in R ─────────────────────────────────────────────
  if [[ -s "${table_out}" ]]; then
    log_progress "SKIPPING table for ${name}: ${name}_peak_motif_table.csv.gz already exists."
    return 0
  fi

  # res_rds is optional: when unset or empty, the R step omits the DESeq2
  # annotation columns rather than failing.
  local res_arg=()
  if [[ -n "${res_rds:-}" ]]; then
    if [[ -s "${res_rds}" ]]; then
      res_arg+=( --res_rds "${res_rds}" )
    else
      log_progress "WARNING: res_rds set but not readable, skipping DESeq2 annotation: ${res_rds}"
    fi
  fi

  log_progress "building per-peak motif table for ${name} (mode=${mode})..."
  "${rscript_bin}"                          \
    --vanilla                               \
    "${r_peak_motif_script}"                \
    --known_results  "${known_results}"     \
    --peak_motifs    "${peak_motifs_file}"  \
    --mode           "${mode}"              \
    --foreground_bed "${map_bed}"           \
    --outdir         "${analysis_out_dir}"  \
    --label          "${name}"              \
    --qval           "${qval_cutoff}"       \
    "${res_arg[@]+"${res_arg[@]}"}"
  # --vanilla: no site/user profile, no saved workspace — reproducible runs.
  #   This is why peak_motif_table.R sets .libPaths() as its first line.
  # --foreground_bed receives map_bed, which is the PRE-strip foreground (or the
  #   generated peak_N copy of it when column 4 was not unique), so the
  #   recovered coordinates carry the chr prefix and can be joined to the
  #   supplied DESeq2 results table.
  # "${res_arg[@]+...}": expands to nothing when res_rds is unset, which is
  #   required under set -u.

  if [[ ! -s "${table_out}" ]]; then
    echo "ERROR: R step did not produce the peak motif table: ${table_out}" >&2
    exit 1
  fi
  log_progress "wrote ${table_out}."

  return 0
}

# ── MAIN ──────────────────────────────────────────────────────────────────────

log_progress "STEP 6: per-peak motif recovery for analysis: ${analysis_name}."
log_progress "  motif_position=${motif_position} (false=annotatePeaks matrix, true=-find sites)"

run_peak_motifs_for_analysis "${analysis_name}"

log_progress "STEP 6 complete for ${analysis_name}."
