#!/usr/bin/env bash
# this line tells the operating system to run this script using bash,
# found wherever bash lives on this system (portable across machines).

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : modify_this.sh
# PURPOSE: the single user-facing configuration file for the Bunina Lab HOMER
#          TF motif enrichment pipeline. set your parameters here and run this
#          script — everything else is handled automatically.
#
#          this file holds ALL user parameters and the fixed lab configuration,
#          then dispatches the actual SLURM submission to the helper script
#          submit_homer_job.sh:
#            single mode : the helper is called once with this analysis's values.
#            csv mode    : the helper is called once PER ROW of the CSV, so each
#                          comparison becomes its own independent SLURM job and
#                          all rows run in parallel under SLURM fair-share.
#
#          in both modes every job is a single-analysis job — run_homer.sh and
#          its subscripts never see "csv mode". the per-row fan-out happens
#          entirely here, on the login node, before anything is submitted.
#
# USAGE  :
#   1. change into the pipeline directory:
#        cd /path/to/bunina_lab_homer_motif_pipeline
#
#   2. open this file and fill in your parameters below.
#
#   3. always do a dry run first:
#        set dryRun=true, then run:
#        bash modify_this.sh
#
#   4. if the dry run output looks correct, set dryRun=false and run:
#        bash modify_this.sh
#
#   this script submits one SLURM job per analysis automatically.
#   do NOT submit this script itself with sbatch — run it with bash only.
#   the heavy computation is always sent to a compute node via sbatch internally.
#
# OUTPUTS: results are written to ${output_dir}, one subdirectory per analysis.
#
# NOTES  :
#   - the pipeline supports two input modes (see INPUT MODE section below):
#       single : one input BED + one background BED, set as variables here.
#       csv    : multiple analyses defined in a CSV file — one job submitted each.
#   - do NOT edit any file other than this one.
#   - do NOT change anything in the DO NOT CHANGE sections.
# ══════════════════════════════════════════════════════════════════════════════

##############################################################
# DO NOT CHANGE BELOW THIS LINE                             #
##############################################################

# ── PIPELINE DIRECTORY ───────────────────────────────────────────────────────
# we capture the directory containing THIS SCRIPT as the pipeline root, derived
# from ${BASH_SOURCE[0]} rather than ${PWD}.
#
# CHANGED FROM THE ORIGINAL PIPELINE: the original used pipeline_dir="${PWD}",
# which silently pointed at the wrong location unless the user remembered to cd
# into the pipeline directory first. Deriving from BASH_SOURCE removes that
# failure mode.
#
# NOTE: BASH_SOURCE does NOT survive sbatch -- SLURM copies the submitted script
# to a per-job spool directory, so it would resolve there. The guard below
# catches that, and it is also why running this with sbatch is refused.

pipeline_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# BASH_SOURCE[0]: path to this script as invoked. dirname gives its directory,
# and the cd/pwd round-trip resolves it to an absolute, symlink-free path.

# ── PROJECT DIRECTORY ────────────────────────────────────────────────────────
# the project root, two levels above the pipeline folder:
#   <project>/pipelines/<this pipeline>/modify_this.sh
# RELATIVE paths in comparisons.csv are resolved against this, so the manifest
# never needs to hardcode an absolute project path. That is what left the
# original pipeline's comparisons.csv pointing at a different project directory
# (bulk_atac_analysis/15_04_25) after the folder was copied.

project_dir="$(cd "${pipeline_dir}/../.." && pwd)"

##############################################################
# SECTION 1 — ALWAYS CHANGE THESE                           #
##############################################################

# BOOLEAN. set to true to print what the pipeline would do without running it.
# always do a dry run first to verify paths and parameters before real execution.
dryRun=true

# STRING. your email address for SLURM job notifications.
# you will receive an email when each job starts, ends, or fails.
email="yusufenes.kazci@mdc-berlin.de"

# BOOLEAN. set to true to automatically generate R dot plot figures after HOMER
# completes. one PDF and one PNG figure are produced per analysis, inside the
# same job that ran HOMER for that analysis.
# set to false to skip figure generation — HOMER results will still be produced.
# the R plotting script (how_to_plot_results.R) is always available in the
# pipeline directory regardless of this setting, for interactive use.
figures_in_r=true

# ── INPUT MODE ───────────────────────────────────────────────────────────────
# choose how you provide input and background regions.
# set input_mode to either "single" or "csv" — not both.
#
#   single : fill in analysis_name, input_bed, and background_bed below.
#            use this when you have one comparison to run.
#            one SLURM job is submitted.
#
#   csv    : provide a path to a CSV file listing multiple analyses.
#            use this when you have several comparisons to run.
#            ONE SLURM JOB IS SUBMITTED PER ROW — all rows run in parallel.
#            CSV format — three columns, with header:
#              analysis_name,input_bed,background_bed
#              my_comparison,/path/to/input.bed,/path/to/background.bed
#              stroke_vs_ctrl,/path/to/stroke.bed,/path/to/ctrl.bed
#            analysis_name must contain only letters, numbers, and underscores.
#            input_bed and background_bed must be absolute paths.
# ─────────────────────────────────────────────────────────────────────────────

input_mode="single"
# set to "single" or "csv". controls which variables below are used.

# ── SINGLE MODE PARAMETERS (used only when input_mode="single") ──────────────

analysis_name="TEST"
# short label for this analysis. used to name the output subdirectory.
# use only letters, numbers, and underscores — no spaces or special characters.
# example: "stroke_24h_up" or "treated_vs_control"

input_bed="${pipeline_dir}/test_data/example_input.bed" # input_bed="${pipeline_dir}/test_data/example_input.bed"

# absolute path to your BED file of input (foreground) chromatin regions.
# these are the regions you want to test for TF motif enrichment.
# example: open chromatin peaks in your condition of interest.
# chr prefix handling: automatically detected and stripped if present,
# because HOMER's hg38 genome uses Ensembl-style naming (no chr prefix).

background_bed="${pipeline_dir}/test_data/example_background.bed" # background_bed="${pipeline_dir}/test_data/example_background.bed"

# absolute path to your BED file of background chromatin regions.
# these are the regions used as reference for the enrichment test.
# example: all open chromatin peaks in the experiment, regardless of condition.
# must use the same coordinate system as input_bed.

# ── CSV MODE PARAMETERS (used only when input_mode="csv") ────────────────────

input_csv="${pipeline_dir}/comparisons.csv" # input_csv="${pipeline_dir}/test_data/example_comparisons.csv"

# absolute path to a CSV file defining multiple analyses.
# CSV must have a header row and three columns:
#   analysis_name,input_bed,background_bed
# see INPUT MODE section above for format details.
# this variable is ignored when input_mode="single".

##############################################################
# SECTION 2 — CHANGE ONLY IF YOU HAVE A REASON              #
##############################################################

# STRING. absolute path to the output directory.
# results will be written here, one subdirectory per analysis_name.
# default: a folder called "homer_output" inside the pipeline directory.
# CHANGED FROM THE ORIGINAL: ${pipeline_dir} instead of ${PWD}, for the same
# reason as the pipeline_dir change above.
output_dir="${pipeline_dir}/homer_output"

# ── NEW IN THIS PIPELINE COPY ────────────────────────────────────────────────

# BOOLEAN. run HOMER's de novo motif discovery in addition to known motifs.
#   false -> "-nomotif" is appended: known-motif enrichment only. MUCH faster.
#   true  -> de novo discovery runs at lengths 8/10/12, as the original
#            pipeline always did. Substantially slower (hours, not minutes).
#
# NOTE this default DIFFERS from the original pipeline, which always ran de novo
# because it never passed -nomotif. knownResults.txt is unaffected by this
# switch. This was verified byte-for-byte on a 1,523 vs 80,463 peak run.
# default: false.
de_novo=false

# BOOLEAN. which tool produces the per-peak motif output in STEP 6.
#   false -> annotatePeaks.pl -nmotifs : a peak x motif COUNT MATRIX.
#            One row per foreground peak, one column per known motif, the value
#            being the number of motif sites in that peak. Fast (~15 s).
#   true  -> findMotifsGenome.pl -find : SITE-LEVEL OCCURRENCES.
#            One row per motif site, with offset within the peak, strand and
#            log-odds score. Slower (~65 s) but tells you where in the peak.
#
# Both reproduce the "# of Target Sequences with Motif" counts in
# knownResults.txt exactly (472/472 motifs, verified).
# default: false.
motif_position=false

# STRING. OPTIONAL. path to a DESeq2 results RDS whose `region` column uses the
# "chr-start-end" convention. When set, the per-peak motif table gains
# baseMean, log2FoldChange, padj, annotation and distanceToTSS for every peak,
# so an enriched motif can be read directly against this project's own
# differential-accessibility statistics.
#
# May be absolute, or RELATIVE to the project directory. Leave as "" to skip.
# default: "" (no annotation).
res_rds=""

# INTEGER. number of CPU threads to give HOMER for motif finding.
# must not exceed the number of CPUs requested in the SLURM job (homer_threads
# is passed directly to findMotifsGenome.pl via -p).
# in csv mode this value applies to EACH per-row job independently.
# default: 4. increase if you have large BED files.
homer_threads=4

# STRING. reference genome for HOMER motif finding.
# default: hg38 — Ensembl GRCh38, bundled with HOMER 5.1 (bioconda).
# chromosome naming in this genome: Ensembl-style, no chr prefix (1, 2, X, Y).
# change only if working with a different organism installed in the HOMER env.
genome="hg38"

# INTEGER. number of top motifs to show in the dot plot figure.
# motifs are ranked by -log10(p-value) — most significant shown first.
# default: 30.
top_n=30

# FLOAT. q-value cutoff for significance filtering in the dot plot.
# only motifs with q-value below this threshold are shown.
# if no motifs pass this cutoff, the top top_n motifs by p-value are shown
# instead with a warning label on the plot.
# default: 0.05.
qval_cutoff=0.05

##############################################################
# DO NOT CHANGE BELOW THIS LINE                             #
#############################################################

# ── CONDA ENVIRONMENT AND TOOL PATHS ─────────────────────────────────────────
# the HOMER conda environment is maintained centrally by the lab.
# users never install or modify it. all tool calls use full absolute paths
# derived from this single variable so nothing depends on PATH or conda activate.

homer_env="/fast/AG_Bunina/software_2/conda_envs/homer_env"
# absolute path to the shared HOMER conda environment.
# this environment contains HOMER 5.1 (bioconda) with hg38 v7.0 installed.
# do not change this unless the environment has been moved or recreated.

perl_bin="${homer_env}/bin/perl"
# absolute path to the perl binary inside the HOMER conda environment.
# we always use this perl — never the system perl — to ensure HOMER's
# perl module dependencies are correctly resolved from the conda environment.

find_motifs_bin="${homer_env}/bin/findMotifsGenome.pl"
# absolute path to the findMotifsGenome.pl script inside the HOMER conda env.
# called via ${perl_bin} to guarantee the correct perl interpreter is used.

annotate_peaks_bin="${homer_env}/bin/annotatePeaks.pl"
# NEW IN THIS COPY. absolute path to annotatePeaks.pl inside the HOMER conda env.
# used by STEP 6 to build the peak x motif count matrix when motif_position=false.
# called via ${perl_bin}, exactly as findMotifsGenome.pl is.

motif_lib="${homer_env}/share/homer/data/knownTFs/vertebrates/known.motifs"
# NEW IN THIS COPY. the known-motif library STEP 6 scans for.
# This is the SAME library findMotifsGenome.pl uses for hg38 (-mset defaults to
# vertebrates), and it contains exactly 472 motifs — matching the 472 rows of
# knownResults.txt one-for-one. The per-run knownResults/known*.motif files
# cannot be used instead: HOMER writes only the top 10 of them.
#
# Detection thresholds live in field 3 of each motif header and are IDENTICAL
# between this library and the run output (HOMER does not re-optimise known
# motif thresholds), which is why a re-scan reproduces the run's counts exactly.

r_plot_env="/fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env"
# absolute path to the dedicated R conda environment for figure generation.
# contains R 4.5.3 with ggplot2, dplyr, stringr, readr, glue, optparse.
# do not change this unless the environment has been moved or recreated.

rscript_bin="${r_plot_env}/bin/Rscript"
# absolute path to the Rscript binary inside the R plot conda environment.
# always called with full path — never relies on PATH resolution.

r_script="${pipeline_dir}/scripts/homer_motif_dotplot.R"
# absolute path to the R plotting script inside the pipeline scripts directory.
# called by 04_plot_results.sh for each analysis when figures_in_r=true.

r_peak_motif_script="${pipeline_dir}/scripts/peak_motif_table.R"
# NEW IN THIS COPY. absolute path to the peak-motif table builder.
# called by 05_peak_motifs.sh after the HOMER scan, to join the per-peak motif
# calls to the knownResults.txt significance columns and to this project's
# DESeq2 statistics.

# ── HELPER SUBMISSION SCRIPT ─────────────────────────────────────────────────
# the helper that performs the actual SLURM submission for ONE analysis.
# it receives the three per-analysis values as positional arguments, exports
# them together with the fixed configuration above, and calls sbatch once.
# we call it directly in single mode, and once per CSV row in csv mode.

submit_helper="${pipeline_dir}/submit_homer_job.sh"
# full path to the helper script. must exist inside the pipeline directory.

# ── INVOCATION GUARD ─────────────────────────────────────────────────────────
# THE FIRST PREFLIGHT CHECK, and the last thing before any filesystem write.
# It runs AHEAD of the input validations below on purpose: those would catch a
# lone copy too, but with a misleading message ("helper script not found")
# instead of naming the real problem. Kept out of the configuration area at the
# top of the file so that what you edit stays at the top.
#
# WHY A cwd CHECK WHEN pipeline_dir COMES FROM BASH_SOURCE. Strictly, condition 2
# is not needed here: a wrong current directory still resolves correctly. It is
# enforced anyway so that the rule is THE SAME FOR EVERY PIPELINE IN THE GROUP --
# run it with bash, from inside its own folder. A uniform contract becomes a
# habit; a per-pipeline exception has to be looked up, and the exception is what
# bites when someone moves between pipelines.
#
# The decision is filesystem-only. No SLURM_* variable decides pass/fail:
# SLURM_JOB_ID is set in interactive JupyterLab sessions too, and
# SLURM_JOB_NAME can never equal the script's basename under sbatch because
# SLURM renames the spool copy to "slurm_script". Both were verified wrong on
# live submissions. The environment only selects the WORDING of the error.
#
# SENTINEL = run_homer.sh. Chosen from a write inventory, not intuition: this
# script writes exactly three things -- mkdir "${output_dir}", mkdir
# "${stripped_dir}", and the *.nochr.bed files -- and never touches
# run_homer.sh, submit_homer_job.sh or scripts/. A sentinel this script could
# create would let a directory polluted by one bad run pass on the next attempt.
#
# CDPATH= : with CDPATH set, `cd` echoes its destination into the command
#           substitution and corrupts script_dir.
# cd -P / pwd -P on BOTH sides: `cd; pwd` resolves symlinks but $PWD does not,
#           so reaching the folder via a symlink would give a false mismatch.
# -z      : a failed cd or an unset BASH_SOURCE[0] would otherwise yield an
#           empty path and a nonsense message.
# --      : tolerates a path beginning with "-".
script_dir="$(CDPATH= cd -P -- "$(dirname -- "${BASH_SOURCE[0]}")" 2>/dev/null && pwd -P)"
script_name="$(basename -- "${BASH_SOURCE[0]}")"

# 1. Is this an intact pipeline folder? Catches BOTH sbatch (the spool copy has
#    no siblings) and a lone copy of this script edited somewhere else.
if [[ -z "${script_dir}" || ! -f "${script_dir}/run_homer.sh" ]]; then
  # Wording only. Detect sbatch by the SPOOL COPY, not by any SLURM_* variable.
  if [[ "${script_dir}" == /var/spool/* || "${script_name}" == "slurm_script" ]]; then
    # NOTE the literal filename: under sbatch ${script_name} is "slurm_script",
    # so using it here would name a file the user does not have.
    echo "ERROR: this script was submitted with sbatch." >&2
    echo "       It only prepares the configuration and submits the real job itself." >&2
    echo "       Run it as:  bash modify_this.sh" >&2
  else
    echo "ERROR: ${script_dir:-<unknown>} is not a pipeline folder (run_homer.sh missing)." >&2
    echo "       Run this script from inside an intact pipeline directory." >&2
  fi
  # A bare `exit` in a SOURCED script kills the caller's shell.
  return 1 2>/dev/null || exit 1
fi

# 2. Did the user cd in? Required for consistency with every other pipeline in
#    the group, even though pipeline_dir above would have resolved regardless.
if [[ "$(pwd -P)" != "${script_dir}" ]]; then
  echo "ERROR: you are in $(pwd -P)" >&2
  echo "       cd into the pipeline folder first:  cd ${script_dir}" >&2
  return 1 2>/dev/null || exit 1
fi
# ── END INVOCATION GUARD ─────────────────────────────────────────────────────

# ── INPUT VALIDATION ─────────────────────────────────────────────────────────
# we validate input_mode before doing anything else.
# an invalid mode would cause silent misbehavior downstream.

if [[ "${input_mode}" != "single" && "${input_mode}" != "csv" ]]; then
  # [[ ... ]]: bash conditional expression.
  # !=: string inequality test.
  # &&: logical AND — both conditions must be true to enter this block.
  echo "ERROR: input_mode must be \"single\" or \"csv\". got: \"${input_mode}\"" >&2
  # >&2: redirect error message to stderr so it appears in error logs.
  exit 1
  # exit 1: terminate with non-zero code, signaling failure.
fi

# we confirm the helper script exists before attempting to call it.
# without this, a missing helper would fail with a confusing "command not found".
if [[ ! -f "${submit_helper}" ]]; then
  # -f: true if the path exists and is a regular file.
  echo "ERROR: helper script not found: ${submit_helper}" >&2
  exit 1
fi

# in csv mode we confirm the CSV file exists now, on the login node, so a
# missing CSV fails immediately rather than after queueing nothing.
if [[ "${input_mode}" == "csv" && ! -f "${input_csv}" ]]; then
  # -f: true if the path exists and is a regular file.
  echo "ERROR: input_csv not found: ${input_csv}" >&2
  exit 1
fi

# ── OUTPUT DIRECTORY ─────────────────────────────────────────────────────────
# we create the output directory now so the SLURM jobs do not have to.
# mkdir -p: create directory and all missing parents; do not fail if it exists.

mkdir -p "${output_dir}"

# ── CHR-PREFIX STRIPPING (login node, once per unique BED) ────────────────────
# HOMER's hg38 genome uses Ensembl-style chromosome naming (1, 2, X) with no
# chr prefix. BED files that use UCSC-style naming (chr1, chr2) must be stripped
# before findMotifsGenome.pl is called.
#
# We do ALL stripping here, on the login node, BEFORE any job is submitted —
# not inside the jobs. The reason is the shared-background case: this CSV reuses
# the same background BED across several rows (e.g. the A82 background appears in
# four rows). If each job stripped its own files, multiple parallel jobs would
# race to write the same _nochr.bed and could corrupt it. Stripping once here,
# sequentially, removes that race entirely and avoids redundant work.
#
# Stripped files are written into ${output_dir}/stripped_beds/ — never next to
# the source BEDs — so your original data directory is left untouched and does
# not even need to be writable.

stripped_dir="${output_dir}/stripped_beds"
# directory holding all chr-stripped BED files for this run.

mkdir -p "${stripped_dir}"
# create it now so the strip function can write into it.

export stripped_dir
# export so the helper/job environment can reference it if needed.

# function contract ───────────────────────────────────────────────────────────
#   name      : resolve_manifest_path
#   purpose   : NEW IN THIS COPY. Turn a manifest path into an absolute path.
#               Absolute paths (leading /) are returned unchanged. RELATIVE paths
#               are resolved against ${project_dir}, so comparisons.csv can be
#               written portably and survives the pipeline folder being copied
#               between projects — the failure that left the original pipeline's
#               manifest pointing at bulk_atac_analysis/15_04_25.
#   param 1   : raw_path — string — absolute or project-relative path.
#   returns   : echoes the absolute path to stdout. Errors to stderr.
#   assumes   : nothing; existence is checked by detect_and_strip_chr downstream.
# ─────────────────────────────────────────────────────────────────────────────
resolve_manifest_path() {

  local raw_path="${1}"
  # arg 1: the path exactly as it appeared in the manifest.

  if [[ "${raw_path}" == /* ]]; then
    # already absolute — return unchanged.
    echo "${raw_path}"
  else
    # project-relative — prefix with the project root.
    echo "${project_dir}/${raw_path}"
  fi
}

# function contract ───────────────────────────────────────────────────────────
#   name      : detect_and_strip_chr
#   purpose   : Inspect a BED file's first data line to detect whether chromosome
#               names carry the chr prefix. If they do, write a stripped copy into
#               ${stripped_dir} and echo its path. If they do not, echo the
#               original path unchanged. The original file is never modified.
#               Stripping is idempotent: if the stripped copy already exists from
#               an earlier call in THIS run (same source reused across rows), it is
#               reused rather than rewritten.
#   param 1   : bed_path — string — absolute path to the source BED file.
#   returns   : echoes the final path (original or stripped) to stdout. All log
#               messages go to stderr so they never contaminate the echoed path.
#   assumes   : bed_path exists and is non-empty (we check and error if not).
# ─────────────────────────────────────────────────────────────────────────────
detect_and_strip_chr() {

  local bed_path="${1}"
  # arg 1: absolute path to the source BED file to inspect.

  if [[ ! -s "${bed_path}" ]]; then
    # -s: true if the file exists and is non-empty. fail early and clearly here,
    # on the login node, rather than deep inside a queued job.
    echo "ERROR: BED file not found or empty: ${bed_path}" >&2
    exit 1
  fi

  # extract the first non-comment, non-header data line to inspect column 1.
  local first_line
  first_line=$(grep -v '^#\|^track\|^browser' "${bed_path}" | head -1)
  # grep -v '^#\|^track\|^browser': drop BED comment and UCSC header lines.
  # head -1: keep only the first remaining (data) line.
  # $(...): capture that line as a string.

  if [[ -z "${first_line}" ]]; then
    # -z: true if empty — the file has no usable data lines.
    echo "ERROR: BED file contains no data lines: ${bed_path}" >&2
    exit 1
  fi

  local chrom
  chrom=$(echo "${first_line}" | awk '{print $1}')
  # awk '{print $1}': print the first whitespace-delimited field — the chromosome.

  if [[ "${chrom}" == chr* ]]; then
    # chr*: glob — true if the chromosome name begins with "chr" (UCSC-style).

    # build a collision-proof stripped filename. two source BEDs in different
    # directories could share a basename, so we prefix the basename with a short
    # hash of the full source path to keep stripped copies distinct.
    local src_hash
    src_hash=$(echo "${bed_path}" | md5sum | cut -c1-8)
    # md5sum: hash the full path. cut -c1-8: take the first 8 hex characters.
    # this disambiguates same-named files from different source directories.

    local base
    base=$(basename "${bed_path}" .bed)
    # basename ... .bed: the filename without directory and without the .bed suffix.

    local nochr_path="${stripped_dir}/${base}_${src_hash}_nochr.bed"
    # final stripped path inside ${stripped_dir}, e.g.
    # .../stripped_beds/NPC_LSD1C_A82_background_regions_1a2b3c4d_nochr.bed

    if [[ -s "${nochr_path}" ]]; then
      # already stripped earlier in this run (shared background reused) — reuse it.
      echo "  reuse stripped: ${bed_path} -> ${nochr_path}" >&2
    else
      sed 's/^chr//' "${bed_path}" > "${nochr_path}"
      # sed 's/^chr//': delete a leading "chr" from the start of each line.
      # > : write the result to the stripped path. source is left untouched.

      if [[ ! -s "${nochr_path}" ]]; then
        # -s: confirm the stripped file is non-empty before trusting it.
        echo "ERROR: stripped BED is empty after sed: ${nochr_path}" >&2
        exit 1
      fi
      echo "  stripped chr  : ${bed_path} -> ${nochr_path}" >&2
    fi

    echo "${nochr_path}"
    # echo the stripped path to stdout — this is the function's return value.

  else
    # chromosome name does not start with chr — already Ensembl-style. use as-is.
    echo "  no chr prefix : ${bed_path} (used as-is)" >&2
    echo "${bed_path}"
    # echo the original path unchanged.
  fi
}

# ── EXPORT FIXED CONFIGURATION ───────────────────────────────────────────────
# we export everything that is identical across all analyses so the helper
# (and, through it, the SLURM job) inherits it. the three PER-ANALYSIS values
# (analysis_name, input_bed, background_bed) are NOT exported here — they are
# passed to the helper as positional arguments instead, so each csv row can
# carry its own values without clobbering.

# NEW IN THIS COPY: res_rds may be given project-relative; resolve it here, once,
# before export, so the job receives an absolute path (or an empty string).
if [[ -n "${res_rds}" ]]; then
  res_rds=$(resolve_manifest_path "${res_rds}")
fi

export pipeline_dir project_dir output_dir genome homer_threads email \
       homer_env perl_bin find_motifs_bin annotate_peaks_bin motif_lib \
       figures_in_r top_n qval_cutoff \
       de_novo motif_position res_rds \
       r_plot_env rscript_bin r_script r_peak_motif_script
# export: mark these variables for inheritance by the helper and the SLURM job.
# NEW IN THIS COPY: project_dir, annotate_peaks_bin, motif_lib, de_novo,
# motif_position, r_peak_motif_script. These MUST be exported — run_homer.sh
# uses "set -u", so an unexported variable aborts the job on first reference.

# ── DRY RUN ──────────────────────────────────────────────────────────────────
# if dryRun=true, print a summary of what would run and exit without submitting.
# this lets the user verify all paths and parameters before real execution.
# in csv mode we additionally list every row that WOULD be submitted as its
# own job, so the user sees exactly how many jobs will be created.

if [[ "${dryRun}" == "true" ]]; then

  # ── dry-run transcript ──────────────────────────────────────────────────────
  # Every dry run is saved to its own TIMESTAMPED file, so a later dry run never
  # overwrites an earlier one. Dry runs are how a configuration is checked before
  # a real submission, which makes them worth keeping: the transcript records the
  # exact resolved paths and parameters at that moment.
  #
  # Same directory and naming style as the real-run logs
  # (${output_dir}/logs/pipeline_run_<name>_<stamp>.log), so both sit together.
  # ${output_dir} already exists by this point -- it is created further up.
  # The $$ (process ID) suffix is NOT decoration. A plain seconds-resolution
  # stamp collides when two dry runs happen in the same second -- verified: three
  # consecutive runs produced only two files, the third having silently
  # overwritten the second. $$ differs for every invocation, so it cannot happen.
  dryrun_log="${output_dir}/logs/dryrun_$(date +%Y%m%d_%H%M%S)_$$.log"
  mkdir -p "${output_dir}/logs"

  # The body is wrapped in { } and piped to tee, so the transcript goes to the
  # screen AND the file. `exit 0` is deliberately placed AFTER the closing brace:
  # a pipeline runs its left-hand side in a SUBSHELL, so an exit inside would
  # terminate only that subshell and let the script carry on into the submission
  # block -- turning a dry run into a real one.
  {

  echo ""
  echo "════════════════════════════════════════════════════════════════"
  echo "  DRY RUN — no jobs submitted. review the settings below."
  echo "════════════════════════════════════════════════════════════════"
  echo ""
  echo "  timestamp      : $(date '+%Y-%m-%d %H:%M:%S')"
  echo "  pipeline_dir   : ${pipeline_dir}"
  echo "  input_mode     : ${input_mode}"
  echo "  output_dir     : ${output_dir}"
  echo "  genome         : ${genome}"
  echo "  homer_threads  : ${homer_threads}"
  echo "  figures_in_r   : ${figures_in_r}"
  echo "  top_n          : ${top_n}"
  echo "  qval_cutoff    : ${qval_cutoff}"
  echo "  email          : ${email}"
  echo "  submit_helper  : ${submit_helper}"
  echo ""
  echo "  --- NEW IN THIS PIPELINE COPY ---"
  echo "  de_novo        : ${de_novo}    $( [[ "${de_novo}" == "true" ]] \
        && echo '(de novo discovery ON - slow, hours)' \
        || echo '(known motifs only, -nomotif - fast)' )"
  echo "  motif_position : ${motif_position}    $( [[ "${motif_position}" == "true" ]] \
        && echo '(-find: site-level positions)' \
        || echo '(annotatePeaks: peak x motif count matrix)' )"
  echo "  motif_lib      : ${motif_lib}"
  echo "                   ($(grep -c '^>' "${motif_lib}" 2>/dev/null || echo '?') motifs)"
  echo "  res_rds        : ${res_rds:-<none - no DESeq2 annotation>}"
  if [[ -n "${res_rds}" && ! -s "${res_rds}" ]]; then
    echo "                   WARNING: res_rds not found or empty"
  fi
  echo ""

  if [[ "${input_mode}" == "single" ]]; then

    echo "  one job would be submitted:"
    echo "    analysis_name  : ${analysis_name}"
    echo "    input_bed      : ${input_bed}"
    echo "    background_bed : ${background_bed}"
    echo ""

  else
    # csv mode: enumerate every data row that would become a job.

    echo "  input_csv      : ${input_csv}"
    echo ""
    echo "  the following jobs would be submitted (one per CSV row):"
    echo ""

    row_number=0
    # we track the row number purely for a readable dry-run listing.

    while IFS=',' read -r analysis_name_csv input_bed_csv background_bed_csv; do
      # IFS=',': split each line on commas into three fields.
      # read -r: treat backslash as a literal character — paths read verbatim.

      row_number=$(( row_number + 1 ))
      # $(( ... )): bash arithmetic — increment the row counter.

      # strip surrounding whitespace from each field so the listing is clean.
      analysis_name_csv="${analysis_name_csv// /}"
      input_bed_csv="${input_bed_csv// /}"
      background_bed_csv="${background_bed_csv// /}"
      # ${var// /}: parameter expansion replacing all spaces with nothing.

      # NEW IN THIS COPY: resolve project-relative paths so the dry run shows
      # the SAME absolute paths the real submission will use. Without this the
      # dry run would display the raw manifest text and hide a resolution error.
      input_bed_csv=$(resolve_manifest_path "${input_bed_csv}")
      background_bed_csv=$(resolve_manifest_path "${background_bed_csv}")

      echo "    [row ${row_number}] ${analysis_name_csv}"
      echo "                 input      : ${input_bed_csv}"
      echo "                 background : ${background_bed_csv}"
      # flag missing files at dry-run time rather than at submission time.
      [[ -s "${input_bed_csv}" ]]      || echo "                 WARNING: input not found or empty"
      [[ -s "${background_bed_csv}" ]] || echo "                 WARNING: background not found or empty"

    done < <(tail -n +2 "${input_csv}")
    # done < <(...): process substitution — feed tail's output as the loop's stdin.
    # tail -n +2: skip the header line; emit only data rows.
    # process substitution (not a pipe) keeps row_number visible after the loop.

    echo ""
    echo "  total jobs that would be submitted: ${row_number}"
    echo ""
  fi

  echo "  if everything looks correct, set dryRun=false and re-run:"
  echo "    bash modify_this.sh"
  echo ""
  echo "════════════════════════════════════════════════════════════════"
  echo ""

  } 2>&1 | tee "${dryrun_log}"

  # Outside the brace group on purpose -- see the note above. Printed after the
  # tee so the path is the last thing on screen, and NOT inside the transcript,
  # where a file naming itself would be noise.
  echo "  dry-run transcript saved to:"
  echo "    ${dryrun_log}"
  echo ""

  exit 0
  # exit 0: terminate with zero code (success) — dry run completed normally.

fi

# ── SUBMIT ───────────────────────────────────────────────────────────────────
# real run. we dispatch to the helper: once in single mode, once per row in csv
# mode. the helper performs the sbatch call and prints the SLURM job ID.

echo "submitting HOMER motif pipeline to SLURM..."
echo "  input_mode  : ${input_mode}"
echo "  output      : ${output_dir}"
echo "  figures_in_r: ${figures_in_r}"
echo "  monitor progress: squeue -u \${USER}"
echo "  log files will appear at: ${output_dir}/logs/ after jobs start."
echo ""

if [[ "${input_mode}" == "single" ]]; then

  # single mode: one analysis, one helper call, one job.
  # strip chr prefixes (if any) on the login node first, then pass the FINAL
  # paths to the helper. the job never strips anything itself.
  # NEW IN THIS COPY: resolve project-relative paths to absolute.
  input_bed=$(resolve_manifest_path "${input_bed}")
  background_bed=$(resolve_manifest_path "${background_bed}")

  echo "  resolving chr prefixes for single analysis..."
  input_bed_final=$(detect_and_strip_chr "${input_bed}")
  # detect_and_strip_chr echoes the final path (stripped or original).
  background_bed_final=$(detect_and_strip_chr "${background_bed}")

  bash "${submit_helper}" \
    "${analysis_name}" \
    "${input_bed_final}" \
    "${background_bed_final}" \
    "${input_bed}"
  # arg 1: analysis_name  — names the output subdirectory and the SLURM job.
  # arg 2: input_bed_final — final (post-stripping) foreground regions.
  # arg 3: background_bed_final — final (post-stripping) reference regions.
  # arg 4: input_bed — NEW IN THIS COPY. the PRE-strip foreground path, needed
  #        by STEP 6 to recover chr-prefixed coordinates per peak.

else

  # csv mode: read the CSV and submit one job per data row.
  # each row's three fields become the positional arguments to the helper,
  # so every comparison is an independent single-analysis job.

  row_number=0
  # track the row number for informative submission messages.

  while IFS=',' read -r analysis_name_csv input_bed_csv background_bed_csv; do
    # IFS=',': split each line on commas into three fields.
    # read -r: treat backslash as literal — paths read verbatim.

    row_number=$(( row_number + 1 ))
    # increment the row counter using bash arithmetic.

    # strip surrounding whitespace from each parsed field.
    analysis_name_csv="${analysis_name_csv// /}"
    input_bed_csv="${input_bed_csv// /}"
    background_bed_csv="${background_bed_csv// /}"
    # ${var// /}: parameter expansion replacing all spaces with nothing.

    # skip blank lines (e.g. a trailing newline at the end of the CSV) so we
    # do not submit a job with empty values.
    if [[ -z "${analysis_name_csv}" && -z "${input_bed_csv}" && -z "${background_bed_csv}" ]]; then
      # -z: true if the string is empty. &&: all three must be empty to skip.
      continue
      # continue: jump to the next line without submitting anything.
    fi

    # reject a row that is partially filled — this is a formatting error the
    # user should fix, not something we should silently submit.
    if [[ -z "${analysis_name_csv}" || -z "${input_bed_csv}" || -z "${background_bed_csv}" ]]; then
      # ||: logical OR — true if ANY of the three fields is empty.
      echo "ERROR: row ${row_number} in CSV has an empty field. fix the CSV and re-run." >&2
      echo "       row content: ${analysis_name_csv},${input_bed_csv},${background_bed_csv}" >&2
      exit 1
    fi

    # NEW IN THIS COPY: resolve project-relative manifest paths to absolute.
    input_bed_csv=$(resolve_manifest_path "${input_bed_csv}")
    background_bed_csv=$(resolve_manifest_path "${background_bed_csv}")

    echo "  [row ${row_number}] ${analysis_name_csv}: resolving chr prefixes..."
    # strip chr prefixes (if any) on the login node before submitting. because
    # stripped files are keyed by source path and reused, a background shared
    # across rows is stripped only on its first appearance and reused thereafter.
    input_bed_final=$(detect_and_strip_chr "${input_bed_csv}")
    background_bed_final=$(detect_and_strip_chr "${background_bed_csv}")

    echo "  [row ${row_number}] submitting: ${analysis_name_csv}"
    # one submission message per row so the console shows progress.

    bash "${submit_helper}" \
      "${analysis_name_csv}" \
      "${input_bed_final}" \
      "${background_bed_final}" \
      "${input_bed_csv}"
    # the helper receives FINAL (post-stripping) paths. it does not know or care
    # that it was called from a loop. each call submits one independent job.
    #
    # ARG 4 IS NEW IN THIS COPY: the PRE-strip foreground path. STEP 6 needs it
    # to recover chr-prefixed coordinates for each peak_N. The stripped copy is
    # renamed to <base>_<md5-8>_nochr.bed, which cannot be reversed, and sibling
    # step exports do not propagate between steps — so it must be passed in.

  done < <(tail -n +2 "${input_csv}")
  # done < <(...): process substitution feeds CSV data rows (header skipped) in.
  # tail -n +2: skip line 1 (the header) and output all remaining lines.
  # process substitution keeps row_number visible after the loop (a pipe would
  # run the loop body in a subshell and lose it).

  echo ""
  echo "  submitted ${row_number} job(s) — one per CSV row."

fi

echo ""
echo "all submissions complete."
echo "  monitor: squeue -u \${USER}"
echo "  cancel a job: scancel <job_id>"
