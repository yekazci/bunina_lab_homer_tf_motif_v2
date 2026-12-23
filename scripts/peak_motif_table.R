#!/usr/bin/env Rscript
# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : peak_motif_table.R                            NEW IN THIS PIPELINE COPY
# PURPOSE: Join HOMER's per-peak motif calls to the enrichment statistics in
#          knownResults.txt, and optionally to this project's DESeq2 results.
#          Produces ONE ROW PER (peak x significant motif), so an enriched
#          motif can be traced to the exact foreground peaks carrying it.
#
# INPUTS : CLI flags only (see the option list below).
#   --peak_motifs accepts EITHER shape, selected by --mode:
#     mode="matrix" : annotatePeaks.pl -nmotifs output. One row per peak; one
#                     column per motif named "<motif> Distance From Peak(...)"
#                     whose value is the NUMBER OF SITES in that peak.
#     mode="find"   : findMotifsGenome.pl -find output. One row per motif SITE,
#                     columns PositionID / Offset / Sequence / Motif Name /
#                     Strand / MotifScore.
#
# OUTPUTS: <outdir>/<label>_peak_motif_table.csv.gz
#          <outdir>/<label>_peak_motif_summary.txt
#
# NOTE ON COORDINATES: --foreground_bed must be the PRE-chr-strip BED. HOMER is
#          given the stripped copy (its hg38 is Ensembl-named), but the table
#          must carry chr-prefixed regions to join to res_13h_* tables. peak_N
#          names are identical in both files because the strip is
#          `sed 's/^chr//'` and touches only column 1.
#
# USAGE  : Called automatically by 05_peak_motifs.sh. Do not run directly.
# ══════════════════════════════════════════════════════════════════════════════

.libPaths("/fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env_rlibs")
# MUST be the first executable line — before any library() call. Rscript is
# invoked with --vanilla, which skips .Rprofile/.Renviron, so the library path
# would otherwise be unset. Same convention as homer_motif_dotplot.R:38.

suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
})
# All six verified loadable in the library above under --vanilla:
# optparse 1.8.2, readr 2.2.0, dplyr 1.2.1, tidyr 1.3.2, stringr 1.6.0,
# tibble 3.3.1.

# ── OPTIONS ───────────────────────────────────────────────────────────────────

option_list <- list(
  optparse::make_option("--known_results", type = "character", default = NULL,
    help = "Path to knownResults.txt from the enrichment run. [required]"),
  optparse::make_option("--peak_motifs", type = "character", default = NULL,
    help = "Path to the per-peak motif file (matrix or find output). [required]"),
  optparse::make_option("--mode", type = "character", default = "matrix",
    help = "Shape of --peak_motifs: 'matrix' or 'find'. [default: %default]"),
  optparse::make_option("--foreground_bed", type = "character", default = NULL,
    help = "PRE-chr-strip foreground BED, for peak_N -> coordinates. [required]"),
  optparse::make_option("--outdir", type = "character", default = NULL,
    help = "Directory to write outputs into. [required]"),
  optparse::make_option("--label", type = "character", default = NULL,
    help = "Analysis label, used as the output filename prefix. [required]"),
  optparse::make_option("--qval", type = "double", default = 0.05,
    help = "q-value cutoff for motif significance. [default: %default]"),
  optparse::make_option("--enr_min", type = "double", default = 0,
    help = paste("Optional minimum fold enrichment. 0 disables it, matching",
                 "homer_motif_dotplot.R which filters on q only. [default: %default]")),
  optparse::make_option("--pval", type = "double", default = 1,
    help = paste("Optional p-value cutoff, on HOMER's raw P-value column.",
                 "1 disables it. [default: %default]")),
  optparse::make_option("--min_target_n", type = "integer", default = 0,
    help = paste("Optional minimum '# of Target Sequences with Motif'.",
                 "0 disables it. Useful to drop motifs carried by only a",
                 "handful of peaks. [default: %default]")),
  optparse::make_option("--res_rds", type = "character", default = NULL,
    help = "Optional DESeq2 results RDS with a 'region' column, for annotation.")
)

opt <- optparse::parse_args(optparse::OptionParser(option_list = option_list))

for (req in c("known_results", "peak_motifs", "foreground_bed", "outdir", "label")) {
  if (is.null(opt[[req]]) || !nzchar(opt[[req]])) {
    stop("missing required argument: --", req, call. = FALSE)
  }
}
if (!opt$mode %in% c("matrix", "find")) {
  stop("--mode must be 'matrix' or 'find', got: ", opt$mode, call. = FALSE)
}
for (f in c(opt$known_results, opt$peak_motifs, opt$foreground_bed)) {
  if (!file.exists(f)) stop("file not found: ", f, call. = FALSE)
}

log_msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...)))
}

# ── 1. SIGNIFICANT MOTIFS FROM knownResults.txt ───────────────────────────────

kr_raw <- readr::read_tsv(opt$known_results, show_col_types = FALSE, progress = FALSE)

if (ncol(kr_raw) < 9) {
  stop("knownResults.txt has ", ncol(kr_raw), " columns, expected at least 9.", call. = FALSE)
}

# Positional rename — HOMER's column order is fixed. Same assumption as
# homer_motif_dotplot.R:215, kept deliberately for consistency.
kr <- kr_raw
colnames(kr)[1:9] <- c("motif", "consensus", "pvalue", "log_pvalue", "qvalue",
                       "n_target", "pct_target", "n_bg", "pct_bg")

pct_to_num <- function(x) as.numeric(stringr::str_remove(as.character(x), "%"))

kr <- kr |>
  dplyr::mutate(
    pct_target = pct_to_num(pct_target),
    pct_bg     = pct_to_num(pct_bg),
    n_target   = as.numeric(n_target),
    n_bg       = as.numeric(n_bg),
    # Guard against pct_bg == 0, which yields Inf. homer_motif_dotplot.R:254
    # does not guard this; an Inf silently blows out the dot plot x-axis.
    enrichment = dplyr::if_else(pct_bg > 0, pct_target / pct_bg, NA_real_)
  )

log_msg("knownResults.txt: ", nrow(kr), " motifs tested.")
log_msg("  target counts integer: ", all(kr$n_target == round(kr$n_target)),
        " | background counts integer: ", all(kr$n_bg == round(kr$n_bg)))
# Target counts are raw integers. Background counts are GC-WEIGHTED by HOMER and
# therefore non-integer — they cannot be reproduced by any raw re-scan. Only the
# target side is checked for agreement below.

## Filters combine with AND. Each is OFF at its default, so the shipped
## behaviour is q-value only and matches homer_motif_dotplot.R:309.
## The scan outputs are UNFILTERED, so any of these can be re-applied later
## against the retained peak_motif_matrix.tsv without re-scanning.
sig <- kr |>
  dplyr::filter(qvalue < opt$qval) |>
  (\(d) if (opt$enr_min > 0) dplyr::filter(d, !is.na(enrichment), enrichment > opt$enr_min) else d)() |>
  (\(d) if (opt$pval < 1) dplyr::filter(d, pvalue < opt$pval) else d)() |>
  (\(d) if (opt$min_target_n > 0) dplyr::filter(d, n_target >= opt$min_target_n) else d)() |>
  dplyr::select(motif, pvalue, qvalue, enrichment, n_target, pct_target, pct_bg)

log_msg("  filters: q < ", opt$qval,
        if (opt$enr_min > 0)      paste0(" | enrichment > ", opt$enr_min)      else "",
        if (opt$pval < 1)         paste0(" | p < ", opt$pval)                  else "",
        if (opt$min_target_n > 0) paste0(" | target n >= ", opt$min_target_n)  else "",
        " -> ", nrow(sig), " motifs.")

# ── 2. peak_N -> REGION, FROM THE PRE-STRIP BED ───────────────────────────────

bed <- readr::read_tsv(opt$foreground_bed,
                       col_names = c("chr", "start", "end", "name", "score", "strand"),
                       show_col_types = FALSE, progress = FALSE,
                       col_types = readr::cols(.default = readr::col_character()))
bed <- bed |>
  dplyr::mutate(start = as.integer(start), end = as.integer(end)) |>
  # rtracklayer::export writes start-1, so the 1-based region is start+1.
  dplyr::transmute(name, region = paste0(chr, "-", start + 1L, "-", end))

if (anyDuplicated(bed$name) > 0) {
  stop("foreground BED has duplicate names in column 4; cannot key on peak name.", call. = FALSE)
}
log_msg("foreground BED: ", nrow(bed), " peaks, chr-prefixed: ",
        any(grepl("^chr", bed$region)))

# ── 3. PER-PEAK MOTIF CALLS ───────────────────────────────────────────────────

if (opt$mode == "matrix") {

  ap <- readr::read_tsv(opt$peak_motifs, show_col_types = FALSE, progress = FALSE,
                        col_types = readr::cols(.default = readr::col_character()))
  colnames(ap)[1] <- "name"

  SUF <- " Distance From Peak\\(sequence,strand,conservation\\)$"
  mcols <- grep(SUF, colnames(ap), value = TRUE)
  if (length(mcols) == 0L) {
    stop("no motif columns found in --peak_motifs. Expected columns ending in\n",
         "  ' Distance From Peak(sequence,strand,conservation)'.\n",
         "  Was annotatePeaks.pl run with -nmotifs? Note that combining\n",
         "  -nmotifs with -mscore produces an all-zero column instead.", call. = FALSE)
  }
  log_msg("matrix mode: ", nrow(ap), " peaks x ", length(mcols), " motif columns.")

  # Filter to n_motifs > 0 immediately after the pivot so the full
  # peaks x 472 long form is never carried downstream.
  long <- ap |>
    dplyr::select(name, dplyr::all_of(mcols)) |>
    tidyr::pivot_longer(-name, names_to = "motif", values_to = "n_motifs") |>
    dplyr::mutate(motif = sub(SUF, "", motif),
                  n_motifs = suppressWarnings(as.integer(n_motifs))) |>
    dplyr::filter(!is.na(n_motifs), n_motifs > 0) |>
    dplyr::mutate(best_score = NA_real_)

} else {

  fnd <- readr::read_tsv(opt$peak_motifs, show_col_types = FALSE, progress = FALSE)
  needed <- c("PositionID", "Motif Name", "MotifScore")
  if (!all(needed %in% colnames(fnd))) {
    stop("--peak_motifs does not look like -find output. Missing: ",
         paste(setdiff(needed, colnames(fnd)), collapse = ", "), call. = FALSE)
  }
  log_msg("find mode: ", nrow(fnd), " motif sites over ",
          dplyr::n_distinct(fnd$PositionID), " peaks.")

  long <- fnd |>
    dplyr::rename(name = PositionID, motif = `Motif Name`) |>
    dplyr::group_by(name, motif) |>
    dplyr::summarise(n_motifs   = dplyr::n(),
                     best_score = max(as.numeric(MotifScore), na.rm = TRUE),
                     .groups = "drop")
}

# ── 4. AGREEMENT CHECK AGAINST knownResults.txt ───────────────────────────────
# The re-scan must reproduce the target counts HOMER reported. This is the
# criterion validated on all 472 motifs in the downsampled test; it is asserted
# here on every run rather than assumed.

check <- long |>
  dplyr::group_by(motif) |>
  dplyr::summarise(peaks_found = dplyr::n_distinct(name), .groups = "drop") |>
  dplyr::right_join(dplyr::select(kr, motif, n_target), by = "motif") |>
  dplyr::mutate(peaks_found = tidyr::replace_na(peaks_found, 0L),
                difference  = peaks_found - n_target)

n_exact <- sum(check$difference == 0)
log_msg("agreement with knownResults target counts: ", n_exact, " / ", nrow(check),
        " motifs exact (", sprintf("%.1f%%", 100 * n_exact / nrow(check)), ").")
if (n_exact < nrow(check)) {
  log_msg("WARNING: ", nrow(check) - n_exact, " motifs disagree. Worst cases:")
  check |>
    dplyr::filter(difference != 0) |>
    dplyr::arrange(dplyr::desc(abs(difference))) |>
    head(5) |>
    as.data.frame() |>
    print(row.names = FALSE)
}

# ── 5. ASSEMBLE ───────────────────────────────────────────────────────────────

out <- long |>
  dplyr::inner_join(sig, by = "motif") |>
  dplyr::left_join(bed, by = "name") |>
  dplyr::relocate(region, .after = name)

if (!is.null(opt$res_rds) && nzchar(opt$res_rds) && file.exists(opt$res_rds)) {
  res <- readRDS(opt$res_rds)
  keep <- intersect(c("region", "baseMean", "log2FoldChange", "padj",
                      "annotation", "distanceToTSS"), colnames(res))
  if (!"region" %in% keep) {
    log_msg("WARNING: --res_rds has no 'region' column; skipping annotation.")
  } else {
    out <- dplyr::left_join(out, dplyr::select(res, dplyr::all_of(keep)), by = "region")
    log_msg("annotated with ", length(keep) - 1L, " columns from --res_rds.")
    log_msg("  regions matched: ", sum(out$region %in% res$region), " / ", nrow(out))
  }
}

out <- dplyr::arrange(out, qvalue, motif, dplyr::desc(n_motifs))

# ── 6. WRITE ──────────────────────────────────────────────────────────────────

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
table_path   <- file.path(opt$outdir, sprintf("%s_peak_motif_table.csv.gz", opt$label))
summary_path <- file.path(opt$outdir, sprintf("%s_peak_motif_summary.txt", opt$label))

readr::write_csv(out, table_path)
# readr gzips automatically on the .gz extension.

summary_lines <- c(
  sprintf("analysis                 : %s", opt$label),
  sprintf("mode                     : %s", opt$mode),
  sprintf("motifs tested            : %d", nrow(kr)),
  sprintf("q-value cutoff           : %s", opt$qval),
  sprintf("min enrichment           : %s", if (opt$enr_min > 0) opt$enr_min else "disabled"),
  sprintf("p-value cutoff           : %s", if (opt$pval < 1) opt$pval else "disabled"),
  sprintf("min target peak count    : %s", if (opt$min_target_n > 0) opt$min_target_n else "disabled"),
  sprintf("significant motifs       : %d", nrow(sig)),
  sprintf("foreground peaks         : %d", nrow(bed)),
  sprintf("peaks with >=1 sig motif : %d", dplyr::n_distinct(out$region)),
  sprintf("rows (peak x sig motif)  : %d", nrow(out)),
  sprintf("count agreement          : %d / %d motifs exact", n_exact, nrow(check)),
  "",
  "NOTE: background counts in knownResults.txt are GC-weighted by HOMER and are",
  "therefore non-integer. Only the TARGET counts are reproducible by re-scan, so",
  "only those are checked above."
)
writeLines(summary_lines, summary_path)

# post-write verification, mirroring homer_motif_dotplot.R:502-507
for (p in c(table_path, summary_path)) {
  if (!file.exists(p)) stop("expected output not written: ", p, call. = FALSE)
  if (file.size(p) == 0) stop("output written but empty: ", p, call. = FALSE)
}

log_msg("wrote ", table_path, " (", nrow(out), " rows).")
log_msg("wrote ", summary_path, ".")
log_msg("peak_motif_table.R complete.")
