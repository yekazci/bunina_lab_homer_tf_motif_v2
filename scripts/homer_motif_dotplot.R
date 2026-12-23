#!/usr/bin/env Rscript
# This shebang line allows the script to be called directly via Rscript.
# It is always invoked with full absolute path to Rscript by 04_plot_results.sh —
# never via PATH resolution.

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT  : homer_motif_dotplot.R
# PURPOSE : Parse one HOMER knownResults.txt file, extract total input and
#           background region counts from the column headers, filter motifs,
#           and produce a dot plot saved as both PDF and PNG.
#           Called automatically by 04_plot_results.sh for each analysis.
#           For an interactive, customisable version of this script, see
#           how_to_plot_results.R in the pipeline root directory.
#
# INPUTS  : --input   : full path to knownResults.txt for one analysis.
#           --outdir  : directory where PDF and PNG figures will be written.
#           --label   : analysis name used in the plot title and output filenames.
#           --top_n   : number of top motifs to show (default: 30).
#           --qval    : q-value cutoff for significance filter (default: 0.05).
#
# OUTPUTS : <outdir>/<label>_motif_dotplot.pdf
#           <outdir>/<label>_motif_dotplot.png
#
# TOOLS   : R 4.5.3, ggplot2, dplyr, stringr, readr, glue, optparse.
#           All packages installed in:
#           /fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env_rlibs
#
# USAGE   : Called by 04_plot_results.sh. Do not run directly.
#           For interactive use, see how_to_plot_results.R.
# ══════════════════════════════════════════════════════════════════════════════

# ── BLOCK 1: Set up library path and load packages ───────────────────────────
# We must set the library path to the dedicated R conda env rlibs directory
# before loading any packages. Without this, Rscript --vanilla will not find
# the installed packages. This path is hardcoded because this script is part
# of a pipeline with a fixed, controlled environment.

.libPaths("/fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env_rlibs")
# .libPaths(): set the R library search path to the pipeline R env rlibs dir.
# This must be the first executable line — before any library() or require() call.

suppressPackageStartupMessages({
  # suppressPackageStartupMessages(): suppress the verbose startup messages
  # that packages print when loaded — keeps pipeline log output clean.
  library(optparse)   # command-line argument parsing for Rscript.
  library(readr)      # read_tsv() for reading HOMER tab-separated output.
  library(dplyr)      # data wrangling: mutate, filter, slice_max etc.
  library(stringr)    # string operations: str_extract, str_remove, str_trim.
  library(ggplot2)    # dot plot figure production.
  library(glue)       # glue() for readable string interpolation.
})

# We now have: all required packages loaded from the pipeline R conda env.
# Next: We parse command-line arguments passed by 04_plot_results.sh.

# ── BLOCK 2: Parse command-line arguments ────────────────────────────────────
# We use optparse to accept named arguments from the bash wrapper script.
# This makes the script reusable across any analysis without hardcoding paths.

option_list <- list(
  # option_list: a list of OptionParser option objects defining accepted flags.

  optparse::make_option(
    c("--input"),
    type    = "character",
    default = NULL,
    help    = "Full path to HOMER knownResults.txt file [required]."
    # --input: the primary input file for this analysis.
  ),

  optparse::make_option(
    c("--outdir"),
    type    = "character",
    default = NULL,
    help    = "Directory where PDF and PNG figures will be saved [required]."
    # --outdir: typically the HOMER output subdirectory for this analysis.
  ),

  optparse::make_option(
    c("--label"),
    type    = "character",
    default = NULL,
    help    = "Analysis name used in plot title and output filenames [required]."
    # --label: e.g. "g_13h_2h_up" — becomes part of the figure filename.
  ),

  optparse::make_option(
    c("--top_n"),
    type    = "integer",
    default = 30L,
    help    = "Number of top motifs to show in the plot [default: 30]."
    # --top_n: controls how many motifs appear on the y-axis.
  ),

  optparse::make_option(
    c("--qval"),
    type    = "double",
    default = 0.05,
    help    = "q-value cutoff for significance filter [default: 0.05]."
    # --qval: motifs with q-value above this threshold are excluded unless
    # no motifs pass, in which case the top_n by p-value are shown instead.
  )
)

opt_parser <- optparse::OptionParser(option_list = option_list)
# OptionParser(): create a parser object from the option list defined above.

opt <- optparse::parse_args(opt_parser)
# parse_args(): parse the actual command-line arguments passed to this script.
# opt is a named list: opt$input, opt$outdir, opt$label, opt$top_n, opt$qval.

# Validate that required arguments were provided.
if (is.null(opt$input) || is.null(opt$outdir) || is.null(opt$label)) {
  # is.null(): true if the argument was not provided on the command line.
  optparse::print_help(opt_parser)
  stop("ERROR: --input, --outdir, and --label are required arguments.", call. = FALSE)
  # stop(): halt execution with an error message. call. = FALSE: omit the
  # call stack from the error message for cleaner output.
}

# Confirm the input file exists before attempting to read it.
if (!file.exists(opt$input)) {
  # file.exists(): true if the path exists on disk.
  stop(glue::glue("ERROR: Input file not found: {opt$input}"), call. = FALSE)
}

cat(glue::glue("[{format(Sys.time(), '%Y-%m-%d %H:%M:%S')}] homer_motif_dotplot.R STARTED."), "\n")
cat(glue::glue("  Analysis : {opt$label}"), "\n")
cat(glue::glue("  Input    : {opt$input}"), "\n")
cat(glue::glue("  Output   : {opt$outdir}"), "\n")
cat(glue::glue("  Top N    : {opt$top_n}"), "\n")
cat(glue::glue("  q-value  : {opt$qval}"), "\n")

# We now have: validated command-line arguments in opt.
# Next: We read the knownResults.txt file and extract region counts from headers.

# ── BLOCK 3: Read knownResults.txt and extract region counts ─────────────────
# We read the raw HOMER output file and immediately extract the total number
# of input and background regions from the column header names. HOMER embeds
# these counts in the header strings e.g.:
#   "# of Target Sequences with Motif(of 459)"     → 459 input regions
#   "# of Background Sequences with Motif(of 69353)" → 69353 background regions
# This information is used in the plot title for reproducibility.

# Assumptions for this block:
#   opt$input  — path to a valid HOMER 5.1 knownResults.txt file.
#   Column order is fixed: motif_name, consensus, pvalue, log_pvalue,
#   qvalue, n_target, pct_target, n_bg, pct_bg (9 columns).
#   Total region counts are embedded in column 6 and 8 header strings.
#   Any deviation from these assumptions will produce incorrect results.

raw_tbl <- readr::read_tsv(
  opt$input,
  show_col_types = FALSE,    # suppress column type messages in pipeline log.
  col_names      = TRUE      # first row is the header.
)
# read_tsv(): read tab-separated file into a tibble.
# HOMER knownResults.txt uses tab separation with a single header row.

cat("raw_tbl", "\n\n")
cat("dim:", dim(raw_tbl)[1], "x", dim(raw_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(raw_tbl, 3), width = Inf)
# We expect: 472 rows x 9 columns. First rows show bZIP family motifs
# strongly enriched in ATAC peaks.

# Extract total input region count from column 6 header.
# Column 6 header format: "# of Target Sequences with Motif(of 459)"
col6_header <- colnames(raw_tbl)[6]
# colnames()[6]: the sixth column name string from the raw tibble.

n_input_regions <- as.integer(
  stringr::str_extract(col6_header, "(?<=\\(of )\\d+(?=\\))")
)
# str_extract(): extract the first match of a regex pattern from a string.
# (?<=\\(of ): positive lookbehind — match digits preceded by "(of ".
# \\d+: one or more digits — the region count.
# (?=\\)): positive lookahead — match digits followed by ")".
# as.integer(): convert the extracted string to an integer.

# Extract total background region count from column 8 header.
# Column 8 header format: "# of Background Sequences with Motif(of 69353)"
col8_header <- colnames(raw_tbl)[8]
# colnames()[8]: the eighth column name string.

n_bg_regions <- as.integer(
  stringr::str_extract(col8_header, "(?<=\\(of )\\d+(?=\\))")
)
# Same regex pattern applied to the background column header.

cat(glue::glue(
  "Extracted region counts — Input: {n_input_regions} | Background: {n_bg_regions}"
), "\n")
# Verify the extracted counts look reasonable before proceeding.

if (is.na(n_input_regions) || is.na(n_bg_regions)) {
  # is.na(): true if the extraction failed and returned NA.
  stop(glue::glue(
    "ERROR: Could not extract region counts from column headers.\n",
    "  Column 6 header: {col6_header}\n",
    "  Column 8 header: {col8_header}\n",
    "  Check that the input file is a valid HOMER 5.1 knownResults.txt."
  ), call. = FALSE)
}

# We now have: raw_tbl with 472 motif rows, n_input_regions, n_bg_regions.
# Next: We rename columns to clean shorthand and compute derived fields.

# ── BLOCK 4: Rename columns and compute derived fields ───────────────────────
# We rename the verbose HOMER column headers to clean shorthand for easier
# downstream handling, then compute the fields needed for plotting:
# neg_log10p (significance axis), enrichment (effect size axis),
# tf_name (y-axis labels), and tf_family (for tooltip/reference).

colnames(raw_tbl) <- c(
  "motif_name",   # Full HOMER motif string: TF(family)/experiment/Homer.
  "consensus",    # Consensus binding sequence in IUPAC notation.
  "pvalue",       # Binomial p-value as reported by HOMER.
  "log_pvalue",   # Natural log of p-value (HOMER internal representation).
  "qvalue",       # BH-corrected q-value computed by HOMER.
  "n_target",     # Number of target peaks containing the motif (absolute count).
  "pct_target",   # Percentage of target peaks containing the motif (string with %).
  "n_bg",         # Number of background peaks containing the motif (absolute count).
  "pct_bg"        # Percentage of background peaks containing the motif (string with %).
)
# We rename all 9 columns at once using positional assignment.
# Column order in HOMER 5.1 knownResults.txt is fixed — this is safe.

homer_tbl <- raw_tbl %>%
  dplyr::mutate(

    pct_target = as.numeric(stringr::str_remove(pct_target, "%")),
    # str_remove(): remove the first match of "%" from the string.
    # as.numeric(): convert the cleaned string to a numeric value.
    # Result: "22.22%" → 22.22.

    pct_bg = as.numeric(stringr::str_remove(pct_bg, "%")),
    # Same operation for background percentage.

    neg_log10p = -log_pvalue / log(10),
    # Convert HOMER's natural log p-value to -log10(p) for plotting.
    # log_pvalue is negative (natural log of a small p-value < 1).
    # Negating it gives a positive value. Dividing by log(10) converts
    # from natural log scale to log10 scale.
    # Higher neg_log10p = more significant.

    # Note: size = neg_log10p (not neg_log10q) is intentional. Significance is already
    # gated later below by the q-value filter; here p provides size discrimination *within*
    # the significant set. Most significant motifs have q floored at 0 by HOMER, so
    # -log10(q) would be Inf and collapse all strong hits to one capped dot size,
    # destroying visual ranking exactly where it matters. HOMER's natural-log p stays
    # finite and large, so p preserves fine separation among the top motifs.

    enrichment = pct_target / pct_bg,
    # Fold enrichment: ratio of motif frequency in target vs background.
    # Values > 1: motif is more common in target than background (enriched).
    # Values < 1: motif is depleted in target relative to background.

    tf_name = stringr::str_trim(
      stringr::str_extract(motif_name, "^[^(]+")
    ),
    # str_extract(): extract everything before the first "(" in motif_name.
    # str_trim(): remove any leading/trailing whitespace from the result.
    # Example: "BORIS(Zf)/K562-CTCF-ChIP-Seq/Homer" → "BORIS".

    tf_family = stringr::str_extract(motif_name, "(?<=\\()([^)]+)(?=\\))"),
    # Extract the TF family: content inside the first pair of parentheses.
    # (?<=\\(): positive lookbehind — match after "(".
    # ([^)]+): one or more characters that are not ")".
    # (?=\\)): positive lookahead — match before ")".
    # Example: "BORIS(Zf)/K562..." → "Zf".

    motif_name = motif_name,  # Retain original motif name for reference.
    consensus  = consensus    # Retain consensus sequence for reference.
  )
# dplyr::mutate(): add or modify columns in a tibble, returning a new tibble.

cat("homer_tbl", "\n\n")
cat("dim:", dim(homer_tbl)[1], "x", dim(homer_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(homer_tbl, 6), width = Inf)
cat("\n--- tail ---\n")
print(tail(homer_tbl, 6), width = Inf)

n_expected <- nrow(raw_tbl)                                  # Same row count as input.
n_observed <- nrow(homer_tbl)                                # Observed row count after mutate.
status     <- ifelse(n_observed == n_expected, "OK", "MISMATCH — investigate")
cat(glue::glue("Expected: {n_expected} | Observed: {n_observed} | {status}"), "\n")

stopifnot(n_observed == n_expected)
# stopifnot(): halt if the row count changed — mutate should never change row count.

# We now have: homer_tbl — 472 rows with clean column names and derived fields.
# Next: We filter by q-value and select the top N motifs for plotting.

# ── BLOCK 5: Filter motifs and handle the no-significant-motifs fallback ─────
# We filter to motifs passing the q-value cutoff, then take the top N by
# neg_log10p (most significant first). If no motifs pass the q-value cutoff,
# we fall back to the top N by p-value regardless of significance, and set
# a flag to add a warning label to the plot. This ensures the plot is always
# produced even for analyses with no significant enrichment.

# Assumptions for this block:
#   homer_tbl$qvalue — numeric, BH-corrected, produced by HOMER internally.
#   homer_tbl$neg_log10p — positive numeric, higher = more significant.
#   opt$qval — user-defined cutoff, default 0.05.
#   opt$top_n — user-defined count, default 30.

sig_tbl <- homer_tbl %>%
  dplyr::filter(qvalue < opt$qval)
# dplyr::filter(): keep only rows where qvalue is below the cutoff.
# This is the primary significance filter.

n_significant <- nrow(sig_tbl)
# Count how many motifs passed the significance filter.

cat(glue::glue(
  "Significant motifs (q < {opt$qval}): {n_significant} of {nrow(homer_tbl)} total."
), "\n")

significance_warning <- FALSE
# Flag: will be set to TRUE if no motifs pass q-value filter.
# Used downstream to add a warning label to the plot.

if (n_significant == 0L) {
  # No motifs passed the q-value filter — use fallback.

  cat(glue::glue(
    "WARNING: No motifs passed q < {opt$qval}. ",
    "Falling back to top {opt$top_n} by p-value. ",
    "Plot will carry a warning label."
  ), "\n")

  plot_tbl <- homer_tbl %>%
    dplyr::slice_max(neg_log10p, n = opt$top_n)
  # slice_max(): keep the top_n rows with the highest neg_log10p values.
  # Used as fallback when no motifs are significant.

  significance_warning <- TRUE
  # Set flag so the plot title carries a clear warning.

} else {
  # At least one motif passed the filter — use significant motifs only.

  plot_tbl <- sig_tbl %>%
    dplyr::slice_max(neg_log10p, n = opt$top_n)
  # slice_max(): from the significant motifs, keep the top_n most significant.
}

cat("plot_tbl", "\n\n")
cat("dim:", dim(plot_tbl)[1], "x", dim(plot_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(plot_tbl, 6), width = Inf)

n_plot_rows <- nrow(plot_tbl)
cat(glue::glue("Motifs to plot: {n_plot_rows}."), "\n")

# We now have: plot_tbl — up to top_n motifs ready for plotting.
# Next: We build the dot plot figure.

# ── BLOCK 6: Build the dot plot ───────────────────────────────────────────────
# We produce a dot plot where:
#   x-axis  : fold enrichment (pct_target / pct_bg) — effect size.
#   y-axis  : TF name, ordered by neg_log10p (most significant at top).
#   dot size: neg_log10p — larger dot = more significant.
#   dot color: pct_target — darker = higher percentage of target peaks with motif.
#   vertical dashed line at x=1: reference line for no enrichment.
#
# The plot title includes:
#   - Analysis label.
#   - Total input regions and background regions (extracted from HOMER headers).
#   - A warning if no motifs passed the q-value filter.
#
# Analytically: enrichment > 1 means the motif is more common in the input
# peaks than the background, suggesting the corresponding TF may be active
# in the condition of interest. Significance (neg_log10p) and effect size
# (enrichment) together indicate biological relevance.

# Build the plot title string.
if (significance_warning) {
  plot_title <- glue::glue(
    "TF motif enrichment - {opt$label}\n",
    "Input: {n_input_regions} regions | Background: {n_bg_regions} regions\n",
    "No significant motifs (q < {opt$qval}) — showing top {n_plot_rows} by p-value"
  )
} else {
  plot_title <- glue::glue(
    "TF motif enrichment - {opt$label}\n",
    "Input: {n_input_regions} regions | Background: {n_bg_regions} regions\n",
    "Significant motifs (q < {opt$qval}): {n_significant} total | Showing top {n_plot_rows}"
  )
}
# glue(): string interpolation — curly-brace expressions are evaluated and
# inserted into the string. \n produces a newline in the plot title.

dotplot_gg <- ggplot2::ggplot(
  data = plot_tbl,
  mapping = ggplot2::aes(
    x     = enrichment,                               # x-axis: fold enrichment.
    y     = reorder(tf_name, neg_log10p),             # y-axis: TF names ordered by significance.
    size  = neg_log10p,                               # dot size: significance.
    color = pct_target                                # dot color: % target peaks with motif.
  )
) +

  ggplot2::geom_point() +
  # geom_point(): draw one dot per motif at its enrichment × TF name position.

  ggplot2::scale_color_gradient(
    low  = "#fee8c8",                                 # Light orange: low % target peaks.
    high = "#b30000",                                 # Dark red: high % target peaks.
    name = "% target peaks\nwith motif"              # Legend title.
  ) +
  # scale_color_gradient(): map continuous pct_target values to a color gradient.

  ggplot2::scale_size_continuous(
    name  = "-log10(p-value)",                        # Legend title.
    range = c(2, 8)                                   # Min and max dot size in points.
  ) +
  # scale_size_continuous(): map continuous neg_log10p values to dot size range.

  ggplot2::geom_vline(
    xintercept = 1,                                   # Reference line at enrichment = 1.
    linetype   = "dashed",
    color      = "grey50",
    linewidth  = 0.5
  ) +
  # geom_vline(): draw a vertical dashed line at x=1.
  # Enrichment = 1 means equal motif frequency in target and background (no enrichment).
  # Dots to the right of this line are enriched in the target.

  ggplot2::labs(
    x     = "Fold enrichment (% target peaks / % background peaks)",
    y     = NULL,                                     # No y-axis label — TF names are self-explanatory.
    title = plot_title
  ) +

  ggplot2::theme_classic(base_size = 12) +
  # theme_classic(): clean white background with axis lines, no grid.
  # base_size = 12: base font size in points.

  ggplot2::theme(
    axis.text.y     = ggplot2::element_text(size = 10),  # TF name font size.
    legend.position = "right",                            # Place legend to the right.
    plot.title      = ggplot2::element_text(
      size   = 10,
      lineheight = 1.3                                    # Line spacing for multi-line title.
    )
  )

# We now have: dotplot_gg — a ggplot2 object ready to save.
# Next: We save the figure as both PDF and PNG.

# ── BLOCK 7: Save figures as PDF and PNG ─────────────────────────────────────
# We save the plot in two formats:
#   PDF: vector format, publication-quality, scalable without pixelation.
#   PNG: raster format, suitable for quick inspection and presentations.
# Both files are written to opt$outdir alongside the HOMER results.

# Construct output file paths.
pdf_path <- file.path(opt$outdir, glue::glue("{opt$label}_motif_dotplot.pdf"))
png_path <- file.path(opt$outdir, glue::glue("{opt$label}_motif_dotplot.png"))
# file.path(): join directory and filename with the correct path separator.
# glue(): insert the analysis label into the filename.

# Calculate figure height dynamically based on number of motifs plotted.
# Each motif row needs approximately 0.3 inches of height, plus 2 inches
# for the title, axis labels, and margins.
fig_height <- max(4, n_plot_rows * 0.3 + 2)
# max(4, ...): ensure a minimum height of 4 inches even for very few motifs.

fig_width <- 8
# Fixed width of 8 inches — sufficient for the enrichment axis and legend.

# Save PDF.
ggplot2::ggsave(
  filename = pdf_path,
  plot     = dotplot_gg,
  width    = fig_width,
  height   = fig_height,
  units    = "in",                                    # Dimensions in inches.
  device   = "pdf"
)
# ggsave(): save a ggplot2 object to a file. Infers format from filename extension.

cat(glue::glue("PDF saved: {pdf_path}"), "\n")

# Save PNG.
ggplot2::ggsave(
  filename = png_path,
  plot     = dotplot_gg,
  width    = fig_width,
  height   = fig_height,
  units    = "in",
  dpi      = 300,                                     # 300 DPI: publication-quality raster.
  device   = "png"
)

cat(glue::glue("PNG saved: {png_path}"), "\n")

# Verify both output files were created and are non-empty.
if (!file.exists(pdf_path) || file.size(pdf_path) == 0) {
  stop(glue::glue("ERROR: PDF was not created or is empty: {pdf_path}"), call. = FALSE)
}
if (!file.exists(png_path) || file.size(png_path) == 0) {
  stop(glue::glue("ERROR: PNG was not created or is empty: {png_path}"), call. = FALSE)
}

cat(glue::glue(
  "[{format(Sys.time(), '%Y-%m-%d %H:%M:%S')}] homer_motif_dotplot.R COMPLETE."
), "\n")
cat(glue::glue("  PDF : {pdf_path}"), "\n")
cat(glue::glue("  PNG : {png_path}"), "\n")
