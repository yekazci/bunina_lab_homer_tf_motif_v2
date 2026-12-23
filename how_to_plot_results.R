# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT  : how_to_plot_results.R
# PURPOSE : Interactive R script for exploring, plotting, and customizing
#           HOMER TF motif enrichment results from the Bunina Lab HOMER
#           motif enrichment pipeline. Copy and paste blocks into an R session
#           (JupyterLab, RStudio, or any R console) to reproduce or customize
#           the dot plot figures produced automatically by the pipeline.
#
# AUDIENCE: Users who want to:
#           - Understand how the pipeline reads and processes HOMER output.
#           - Reproduce the pipeline's figures interactively.
#           - Customize colors, thresholds, top N, or plot aesthetics.
#           - Explore the full HOMER results table beyond the top 30 motifs.
#
# PIPELINE FIGURES: The pipeline automatically produces PDF and PNG figures
#           for each analysis when figures_in_r=true in modify_this.sh.
#           Those figures are written to:
#             <output_dir>/<analysis_name>/<analysis_name>_motif_dotplot.pdf
#             <output_dir>/<analysis_name>/<analysis_name>_motif_dotplot.png
#           This script reproduces the same figures interactively and lets
#           you modify any parameter.
#
# USAGE   : Copy each block into your R session and run line by line.
#           All blocks are self-contained and numbered sequentially.
#           Read the comments — they explain every step and parameter.
#
# REQUIRES: R packages: ggplot2, dplyr, stringr, readr, glue.
#           These are available in the pipeline R conda env or can be
#           installed in any R environment with:
#             install.packages(c("ggplot2","dplyr","stringr","readr","glue"))
# ══════════════════════════════════════════════════════════════════════════════

# ── BLOCK 1: Set your paths and parameters ────────────────────────────────────
# We define all paths and parameters here at the top so you only need to
# change this block when switching between analyses. Nothing is hardcoded
# anywhere else in the script.

# Path to the HOMER output directory for the analysis you want to plot.
# This is the subdirectory named after your analysis_name inside output_dir.
# Example: if output_dir="/my/pipeline/homer_output" and analysis_name="g_13h_2h_up",
# then homer_out_dir = "/my/pipeline/homer_output/g_13h_2h_up"
homer_out_dir <- "/fast/AG_Bunina/Yusuf/pipelines/bunina_lab_homer/test_1/homer_output/g_13h_2h_up"
# Change this path to point to your analysis output directory.

# Label for this analysis — used in the plot title and output filenames.
analysis_label <- "g_13h_2h_up"
# Change this to match your analysis_name.

# Directory where you want to save the figures.
# Default: same directory as the HOMER results, matching pipeline behaviour.
figures_out_dir <- homer_out_dir
# You can change this to any writable directory, e.g.:
# figures_out_dir <- "/my/custom/figures/directory"

# Number of top motifs to show in the plot, ranked by -log10(p-value).
top_n <- 30L
# Increase to show more motifs, decrease for a cleaner figure.

# q-value cutoff for significance filtering.
# Only motifs with q-value below this threshold are plotted.
# If no motifs pass this cutoff, the top top_n motifs by p-value are shown
# instead with a warning label on the plot.
qval_cutoff <- 0.05

cat(glue::glue("Analysis       : {analysis_label}"), "\n")
cat(glue::glue("HOMER results  : {homer_out_dir}"), "\n")
cat(glue::glue("Figures output : {figures_out_dir}"), "\n")
cat(glue::glue("Top N motifs   : {top_n}"), "\n")
cat(glue::glue("q-value cutoff : {qval_cutoff}"), "\n")

# We now have: all paths and parameters set.
# Next: We load the required packages.

# ── BLOCK 2: Load required packages ──────────────────────────────────────────
# We load all packages needed for reading, wrangling, and plotting.
# If any package is missing, install it with install.packages("package_name").

library(readr)    # read_tsv() — fast reading of tab-separated HOMER output.
library(dplyr)    # mutate(), filter(), slice_max() — data wrangling.
library(stringr)  # str_extract(), str_remove(), str_trim() — string operations.
library(ggplot2)  # ggplot() — dot plot figure production.
library(glue)     # glue() — readable string interpolation.

cat("All packages loaded.\n")

# We now have: all packages available.
# Next: We read the knownResults.txt file and inspect its structure.

# ── BLOCK 3: Read HOMER knownResults.txt ─────────────────────────────────────
# We read the primary HOMER output file for this analysis. knownResults.txt
# contains one row per known motif tested, with enrichment statistics.
# HOMER tests 472 known motifs by default for the human genome.

# Assumptions for this block:
#   homer_out_dir — must contain a knownResults.txt file produced by HOMER 5.1.
#   Column order is fixed: 9 columns in a specific order (see renaming below).
#   Total region counts are embedded in column 6 and column 8 header strings.

known_results_path <- file.path(homer_out_dir, "knownResults.txt")
# file.path(): join directory and filename with the correct path separator.

if (!file.exists(known_results_path)) {
  # Check the file exists before reading — gives a clear error if not.
  stop(glue::glue(
    "knownResults.txt not found at: {known_results_path}\n",
    "Check that HOMER completed successfully for this analysis."
  ))
}

raw_tbl <- readr::read_tsv(
  known_results_path,
  show_col_types = FALSE    # Suppress column type messages — we rename below.
)
# read_tsv(): read a tab-separated file into a tibble.
# HOMER knownResults.txt uses tab separation with a single header row.

cat("raw_tbl", "\n\n")
cat("dim:", dim(raw_tbl)[1], "x", dim(raw_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(raw_tbl, 3), width = Inf)
# We expect: 472 rows x 9 columns.
# First rows should show highly enriched motifs (lowest p-values) such as
# AP-1/bZIP family members for ATAC-seq data.

# ── Extract total region counts from column header strings ───────────────────
# HOMER embeds the total number of input and background regions in the column
# headers of columns 6 and 8. We extract these for display in the plot title.
# Example column 6 header: "# of Target Sequences with Motif(of 459)"
# Example column 8 header: "# of Background Sequences with Motif(of 69353)"

col6_header <- colnames(raw_tbl)[6]    # Column 6 header string.
col8_header <- colnames(raw_tbl)[8]    # Column 8 header string.

n_input_regions <- as.integer(
  stringr::str_extract(col6_header, "(?<=\\(of )\\d+(?=\\))")
)
# str_extract(): extract text matching a regex pattern from a string.
# (?<=\\(of ): positive lookbehind — match digits that come after "(of ".
# \\d+: one or more digits — the region count we want.
# (?=\\)): positive lookahead — match digits followed by ")".
# Result: "# of Target Sequences with Motif(of 459)" → 459L.

n_bg_regions <- as.integer(
  stringr::str_extract(col8_header, "(?<=\\(of )\\d+(?=\\))")
)
# Same regex applied to the background column header.

cat(glue::glue(
  "Total input regions     : {n_input_regions}\n",
  "Total background regions: {n_bg_regions}"
), "\n")
# Inspect the extracted counts — they should match what you provided to HOMER.

# We now have: raw_tbl with 472 motif rows, n_input_regions, n_bg_regions.
# Next: We rename columns and compute derived fields for plotting.

# ── BLOCK 4: Rename columns and compute derived plotting fields ───────────────
# We rename HOMER's verbose column headers to clean shorthand, then compute
# the fields needed for the dot plot: neg_log10p (significance), enrichment
# (effect size), tf_name (y-axis label), and tf_family (for reference).
# This is the parse_homer_known_fn logic from the pipeline.

# Assumptions for this block:
#   raw_tbl — 9 columns in the fixed HOMER 5.1 column order.
#   pct_target and pct_bg are character strings containing "%" (e.g. "22.22%").
#   log_pvalue is the natural log of the p-value — a negative number.

colnames(raw_tbl) <- c(
  "motif_name",   # Full HOMER motif string, e.g. "Chop(bZIP)/MEF-Chop.../Homer".
  "consensus",    # Consensus binding sequence in IUPAC notation, e.g. "ATTGCATCAT".
  "pvalue",       # Binomial p-value as reported by HOMER (not used directly in plot).
  "log_pvalue",   # Natural log of p-value — negative number, larger magnitude = more significant.
  "qvalue",       # Benjamini-Hochberg corrected q-value computed internally by HOMER.
  "n_target",     # Absolute count of target peaks containing the motif.
  "pct_target",   # Percentage of target peaks with the motif — character string with "%".
  "n_bg",         # Absolute count of background peaks containing the motif.
  "pct_bg"        # Percentage of background peaks with the motif — character string with "%".
)
# We rename all 9 columns at once using positional assignment.
# Column order in HOMER 5.1 knownResults.txt is fixed — this is safe.

homer_tbl <- raw_tbl %>%
  dplyr::mutate(

    pct_target = as.numeric(stringr::str_remove(pct_target, "%")),
    # str_remove(): remove the first "%" from the string.
    # as.numeric(): convert the cleaned string to a number.
    # Result: "22.22%" → 22.22.

    pct_bg = as.numeric(stringr::str_remove(pct_bg, "%")),
    # Same operation for background percentage.

    neg_log10p = -log_pvalue / log(10),
    # Convert HOMER's natural log p-value to -log10(p) for plotting.
    # log_pvalue is negative (natural log of a small number).
    # Negating gives a positive value. Dividing by log(10) converts
    # from natural log to log10 scale. Higher = more significant.

    # Note: size = neg_log10p (not neg_log10q) is intentional. Significance is already
    # gated later below by the q-value filter; here p provides size discrimination *within*
    # the significant set. Most significant motifs have q floored at 0 by HOMER, so
    # -log10(q) would be Inf and collapse all strong hits to one capped dot size,
    # destroying visual ranking exactly where it matters. HOMER's natural-log p stays
    # finite and large, so p preserves fine separation among the top motifs.

    enrichment = pct_target / pct_bg,
    # Fold enrichment: motif frequency in target divided by frequency in background.
    # Values > 1: motif is enriched in target peaks relative to background.
    # Values < 1: motif is depleted in target peaks.
    # This is the effect size shown on the x-axis.

    tf_name = stringr::str_trim(
      stringr::str_extract(motif_name, "^[^(]+")
    ),
    # str_extract(): extract all characters before the first "(" in motif_name.
    # str_trim(): remove any leading/trailing whitespace from the result.
    # Example: "Chop(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer" → "Chop".

    tf_family = stringr::str_extract(motif_name, "(?<=\\()([^)]+)(?=\\))"),
    # Extract the TF family: text inside the first pair of parentheses.
    # Example: "Chop(bZIP)/MEF-..." → "bZIP".
    # Useful for colour-coding by family in custom plots.
  )
# dplyr::mutate(): add or modify columns. Returns a new tibble with same row count.

cat("homer_tbl", "\n\n")
cat("dim:", dim(homer_tbl)[1], "x", dim(homer_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(homer_tbl, 6), width = Inf)
cat("\n--- tail ---\n")
print(tail(homer_tbl, 6), width = Inf)
# We expect: 472 rows x 13 columns (9 original + 4 derived).
# Inspect neg_log10p and enrichment columns — first rows should show
# the strongest bZIP family enrichment.

n_expected <- nrow(raw_tbl)
n_observed <- nrow(homer_tbl)
status     <- ifelse(n_observed == n_expected, "OK", "MISMATCH — investigate")
cat(glue::glue("Expected: {n_expected} | Observed: {n_observed} | {status}"), "\n")
stopifnot(n_observed == n_expected)
# stopifnot(): halt if row count changed — mutate should never change row count.

# We now have: homer_tbl — 472 rows with all derived fields ready for filtering.
# Next: We filter by q-value and select the top N motifs for plotting.

# ── BLOCK 5: Filter motifs and select top N ───────────────────────────────────
# We filter to motifs passing the q-value cutoff, then keep the top_n most
# significant. If no motifs pass the cutoff, we fall back to the top_n by
# p-value and add a warning to the plot title.
# This matches the pipeline's filtering logic exactly.

# Assumptions for this block:
#   homer_tbl$qvalue — BH-corrected q-value from HOMER, numeric.
#   homer_tbl$neg_log10p — positive numeric, higher = more significant.
#   qval_cutoff and top_n — set in Block 1.

sig_tbl <- homer_tbl %>%
  dplyr::filter(qvalue < qval_cutoff)
# dplyr::filter(): keep rows where qvalue is below the cutoff.

n_significant <- nrow(sig_tbl)
cat(glue::glue(
  "Significant motifs (q < {qval_cutoff}): {n_significant} of {nrow(homer_tbl)}."
), "\n")

significance_warning <- FALSE
# We set this flag to TRUE if no motifs pass the filter — controls plot title.

if (n_significant == 0L) {
  # No motifs passed — use fallback: top_n by p-value regardless of significance.
  cat(glue::glue(
    "WARNING: No motifs passed q < {qval_cutoff}. ",
    "Showing top {top_n} by p-value with warning label."
  ), "\n")

  plot_tbl <- homer_tbl %>%
    dplyr::slice_max(neg_log10p, n = top_n)
  # slice_max(): keep the top_n rows with the highest neg_log10p.

  significance_warning <- TRUE

} else {
  plot_tbl <- sig_tbl %>%
    dplyr::slice_max(neg_log10p, n = top_n)
  # From the significant motifs, keep the top_n most significant.
}

cat("plot_tbl", "\n\n")
cat("dim:", dim(plot_tbl)[1], "x", dim(plot_tbl)[2], "\n\n")
cat("--- head ---\n")
print(head(plot_tbl, 6), width = Inf)
cat(glue::glue("Motifs to plot: {nrow(plot_tbl)}."), "\n")

# We now have: plot_tbl — up to top_n motifs ready for the dot plot.
# Next: We build the dot plot figure.

# ── BLOCK 6: Build the dot plot ───────────────────────────────────────────────
# We produce a dot plot following the pipeline's exact aesthetics.
# You can customise any element below — colors, sizes, themes, axis labels.
#
# Plot anatomy:
#   x-axis  : fold enrichment (pct_target / pct_bg).
#             Values > 1 mean the motif is more common in input than background.
#   y-axis  : TF name, ordered by neg_log10p (most significant at top).
#   dot size: -log10(p-value) — larger = more significant.
#   dot color: % of target peaks containing the motif — darker = higher %.
#   vertical dashed line at x=1: reference for no enrichment.
#
# Analytically: motifs in the upper-right (high enrichment, large/dark dots)
# are the most biologically meaningful — enriched AND significant.

# Build the plot title — two versions depending on significance_warning flag.
if (significance_warning) {
  plot_title <- glue::glue(
    "TF motif enrichment - {analysis_label}\n",
    "Input: {n_input_regions} regions | Background: {n_bg_regions} regions\n",
    "No significant motifs (q < {qval_cutoff}) — showing top {nrow(plot_tbl)} by p-value"
  )
} else {
  plot_title <- glue::glue(
    "TF motif enrichment - {analysis_label}\n",
    "Input: {n_input_regions} regions | Background: {n_bg_regions} regions\n",
    "Significant motifs (q < {qval_cutoff}): {n_significant} total | Showing top {nrow(plot_tbl)}"
  )
}
# glue(): inserts variable values into curly-brace placeholders in the string.
# \n: newline character — produces a multi-line title in the figure.

dotplot_gg <- ggplot2::ggplot(
  data    = plot_tbl,
  mapping = ggplot2::aes(
    x     = enrichment,                          # x-axis: fold enrichment (effect size).
    y     = reorder(tf_name, neg_log10p),        # y-axis: TF name ordered by significance.
    size  = neg_log10p,                          # dot size: significance.
    color = pct_target                           # dot color: % of target peaks with motif.
  )
) +

  ggplot2::geom_point() +
  # geom_point(): one dot per motif at its (enrichment, tf_name) position.

  ggplot2::scale_color_gradient(
    low  = "#fee8c8",                            # Light orange: low % of target peaks.
    high = "#b30000",                            # Dark red: high % of target peaks.
    name = "% target peaks\nwith motif"         # Legend label. \n = line break.
  ) +
  # ── CUSTOMISATION TIP ────────────────────────────────────────────────────
  # To change the color scheme, replace the hex codes above.
  # Examples:
  #   Blue gradient : low = "#deebf7", high = "#08519c"
  #   Green gradient: low = "#e5f5e0", high = "#006d2c"
  #   Use RColorBrewer::brewer.pal() to explore palettes.
  # ─────────────────────────────────────────────────────────────────────────

  ggplot2::scale_size_continuous(
    name  = "-log10(p-value)",                   # Legend label.
    range = c(2, 8)                              # Min and max dot diameter in points.
  ) +
  # ── CUSTOMISATION TIP ────────────────────────────────────────────────────
  # To change dot size range: range = c(min_size, max_size).
  # Larger values give more visual separation between significant and marginal motifs.
  # ─────────────────────────────────────────────────────────────────────────

  ggplot2::geom_vline(
    xintercept = 1,                              # Reference line at enrichment = 1 (no enrichment).
    linetype   = "dashed",
    color      = "grey50",
    linewidth  = 0.5
  ) +
  # Dots to the right of this line are enriched in the target relative to background.
  # Dots to the left are depleted — rarely shown after q-value filtering.

  ggplot2::labs(
    x     = "Fold enrichment (% target peaks / % background peaks)",
    y     = NULL,                                # No y-axis label — TF names are self-explanatory.
    title = plot_title
  ) +
  # ── CUSTOMISATION TIP ────────────────────────────────────────────────────
  # To change axis labels: replace the strings in x = "..." above.
  # To add a subtitle: add subtitle = "your subtitle text" here.
  # ─────────────────────────────────────────────────────────────────────────

  ggplot2::theme_classic(base_size = 12) +
  # theme_classic(): white background, axis lines only, no grid.
  # base_size = 12: base font size in points. Increase for presentations.

  ggplot2::theme(
    axis.text.y     = ggplot2::element_text(size = 10),  # TF name label size.
    legend.position = "right",                            # Legend position.
    plot.title      = ggplot2::element_text(
      size       = 10,
      lineheight = 1.3                                    # Line spacing for multi-line title.
    )
  )
  # ── CUSTOMISATION TIP ────────────────────────────────────────────────────
  # Common theme modifications:
  #   axis.text.y font size : element_text(size = 8)  ← smaller for many motifs
  #   legend position       : "bottom", "left", "none"
  #   base font size        : theme_classic(base_size = 14)  ← larger for slides
  # ─────────────────────────────────────────────────────────────────────────

# Print the plot to your R session viewer.
print(dotplot_gg)
# If running in JupyterLab: the plot appears inline below this cell.
# If running in RStudio: the plot appears in the Plots pane.

# We now have: dotplot_gg — a complete ggplot2 object.
# Next: We save the figure as PDF and PNG.

# ── BLOCK 7: Save figures ─────────────────────────────────────────────────────
# We save the plot in two formats matching the pipeline output.
# You can change dimensions, resolution, or file paths as needed.

# Create the output directory if it does not exist.
dir.create(figures_out_dir, showWarnings = FALSE, recursive = TRUE)
# dir.create(): create directory. showWarnings = FALSE: do not warn if it exists.
# recursive = TRUE: create all missing parent directories.

# Construct output file paths.
pdf_path <- file.path(figures_out_dir, glue::glue("{analysis_label}_motif_dotplot.pdf"))
png_path <- file.path(figures_out_dir, glue::glue("{analysis_label}_motif_dotplot.png"))
# file.path(): join directory and filename safely.
# glue(): insert analysis_label into the filename string.

# Calculate figure height dynamically based on number of motifs.
fig_height <- max(4, nrow(plot_tbl) * 0.3 + 2)
# Each motif row needs approximately 0.3 inches of vertical space.
# We add 2 inches for the title, axis labels, and margins.
# max(4, ...): ensure a minimum height of 4 inches for very small plots.

fig_width <- 8
# Fixed width of 8 inches. Increase to 10 or 12 for wider enrichment ranges.

# Save PDF — vector format, publication quality.
ggplot2::ggsave(
  filename = pdf_path,
  plot     = dotplot_gg,
  width    = fig_width,
  height   = fig_height,
  units    = "in",
  device   = "pdf"
)
cat(glue::glue("PDF saved: {pdf_path}"), "\n")

# Save PNG — raster format, 300 DPI for publication quality.
ggplot2::ggsave(
  filename = png_path,
  plot     = dotplot_gg,
  width    = fig_width,
  height   = fig_height,
  units    = "in",
  dpi      = 300,
  device   = "png"
)
cat(glue::glue("PNG saved: {png_path}"), "\n")

# ── BLOCK 8: Explore the full results table ───────────────────────────────────
# The plot shows only the top top_n motifs. Here we provide commands to
# explore the full homer_tbl for deeper analysis or custom filtering.

# View all significant motifs sorted by significance.
cat("\n── All significant motifs (q <", qval_cutoff, ") sorted by -log10(p) ──\n\n")
sig_sorted_tbl <- homer_tbl %>%
  dplyr::filter(qvalue < qval_cutoff) %>%              # Keep only significant motifs.
  dplyr::arrange(dplyr::desc(neg_log10p)) %>%          # Sort most significant first.
  dplyr::select(tf_name, tf_family, neg_log10p,        # Keep the most relevant columns.
                enrichment, pct_target, pct_bg, qvalue)

print(sig_sorted_tbl, n = Inf, width = Inf)
# n = Inf: print all rows, not just the first 10.
# width = Inf: show all columns without truncation.

cat(glue::glue("\nTotal significant motifs: {nrow(sig_sorted_tbl)}."), "\n")

# ── BLOCK 9: Repeat for a second analysis (optional) ─────────────────────────
# To plot a second analysis (e.g. g_13h_2h_down), copy Blocks 1-7,
# change homer_out_dir and analysis_label, and run again.
#
# Example:
#   homer_out_dir  <- "/path/to/homer_output/g_13h_2h_down"
#   analysis_label <- "g_13h_2h_down"
#
# All other parameters (top_n, qval_cutoff, colors) remain the same unless
# you want to change them for the second analysis.
#
# The pipeline produces figures for all analyses automatically when
# figures_in_r=true — this script is for interactive exploration only.
