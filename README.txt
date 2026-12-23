###############################################################################
# BUNINA LAB HOMER TF MOTIF ENRICHMENT PIPELINE                              #
###############################################################################

========================================
HOW TO USE — THE SHORT VERSION
========================================

  Everything below this section is detail. These four points are the whole
  workflow. Read point 3 before you interpret any result.


  ── 0. PUT IT WHERE IT BELONGS, AND GO THERE ────────────────────────────────

  Copy the pipeline folder into your project's pipelines/ directory:

      cp -rP <this pipeline folder> /your/project/pipelines/

  Placement matters if you use project-relative paths in comparisons.csv: the
  project directory is taken as two levels above this folder, i.e.

      <project>/pipelines/<this pipeline>/modify_this.sh

  Then change into the pipeline directory — REQUIRED:

      cd /your/project/pipelines/<this pipeline>

  Work in your own copy, not in the folder you were given. Everything below
  assumes you are inside it.


  ── 1. RUN IT ───────────────────────────────────────────────────────────────

    bash modify_this.sh     # dryRun=true as shipped: prints the plan, submits
                            # nothing

  You must be inside the pipeline folder (point 0) — it refuses to run from
  anywhere else.

  Read the printed plan. Then open modify_this.sh, set dryRun=false, and:

    bash modify_this.sh     # submits to SLURM

  Always bash, never sbatch. As shipped it runs on the bundled test data with
  no editing at all, so the first command above is a safe smoke test.
  See QUICK START for the full first-run walkthrough.


  ── 2. OPTIONAL — WHICH OF MY PEAKS CARRY A SIGNIFICANT MOTIF? ──────────────

  knownResults.txt tells you that N of your peaks contain a motif. It does not
  tell you WHICH N. get_peaks_for_motif.sh recovers them. It is plain bash and
  awk — no R, no environment to load.

  USE IT IN ONE OF THESE TWO WAYS. Nothing else is needed.


  (a) EVERY significant motif at once

    bash get_peaks_for_motif.sh \
        --dir homer_output/<name> --all-significant --out hits.bed

  One row per (peak, motif) pair, for every motif that passed the q-value
  cutoff.


  (b) ONE motif, named exactly as HOMER names it

  Copy the motif name verbatim out of column 1 of knownResults.txt — the whole
  string, including the family tag and the dataset:

    bash get_peaks_for_motif.sh --dir homer_output/<name> \
        --motif 'Chop(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer' --out chop.bed

  QUOTE IT in single quotes, as above: the name contains parentheses, which
  the shell would otherwise try to interpret.

  Use the FULL name rather than a short one. A short name is ambiguous — "Chop"
  also matches CEBP:CEBP(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer, whose DATASET
  name contains it, and "Sox2" matches Sox21 and OCT4-SOX2-TCF-NANOG as well.
  The full name matches exactly one motif, every time. The tool prints which
  motifs it matched, so you can always see what you got.

  To see the available names:

    bash get_peaks_for_motif.sh --dir homer_output/<name> --list


  Output of both forms is BED6+2: chrom, start, end, peak, n_motifs, strand,
  motif, significant. Full detail in PER-PEAK MOTIF OUTPUT (STEP 6).


  ── 3. READ THIS BEFORE INTERPRETING ANY RESULT ─────────────────────────────

  THE REGIONS HOMER ANALYSED MAY NOT BE THE REGIONS YOU SUBMITTED.

  findMotifsGenome.pl applies its own internal checks before the enrichment
  ever runs. It removes co-bound and overlapping peaks through mergePeaks, and
  it discards regions it cannot use — off the end of a chromosome, on a contig
  absent from the genome, zero length. It does this SILENTLY: HOMER reports
  only a COUNT of what it kept, never a list of what it dropped.

  So knownResults.txt may be describing fewer peaks than you handed it, and
  every percentage in it is out of THAT number, not out of yours.

  ESTABLISH WHETHER THIS HAPPENED TO YOUR RUN BEFORE YOU INTERPRET ANYTHING.

  Both tools in point 2 print three numbers in their header, and warn when
  they disagree:

    # peaks submitted    : N    your input BED
    # used by ENRICHMENT : N    knownResults.txt "(of N)"
    # returned by STEP 6 : N    peak_motif_matrix.tsv

    all three equal  ->  nothing was dropped; proceed
    any disagreement ->  read the warning they print before going further

  This is not hypothetical. Two measured runs:

    A deliberate test, 33 peaks of which 3 were unusable:
        submitted .............. 33
        used by the ENRICHMENT . 30     findMotifsGenome dropped all three
        returned by STEP 6 ..... 33     annotatePeaks kept all three
    The two HOMER programs disagreed with each other about the same input.

    A clean run, 305 peaks selected because the per-peak scan said they carry
    the Atf3 motif:
        submitted / used / returned ... 305 / 305 / 305
    and the enrichment independently confirmed 100.00% of them carry it.

  THE LIMIT, STATED HONESTLY: when the three numbers disagree, WHICH peaks
  were dropped cannot be recovered afterwards. HOMER only writes that list if
  findMotifsGenome.pl was given -dumpFasta, and this pipeline does not pass it.
  The tools tell you a drop occurred and that the identities are unavailable,
  rather than guessing. Note also that the "count agreement : N / N motifs
  exact" line in the summary does NOT detect this — see PER-PEAK MOTIF OUTPUT
  (STEP 6), "BUT THE AGREEMENT LINE IS NOT A DROP DETECTOR".


========================================
OVERVIEW
========================================

This pipeline runs HOMER findMotifsGenome.pl to identify enriched transcription
factor binding motifs in chromatin accessibility regions (e.g. ATAC-seq peaks).
It accepts user-provided input (foreground) and background BED files, handles
chromosome naming automatically, runs motif enrichment, and produces dot plot
figures automatically.

  ---------------------------------------------------------------------------
  THIS COPY ADDS PER-PEAK MOTIF OUTPUT (STEP 6)
  ---------------------------------------------------------------------------
  knownResults.txt reports only the PERCENTAGE of target and background regions
  carrying each motif. It never records WHICH peaks those are, so an enriched
  motif cannot be traced back to coordinates.

  STEP 6 closes that gap: it re-scans the foreground with the same known-motif
  library HOMER used and writes a table of one row per
  (peak x significant motif), optionally joined to your own DESeq2 statistics.

  Three parameters are new: de_novo, motif_position, res_rds. See PARAMETERS.
  ---------------------------------------------------------------------------

Pipeline steps:
  1. Tool verification    — verify binaries, subscripts, R script, motif library.
  2. Preflight checks     — verify genome, input files, output directory.
  3. BED preparation      — publish final BED paths, write the per-analysis audit CSV.
                            (chr stripping itself happens earlier, on the login
                            node, inside modify_this.sh — see BED FILE REQUIREMENTS.)
  4. Motif enrichment     — run findMotifsGenome.pl for this analysis.
  5. Figure generation    — dot plot figures in PDF and PNG (if figures_in_r=true).
  6. Per-peak motifs      — NEW. recover which peaks carry each motif, and build
                            the joined peak x motif table.

One SLURM job is submitted PER COMPARISON (per row of comparisons.csv), not one
job for the whole run. The user only edits one file: modify_this.sh.

========================================
REQUIREMENTS
========================================

  - SLURM workload manager (MDC Berlin HPC cluster).
  - Shared HOMER conda environment (already installed — do not reinstall):
      /fast/AG_Bunina/software_2/conda_envs/homer_env
    Contains: HOMER 5.1 (bioconda) with hg38 v7.0 genome pre-installed.
  - Shared R plotting conda environment (already installed — do not reinstall):
      /fast/AG_Bunina/software_2/conda_envs/r_homer_plot_env
    Contains: R 4.5.3 with ggplot2, dplyr, stringr, readr, glue, optparse.
  - Input BED files prepared by the user (see BED FILE REQUIREMENTS below).

========================================
QUICK START
========================================

  1. Copy the pipeline folder into your project's pipelines/ directory:
       cp -rP <this pipeline folder> /your/project/pipelines/

     Placement matters if you use project-relative paths in comparisons.csv:
     the project directory is taken as two levels above this folder, i.e.
       <project>/pipelines/<this pipeline>/modify_this.sh

  2. Change into the pipeline directory — REQUIRED:
       cd /your/project/pipelines/<this pipeline>

     modify_this.sh refuses to run from anywhere else, and refuses to be
     submitted with sbatch. This is the same rule for every pipeline in the
     group: run it with bash, from inside its own folder.

     (Internally this version derives its own location from the script path, so
     a wrong directory would in fact still resolve. The check is enforced anyway
     so that one habit works across all our pipelines rather than each having
     its own rule.)

  3. SMOKE TEST FIRST — the pipeline ships ready to run on bundled test data,
     with no editing at all. As shipped: dryRun=true, input_mode="single",
     pointing at test_data/example_input.bed vs test_data/example_background.bed.

       bash modify_this.sh          # dry run, prints the plan and exits

     Then set dryRun=false and run it again to submit one real job on the test
     data. It completes in a few minutes and produces every output type,
     including the new STEP 6 peak x motif table. Delete homer_output/ when
     you are satisfied.

     While homer_output/TEST exists, try the peak-retrieval tool on it — it is
     the quickest way to see what STEP 6 gives you, and its header is where you
     check whether HOMER dropped any of your peaks:

       bash get_peaks_for_motif.sh --dir homer_output/TEST --all-significant

     See HOW TO USE point 2, and PER-PEAK MOTIF OUTPUT (STEP 6).

     To smoke-test csv mode instead, set input_mode="csv". The bundled
     comparisons.csv already names example_input_1.bed and _2.bed and will
     submit two jobs. Note that it reads them from the GROUP MASTER COPY by
     absolute path, not from your own test_data/ — see the NOTE in step 4 for
     why, and replace those rows with your own paths before doing real work.

  4. Open modify_this.sh and set your own parameters:
       vim modify_this.sh

     At minimum: email, input_mode, and either input_csv (csv mode) or
     input_bed + background_bed (single mode). For per-peak motif output also
     consider de_novo, motif_position and res_rds — see PARAMETERS.

     NOTE: the bundled comparisons.csv points at ABSOLUTE paths in the shared
     lab test-data folder:

       /fast/AG_Bunina/lab_pipelines/test_data/homer/

     This is deliberate, and it is worth understanding before you edit it.

     A CSV is plain text — modify_this.sh reads its rows with `read -r`, so a
     ${pipeline_dir} written inside the CSV would be taken literally and never
     expanded. That leaves only two possible forms, and only one of them
     survives being copied:

       project-relative  pipelines/<folder>/test_data/example_input_1.bed
                         breaks the moment the folder is renamed or copied,
                         because the row names the folder.
       absolute          always resolves, from any copy, under any name, in
                         any project — as long as the target still exists.

     The shared test-data folder sits outside any one pipeline copy and is not
     renamed when a copy is, so the absolute form is what keeps the bundled
     smoke test working everywhere. Single mode does not need this: its
     input_bed and background_bed are shell variables built from
     ${pipeline_dir}, so they always follow this folder.

     TWO CONSEQUENCES:

       - csv mode's smoke test reads from the shared folder, NOT from your own
         test_data/. Your local copies of those BED files are used by single
         mode only. If the shared folder is ever moved, renamed or
         unreachable, the csv smoke test fails while the single-mode one still
         works.
       - REPLACE THESE ROWS WITH YOUR OWN PATHS for real work. They exist only
         to make the bundled smoke test runnable; nothing in your analysis
         should point at the shared folder.

     Your own rows may be absolute, or project-relative to YOUR project root
     (the directory two levels above this folder) — both are accepted.

  5. Always do a dry run first:
       Set dryRun=true in modify_this.sh, then run:
       bash modify_this.sh

  6. Review the dry run output. If everything looks correct, set dryRun=false
     and run:
       bash modify_this.sh

  The pipeline will be submitted to SLURM automatically. You will receive
  email notifications when the job starts, ends, or fails.

  IMPORTANT: always run this script with bash, not sbatch:
       bash modify_this.sh   ← correct
       sbatch modify_this.sh ← wrong — do not do this

========================================
FILE STRUCTURE
========================================

  bunina_lab_homer_tf_motif_peak_motifs_<date>/
  ├── modify_this.sh              ← THE ONLY FILE YOU NEED TO EDIT
  ├── submit_homer_job.sh         ← sbatch helper, one job per comparison (do not edit)
  ├── run_homer.sh                ← SLURM job body, runs STEPS 1-6 (do not edit)
  ├── comparisons.csv             ← the input manifest (ships with test_data
  │                                  example rows — replace with your own)
  ├── how_to_plot_results.R       ← interactive R script for custom figures
  ├── get_peaks_for_motif.sh      ← "which peaks carry motif X?"  (shell)
  ├── scripts/
  │   ├── 01_preflight.sh         ← genome / input / output verification (do not edit)
  │   ├── 02_strip_chr.sh         ← publishes final BED paths + audit CSV (do not edit)
  │   ├── 03_run_homer.sh         ← HOMER execution (do not edit)
  │   ├── 04_plot_results.sh      ← figure generation wrapper (do not edit)
  │   ├── homer_motif_dotplot.R   ← R plotting script (do not edit)
  │   ├── 05_peak_motifs.sh       ← NEW. per-peak motif recovery (do not edit)
  │   └── peak_motif_table.R      ← NEW. builds the peak x motif table (do not edit)
  ├── test_data/
  │   ├── example_input.bed       ← single-mode example input    (200 peaks)
  │   ├── example_background.bed  ← example background BED    (71,199 peaks)
  │   ├── example_input_1.bed     ← csv-mode example input 1    (459 peaks)
  │   ├── example_input_2.bed     ← csv-mode example input 2    (941 peaks)
  │   ├── example_input_background.bed ← small background, kept for reference
  │   └── example_comparisons.csv ← example CSV for multi-analysis testing
  ├── CONDA_ENV_NOTES.txt         ← HOMER environment documentation
  ├── CONDA_R_ENV_NOTES.txt       ← R plot environment documentation
  └── README.txt                  ← this file

  NOTE: 02_strip_chr.sh no longer strips anything, despite its name. Stripping
  moved into modify_this.sh so it happens ONCE on the login node, before any
  job is submitted — otherwise parallel jobs sharing a background BED would
  race on the same output file. The script is kept under its original name
  because it still publishes the final paths and writes the audit CSV.

========================================
PARAMETERS (modify_this.sh)
========================================

  Only edit modify_this.sh. Parameters are grouped into three sections:

  ── ALWAYS CHANGE ──────────────────────────────────────────────────────────

    dryRun          Set to true for a test run (recommended first).
                    Set to false for the real run.

    email           Your email address for SLURM job notifications.

    figures_in_r    Set to true to automatically generate dot plot figures
                    after HOMER completes (default: true).
                    Set to false to skip figure generation.
                    how_to_plot_results.R is always available for interactive
                    use regardless of this setting.

    input_mode      "single" — one input + background pair set as variables.
                    "csv"    — multiple analyses defined in a CSV file.

    analysis_name   Short label for this analysis (single mode only).
                    Used to name the output subdirectory.
                    Use only letters, numbers, and underscores.

    input_bed       Absolute path to your input (foreground) BED file
                    (single mode only).

    background_bed  Absolute path to your background BED file
                    (single mode only).

    input_csv       Absolute path to your comparisons CSV file (csv mode only).
                    Format — three columns with header:
                      analysis_name,input_bed,background_bed

                    BED paths may be ABSOLUTE, or RELATIVE to the project
                    directory (two levels above this pipeline folder). Relative
                    paths are recommended: they survive the pipeline folder
                    being copied to another project. The previous version of
                    this pipeline required absolute paths, and its manifest
                    silently kept pointing at the OLD project after a copy.

  ── CHANGE ONLY IF YOU HAVE A REASON ───────────────────────────────────────

    output_dir      Output directory. Default: homer_output/ inside the
                    pipeline directory.
                    TIP: give each parameter combination its own output_dir.
                    The pipeline skips any analysis whose knownResults.txt
                    already exists, so re-running with a different de_novo or
                    motif_position setting into the SAME directory will skip
                    the work you wanted to redo.

    homer_threads   CPU threads for HOMER (-p flag). Default: 4.
                    If you increase this, the SLURM job will automatically
                    request the matching number of CPUs.

    genome          HOMER genome label. Default: hg38.
                    Change only if working with a different organism.

    top_n           Number of top motifs to show in the dot plot. Default: 30.

    qval_cutoff     q-value cutoff for significance filtering. Default: 0.05.
                    If no motifs pass this cutoff, the top top_n motifs by
                    p-value are shown with a warning label on the plot.
                    NOTE this cutoff also filters the STEP 6 peak x motif
                    table. If no motif is significant, that table is EMPTY —
                    correctly so, but check the *_peak_motif_summary.txt to
                    distinguish "no significant motifs" from a failure.

  ── NEW IN THIS COPY ────────────────────────────────────────────────────────

    de_novo         BOOLEAN. Default: FALSE.
                    false — appends -nomotif: known-motif enrichment only.
                    true  — also runs de novo discovery at lengths 8/10/12,
                            which is what the previous pipeline version always
                            did (it never passed -nomotif).

                    NOTE the default DIFFERS from the previous version.

                    knownResults.txt is IDENTICAL either way — verified
                    byte-for-byte by md5 on a 1,523 vs 80,463 peak run. So this
                    switch never changes known-motif results; it only decides
                    whether the de novo outputs (homerMotifs.motifs8/10/12,
                    homerResults/, nonRedundant.motifs) are produced.

                    Cost measured on 1,523 foreground vs 80,463 background:
                      de_novo=false   ~10 min
                      de_novo=true    ~30 min

    motif_position  BOOLEAN. Default: FALSE. Chooses the STEP 6 tool.

                    false — annotatePeaks.pl -nmotifs
                            Writes peak_motif_matrix.tsv: one row per
                            foreground peak, one column per known motif, the
                            value being the NUMBER OF MOTIF SITES in that peak.
                            Fast (~15 s for 472 motifs).

                    true  — findMotifsGenome.pl -find
                            Writes motif_occurrences.tsv: one row per motif
                            SITE, with the offset within the peak, the strand,
                            and the log-odds score. Use this when you need to
                            know WHERE in the peak the motif sits.
                            Slower (~45 s), and much larger output.

                    Both reproduce the "# of Target Sequences with Motif"
                    counts in knownResults.txt EXACTLY — verified on all 472
                    motifs, difference zero. The peak_motif_table.R step
                    re-checks this on every run and logs the agreement.

    res_rds         STRING. OPTIONAL. Default: "" (no annotation).
                    Path to a DESeq2 results RDS whose region IDs use the
                    "chr-start-end" convention. When set, the STEP 6 table
                    gains baseMean, log2FoldChange, padj, annotation and
                    distanceToTSS for every peak — so an enriched motif can be
                    read directly against your own differential-accessibility
                    statistics.

                    May be absolute or relative to the project directory.

  ── DO NOT CHANGE ───────────────────────────────────────────────────────────

    All tool paths are derived automatically from the shared conda environments.
    Do not change these unless the environments have been moved or recreated
    by the lab administrator.

========================================
INPUT MODES
========================================

  Single mode (input_mode="single"):
    Provide one input BED file and one background BED file as variables in
    modify_this.sh. One HOMER analysis is run per pipeline execution.
    To run multiple comparisons, copy the pipeline folder, change into each
    copy, and set different paths in modify_this.sh.

  CSV mode (input_mode="csv"):
    Provide a CSV file listing multiple analyses. 
    All analyses run in their specific SLURM jobs, simultaneously. 
    CSV format:

      analysis_name,input_bed,background_bed
      stroke_24h_up,/path/to/stroke_up.bed,/path/to/background.bed
      stroke_24h_down,/path/to/stroke_down.bed,/path/to/background.bed

    Rules:
      - Header row is required.
      - analysis_name must contain only letters, numbers, and underscores.
      - All paths must be absolute.
      - No spaces around commas.

========================================
BED FILE REQUIREMENTS
========================================

  - Standard BED format: at minimum three columns (chrom, start, end).
  - Chromosome naming: either UCSC-style (chr1, chr2, chrX) or Ensembl-style
    (1, 2, X) is accepted. The pipeline detects and strips the chr prefix
    automatically — you do not need to prepare nochr versions yourself.
  - Coordinates: 0-based half-open intervals (standard BED convention).
  - The input and background BED files must use the same coordinate system
    and reference assembly (GRCh38 / hg38).
  - The original BED files are never modified, and their directory does not
    need to be writable. If chr stripping is needed, the stripped copy goes to

        output_dir/stripped_beds/<basename>_<hash>_nochr.bed

    where <hash> is the first 8 characters of the md5 of the SOURCE path. The
    hash disambiguates two different source files that share a basename.

    Stripping happens ONCE, on the login node, inside modify_this.sh — before
    any SLURM job is submitted. This matters because several comparisons
    usually share one background BED: if each job stripped it itself, parallel
    jobs would race writing the same file. Already-stripped copies are reused
    within a run.

    (An earlier version of this README said the stripped file is written
    "alongside the original". That described an older pipeline version and is
    no longer true.)

  - PEAK NAMES (column 4): optional. Column 4 is the key STEP 6 uses to map a
    motif hit back to a peak.

    If column 4 holds UNIQUE names, they are used as-is.

    If it does not — "." for every row is common, and the bundled test data is
    like this — STEP 6 generates peak_1..peak_N itself, in file order, and
    writes two derived copies into the analysis directory:
        foreground_named.bed         (chr-prefixed, the mapping key)
        foreground_named_nochr.bed   (what HOMER scans)
    Both come from the same source in the same order, so the mapping is exact.
    The log says which path it took.

    This matters because HOMER, given ".", invents IDs of its own (e.g.
    "1-103") that correspond to nothing in your input file — which would make
    the mapping impossible. Generating the names ourselves avoids that.

    Only STEP 6 is affected. The enrichment run does not use names at all.

    Note names are unique only WITHIN a file — peak_1 in the foreground and
    peak_1 in the background are different regions.

========================================
OUTPUT STRUCTURE
========================================

  output_dir/
  ├── <analysis_name>/
  │   ├── knownResults.txt              ← primary result: known motif enrichment table
  │   ├── knownResults/                 ← per-motif files, only for motifs that
  │   │                                    reached p < 0.05 — NOT all 472
  │   ├── homerResults.html             ← de novo results      (de_novo=true only)
  │   ├── homerMotifs.motifs8/10/12     ← de novo motif files  (de_novo=true only)
  │   ├── nonRedundant.motifs           ← de novo, deduplicated (de_novo=true only)
  │   ├── homer.log                     ← HOMER's internal log for this analysis
  │   ├── processed_comparisons.csv     ← final BED paths for THIS analysis
  │   ├── <name>_motif_dotplot.pdf      ← dot plot figure (if figures_in_r=true)
  │   ├── <name>_motif_dotplot.png      ← dot plot figure (if figures_in_r=true)
  │   │
  │   │   ── STEP 6 outputs, NEW IN THIS COPY ──
  │   ├── foreground_named.bed          ← only if your BED column 4 was not unique
  │   ├── foreground_named_nochr.bed    ← only if your BED column 4 was not unique
  │   ├── peak_motif_matrix.tsv         ← motif_position=false: peaks x motifs,
  │   │                                    value = number of sites in that peak
  │   ├── motif_occurrences.tsv         ← motif_position=true: one row per motif
  │   │                                    SITE (offset, strand, score)
  │   ├── <name>_peak_motif_table.csv.gz ← THE JOINED TABLE. one row per
  │   │                                    (peak x significant motif)
  │   ├── <name>_peak_motif_summary.txt ← counts + the agreement check
  │   └── peak_motifs_annotate.log      ← tool stderr (or _find.log)
  ├── logs/
  │   ├── slurm_<analysis_name>_<job_id>.out   ← SLURM standard output
  │   ├── slurm_<analysis_name>_<job_id>.err   ← SLURM standard error
  │   └── pipeline_run_<analysis_name>_<timestamp>.log  ← pipeline progress
  └── stripped_beds/                    ← chr-stripped BED copies (see above)

  NOTE on the two corrections relative to the previous version's README:
    - processed_comparisons.csv is written PER ANALYSIS, inside the analysis
      directory, in every input mode. The previous README placed it at the
      output root and marked it "csv mode only".
    - the pipeline log name now includes <analysis_name>. Without it, jobs
      submitted in the same second shared one filename and their output
      interleaved, because the log is written with "tee -a".

  The primary file for enrichment statistics is knownResults.txt: one row per
  known motif with p-value, q-value, percent target peaks, percent background
  peaks, and the motif consensus.

  The primary file for PEAK-LEVEL work is <name>_peak_motif_table.csv.gz.
  Columns: name, region, motif, n_motifs, best_score, qvalue, enrichment,
  n_target, pct_target, pct_bg — plus baseMean, log2FoldChange, padj,
  annotation, distanceToTSS when res_rds is set.

  best_score is NA in matrix mode. annotatePeaks.pl -nmotifs returns counts,
  not scores, and -mscore CANNOT be added to get them: HOMER returns an
  all-zero column when -nmotifs and -mscore are combined. Scores are available
  only via motif_position=true.

  A CAUTION on the background columns: pct_bg and n_bg come from HOMER, which
  GC-WEIGHTS background sequences. Those counts are therefore non-integer and
  cannot be reproduced by any re-scan. Only the TARGET counts are reproducible,
  and only those are checked by the agreement test. HOMER also removes the
  target peaks from the supplied background before testing, so the reported
  background total is smaller than the file you provided.

========================================
INTERACTIVE R FIGURES
========================================

  The pipeline automatically produces PDF and PNG dot plot figures for each
  analysis when figures_in_r=true. These are written to the analysis output
  subdirectory alongside the HOMER results.

  For interactive exploration or customization of figures, use:
    how_to_plot_results.R

  This script is in the pipeline root directory and can be copied into any
  R session (JupyterLab, RStudio, or any R console). It walks through every
  step with detailed comments and includes customisation tips for colors,
  thresholds, and plot aesthetics.

  Required R packages: ggplot2, dplyr, stringr, readr, glue.
  Available in the pipeline R conda env or installable via:
    install.packages(c("ggplot2","dplyr","stringr","readr","glue"))

========================================
RESUMING A FAILED RUN
========================================

  If the pipeline fails partway through (e.g. SLURM job timeout), it can be
  resumed without repeating completed work:
    - HOMER step     : skips any analysis where knownResults.txt already exists.
    - Figure step    : skips any analysis where both PDF and PNG already exist.
    - Peak-motif step: skips the SCAN if peak_motif_matrix.tsv (or
                       motif_occurrences.tsv) already exists, and skips the
                       TABLE if <name>_peak_motif_table.csv.gz already exists.

  To resume: fix the issue, then run bash modify_this.sh again.

  The same skip logic is what makes re-running with a CHANGED parameter
  surprising. If you switch de_novo or motif_position and re-run into the same
  output_dir, the step you wanted to redo is skipped because its output is
  already there. Either give the new run its own output_dir (recommended), or
  delete the specific file you want regenerated:

    de_novo changed          -> delete knownResults.txt (and homerResults*)
    motif_position changed   -> delete peak_motif_matrix.tsv OR
                                motif_occurrences.tsv, AND the
                                *_peak_motif_table.csv.gz
    qval_cutoff / res_rds    -> delete *_peak_motif_table.csv.gz only
      changed                   (the scan output is threshold-independent and
                                 can be reused)

========================================
REFERENCE GENOME
========================================

  HOMER genome label    : hg38 v7.0
  Assembly              : Ensembl GRCh38 primary assembly (soft-masked)
  Chromosome naming     : Ensembl-style, no chr prefix (1, 2, X, Y, MT)
  Annotation            : Ensembl ENST transcript IDs
  Genome source         : Bundled with bioconda homer=5.1
  Exact Ensembl release : Not recorded — bundled internally by bioconda homer=5.1.

  Note: HOMER's package description calls this genome "UCSC hg38" but the
  installed files use Ensembl-style chromosome naming. See CONDA_ENV_NOTES.txt
  for full details.

========================================
PER-PEAK MOTIF OUTPUT (STEP 6)
========================================

  WHAT PROBLEM IT SOLVES

  knownResults.txt tells you that, say, 86 of your foreground peaks contain the
  Atf4 motif. It does not tell you WHICH 86. STEP 6 recovers them.

  HOW IT WORKS

  It re-scans the foreground BED against the SAME known-motif library HOMER
  used for enrichment:

    <homer_env>/share/homer/data/knownTFs/vertebrates/known.motifs   (472 motifs)

  This is valid because each motif's detection threshold is stored in the motif
  file itself, and is IDENTICAL between this shipped library and the per-run
  knownResults/known*.motif files — HOMER does not re-optimise known-motif
  thresholds. The library must be used rather than the per-run files because
  HOMER writes a known*.motif file only for motifs that reached p < 0.05, not
  for all 472. Measured on two test runs: 21 files out of 472 in one, 82 in the
  other, the cut falling in both cases between p=1e-2 (written) and p=1e-1
  (not written). So the per-run files are a p-value-dependent SUBSET and cannot
  be used as a fixed library.

  The library has exactly 472 motifs, matching the 472 rows of knownResults.txt
  one-for-one. If those two numbers ever disagree, STEP 6 logs a warning: the
  counts would no longer be comparable.

  TWO FILES, AND WHICH ONE YOU WANT

    <name>_peak_motif_table.csv.gz   LONG. One row per (peak, motif) pair where
                                    the motif is PRESENT, restricted to motifs
                                    that passed qval_cutoff. This is the one to
                                    use for the usual question.
                                    Columns: name, region, motif, n_motifs,
                                    best_score, pvalue, qvalue, enrichment,
                                    n_target, pct_target, pct_bg

    peak_motif_matrix.tsv           WIDE. annotatePeaks.pl raw output: every
                                    foreground peak x every motif in the
                                    library, counts including zeros, regardless
                                    of significance. Dimensions are
                                    (n_peaks + 1) x (9 + 471): nine leading
                                    columns (PeakID, Chr, Start, End, Strand,
                                    Peak Score, Focus Ratio/Region Size, CpG%,
                                    GC%) then one column per motif.

                                    471, NOT 472: annotatePeaks.pl COLLAPSES
                                    the duplicated RORgt entry, while
                                    findMotifsGenome.pl keeps both. So
                                    knownResults.txt has 472 rows and the
                                    matrix has 471 motif columns, and that is
                                    correct, not a loss. See the note on the
                                    agreement line below.

  Its size is fixed by the library and your input. The CSV's is not: its row
  count equals the SUM of "# of Target Sequences with Motif" over the motifs
  that passed the cutoff.

  THE USUAL QUESTION: WHICH PEAKS CARRY MOTIF X?

  get_peaks_for_motif.sh does this for you, so you do not have to write the
  filtering yourself. Plain bash and awk — no R, nothing to load.

  TWO WAYS TO CALL IT. These are the only two you need.

    # (a) every significant motif at once
    bash get_peaks_for_motif.sh --dir homer_output/<name> --all-significant
    bash get_peaks_for_motif.sh --dir homer_output/<name> --all-significant --out hits.bed

    # (b) one motif, named exactly as in column 1 of knownResults.txt
    bash get_peaks_for_motif.sh --dir homer_output/<name> \
        --motif 'Chop(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer'
    bash get_peaks_for_motif.sh --dir homer_output/<name> \
        --motif 'Chop(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer' --out chop.bed

    # to see the available names
    bash get_peaks_for_motif.sh --dir homer_output/<name> --list

  Single-quote the motif name. It contains parentheses, which an unquoted
  shell would try to interpret.

  Output is BED6+2: chrom, start, end, peak, n_motifs, strand, motif,
  significant. n_motifs is how many copies of that motif are in that peak.

  THREE THINGS IT DOES FOR YOU

  1. It reports against the peaks HOMER ACTUALLY ANALYSED. If you supplied
     1000 peaks and HOMER used 650, it prints both numbers and warns; counts
     are out of 650. A silent drop would otherwise make the answer wrong.

  2. It works for NON-SIGNIFICANT motifs. It reads peak_motif_matrix.tsv, not
     the CSV, so a TF you have a prior hypothesis about is reachable even if it
     did not pass the cutoff. The "significant" column tells you which it was.

  3. It tells you exactly which motifs it matched, before printing any peak.
     THIS IS WHY YOU SHOULD PASS THE FULL NAME. --motif is matched as a
     pattern against the whole motif name, so a short one can catch more than
     you meant:

       --motif 'Chop'   matches 2 motifs — Chop(bZIP)/... AND
                        CEBP:CEBP(bZIP)/MEF-Chop-ChIP-Seq(...), whose DATASET
                        name contains "Chop"
       --motif 'Sox2'   matches 3 — Sox2, Sox21, and OCT4-SOX2-TCF-NANOG

     The full name from knownResults.txt matches exactly one motif, every
     time. If you do use a short name, read the "matched N motif(s)" lines the
     tool prints and check you got what you wanted.

  Doing it by hand instead:

  In R, from the long table:

    tb <- readr::read_csv("<name>_peak_motif_table.csv.gz")

    # peaks carrying one motif -- n_motifs is how many copies are in that peak
    chop <- dplyr::filter(tb, grepl("^Chop", motif))

    # peaks carrying any bZIP-family motif
    dplyr::filter(tb, grepl("bZIP", motif))

    # peaks carrying several distinct significant motifs
    dplyr::count(tb, region, sort = TRUE)

  At the shell, straight to a BED you can feed elsewhere:

    zcat <name>_peak_motif_table.csv.gz \
      | awk -F, 'NR>1 && $3 ~ /^Chop/ {split($2,a,"-"); print a[1]"\t"a[2]"\t"a[3]"\t"$1}' \
      > chop_peaks.bed

  IF YOUR MOTIF IS NOT IN THE CSV

  The CSV contains ONLY motifs that passed qval_cutoff. If you have a prior
  hypothesis about a TF that did not reach significance, it is absent from the
  CSV entirely -- that is not a bug. Go to the wide matrix instead:

    COL=$(head -1 peak_motif_matrix.tsv | tr '\t' '\n' | grep -n "^Chop(bZIP)" | cut -d: -f1)
    awk -F'\t' -v c="$COL" 'NR>1 && $c+0>0 {print $1}' peak_motif_matrix.tsv

  MAPPING BACK TO YOUR ORIGINAL PEAKS

  The "region" column holds HOMER's processed intervals, and "name" holds the
  peak_N identifiers this pipeline assigned. foreground_named.bed is what maps
  peak_N back to your input BED. If your peaks were named, or carried extra
  columns you need, join through that file rather than parsing "region".

  ALWAYS CHECK <name>_peak_motif_summary.txt FIRST. It reports how many motifs
  passed the q-value cutoff and, critically, the agreement line:

    count agreement          : 472 / 472 motifs exact

  If that is not N / N exact, the recovered peak sets do not match what HOMER
  reported and the table should not be trusted.

  ONE CAVEAT ON THAT COUNT: HOMER's shipped known.motifs holds 472 entries but
  only 471 DISTINCT names. RORgt(NR)/EL4-RORgt.Flag-ChIP-Seq(GSE56019)/Homer
  appears twice, with identical consensus, p-value and counts. So

    count agreement          : 472 / 472 motifs exact

  is counting one motif twice; the true figure is 471 distinct motifs. This is
  a duplicate in HOMER's own library, not a fault in the pipeline, and it does
  not affect the agreement check itself. It does matter if you write your own
  code: DE-DUPLICATE ON MOTIF NAME before any join or lookup keyed on it, or
  the duplicate silently becomes a many-to-one match. get_peaks_for_motif.sh
  already handles it.

  BUT THE AGREEMENT LINE IS NOT A DROP DETECTOR -- READ THIS ONCE

  HOMER runs TWO different programs over your peaks, and they DO NOT FILTER THE
  SAME WAY:

    findMotifsGenome.pl   the enrichment (knownResults.txt). Also does
                          mergePeaks co-bound removal and GC autonormalization.
    annotatePeaks.pl      STEP 6 (peak_motif_matrix.tsv). Does neither.

  Measured on a deliberate test -- 33 peaks, 3 of them unusable (off the end of
  a chromosome, a contig not in the genome, zero length):

    submitted .............. 33
    used by the ENRICHMENT . 30    findMotifsGenome dropped all three
    returned by STEP 6 ..... 33    annotatePeaks kept all three

  The agreement line still read "472 / 472 motifs exact", because it compares
  PER-MOTIF counts and the dropped peaks carried no motifs. Only the ROW COUNTS
  differed. So a silent drop can pass that check.

  get_peaks_for_motif.sh therefore compares THREE numbers and warns when they
  disagree: the submitted peaks, "(of N)" from knownResults.txt, and the matrix
  rows. Run it and read its header before trusting a peak list.

  CAN THE DROPPED PEAKS BE NAMED? ONLY IF -dumpFasta WAS USED

  HOMER records only a COUNT of the foreground it used -- "(of N)" in
  knownResults.txt and "Co-bound by 1 peaks: N" in its log. It never writes the
  list. Passing -dumpFasta to findMotifsGenome.pl makes it write target.fa,
  whose headers ARE that list (verified: the three bad peaks above were named
  exactly). The headers are your column-4 names, so they are only useful if the
  input BED carried unique ones.

  This pipeline does NOT pass -dumpFasta. For runs already finished, which
  peaks the enrichment dropped cannot be recovered -- only that some were. The
  tools say so explicitly rather than guessing.

  An EMPTY table is a legitimate result: it means no motif passed qval_cutoff,
  not that the step failed. The summary file distinguishes the two.

========================================
PROVENANCE OF THIS COPY
========================================

  Cloned from bunina_lab_homer_tf_motif_09_07_2026_at_21_55 on 2026-09-30.

  Validated on 1,523 foreground vs 80,463 background peaks (hg38). The cloned
  pipeline reproduces the reference run's knownResults.txt BYTE-IDENTICALLY
  (md5 a807a1e1656801c795a0d250ceef058a), with de_novo either true or false,
  and both STEP 6 tools agree with knownResults.txt on 472/472 motifs.

  Changes from the source pipeline:
    - added STEP 6 and the parameters de_novo, motif_position, res_rds;
    - pipeline location derived from the script path, not the current directory;
    - comparisons.csv accepts project-relative paths;
    - pipeline log filename now includes the analysis name, fixing the
      interleaved-log defect described in the source pipeline's own
      logs/READ_ME_about_pipeline_logs.txt;
    - dry run now prints the new parameters and warns on missing input files.

  Added 2026-10-29:
    - INVOCATION GUARD in modify_this.sh. Two filesystem checks, placed before
      the script's first write, that refuse three cases with distinct messages:
      submitted with sbatch; run from outside the pipeline folder; a lone copy
      of the script somewhere else. The sentinel is run_homer.sh, chosen because
      modify_this.sh can never create it (it writes only output_dir,
      stripped_dir and the *.nochr.bed files).
      No SLURM_* variable decides pass/fail -- SLURM_JOB_ID is set in
      interactive sessions, and SLURM_JOB_NAME can never match the script's
      basename under sbatch because SLURM renames the spool copy to
      "slurm_script". Both were verified wrong on live submissions.
      The cwd check is enforced even though this version derives its own
      location from the script path and would resolve regardless, so that the
      rule is identical across all group pipelines.
    - README QUICK START step 2 rewritten to match: it previously said changing
      directory was "no longer strictly required", which the guard now refuses.
    - DRY-RUN TRANSCRIPT LOG. Each dry run is written to
      <output_dir>/logs/dryrun_<YYYYMMDD>_<HHMMSS>_<pid>.log as well as to the
      terminal, so a plan you reviewed can be re-read later. The pid is in the
      name because two dry runs in the same second would otherwise collide.
    - PEAK-RETRIEVAL TOOL, get_peaks_for_motif.sh. See HOW TO USE point 2. It
      answers "which of my peaks carry motif X", reports against the peaks
      HOMER actually analysed, works for non-significant motifs, and reports
      every motif a pattern matched.

  Added 2026-10-30 — THIS COPY:
    - THE R TWIN get_peaks_for_motif.R WAS REMOVED. An earlier copy shipped
      both a bash and an R version of the retrieval tool. The R one needed the
      pipeline's R environment, invoked by absolute path, and the two used
      different regex flavours, so a motif pattern that worked in one could
      error in the other. The bash tool needs no R at all and accepts the full
      HOMER motif name pasted straight out of knownResults.txt. Keeping one
      tool removes the whole class of confusion. peak_motif_matrix.tsv is
      plain TSV, so anyone who wants a tibble can read it directly in R.
    - README: new HOW TO USE section at the top, covering the run command, the
      two ways to call the retrieval tool (--all-significant, or the full
      HOMER motif name), and an explicit warning that HOMER may silently
      analyse fewer regions than were submitted.
    - README: documented the duplicate RORgt entry in HOMER's known.motifs
      (472 entries, 471 distinct names). Documentation only; no code changed.
    - BUNDLED MANIFESTS NOW USE ABSOLUTE PATHS into the group master copy at
      /fast/AG_Bunina/lab_pipelines/bunina_lab_homer_tf_motif_v2/.
      Previously they were project-relative and embedded the pipeline folder's
      own name, so the bundled csv smoke test broke on every rename or copy --
      which is every time anyone adopts the pipeline. A CSV cannot carry
      ${pipeline_dir}: rows are read with `read -r` and never expanded, so
      absolute is the only form that survives being copied. No code change was
      needed; resolve_manifest_path already passes absolute paths through
      unchanged. Affects comparisons.csv and test_data/example_comparisons.csv
      only. Single mode was never affected -- it builds its paths from
      ${pipeline_dir} in modify_this.sh.

  All twelve pipeline scripts in this copy are BYTE-IDENTICAL to the validated
  release bunina_lab_homer_tf_motif_peak_motifs_release_30_09_2026_at_19_23:
  run_homer.sh, submit_homer_job.sh, how_to_plot_results.R, scripts/01-05,
  scripts/homer_motif_dotplot.R, scripts/peak_motif_table.R, and both CONDA_*
  notes. Only modify_this.sh (invocation guard, dry-run logging), README.txt,
  and the two added tools differ. The pipeline's computational behaviour is
  therefore unchanged from the validated release.

  WHAT WAS TESTED IN THIS COPY, AND WHAT WAS NOT:
    tested  — single mode and csv mode end to end; the invocation guard; the
              dry-run log; both retrieval tools, agreeing with each other and
              with the pipeline's own table; the R tool under a clean shell;
              a round trip in which 305 peaks selected by the per-peak scan
              were fed back and the enrichment confirmed 100.00% carry the
              motif, with all 16 pre-registered per-motif counts exact.
    NOT     — the biological correctness of any result, and HOMER's
              motif-calling against any external truth. The round trip shows
              the two HOMER programs AGREE; if both mis-call a site, it cannot
              see that.

  Prior outputs were deliberately NOT copied from the source pipeline, as they
  were produced under a different project directory.

  Full build and validation record:
    (build and validation record kept with the pipeline author)
  Method validation for the per-peak recovery:
    (method validation record kept with the pipeline author)

========================================
NOTES
========================================

  - Always run a dry run (dryRun=true) before the real run.
  - The pipeline uses -size given for findMotifsGenome.pl — region boundaries
    from your BED file are preserved exactly. HOMER does not resize regions.
  - Background regions should represent the appropriate null distribution for
    your experiment (e.g. all accessible peaks, not random genomic sequence).
  - HOMER removes the foreground peaks from the supplied background before
    testing, and GC-weights what remains. The background total it reports is
    therefore smaller than the file you gave it, and is a weighted figure
    rather than a peak count. This is expected HOMER behaviour, not an error.
  - A stray HOMER temp file (0.<random>.2.tmp.coBoundBy1.txt) is left in each
    analysis directory. Harmless; HOMER's own cleanup misses it.
  - For questions or issues, contact: yusufenes.kazci@mdc-berlin.de
