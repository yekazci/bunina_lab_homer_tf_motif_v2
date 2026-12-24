# Bunina Lab HOMER TF motif enrichment pipeline (v2)

This pipeline takes foreground and background BED files, runs HOMER's
`findMotifsGenome.pl` to find enriched transcription factor motifs, and returns the
enrichment table, dot plot figures, and a peak-level table saying which peaks carry which
motif. It was built with bash and R, and it runs on SLURM.

## What it does

Six steps. One SLURM job is submitted per comparison, not one for the whole run, so a
twelve-row `comparisons.csv` becomes twelve jobs running at once.

| | step | what it does |
|---|---|---|
| 1 | tool verification | checks binaries, subscripts, R script, motif library |
| 2 | preflight | checks genome, input files, output directory |
| 3 | BED preparation | publishes final BED paths, writes a per-analysis audit CSV |
| 4 | motif enrichment | runs `findMotifsGenome.pl` |
| 5 | figures | dot plots in PDF and PNG |
| 6 | per-peak motifs | re-scans the foreground and builds the peak by motif table |

You edit one file, `modify_this.sh`. It ships with `dryRun=true`, so the first run prints
the plan and submits nothing.

Results land in `homer_output/<analysis_name>/`. Start with `knownResults.txt`: one row per
known motif, with p-value, q-value, percent of target peaks, percent of background peaks,
and the consensus sequence.

## What step 6 adds

`knownResults.txt` tells you, for instance, that 14 percent of your peaks carry an AP-1
motif. It never tells you which peaks those are. The per-motif files HOMER writes alongside
it only cover motifs that reached p < 0.05, and they still do not map back to your
coordinates.

Step 6 re-scans the foreground with the same known-motif library HOMER just used and writes
one row per peak and significant motif. Point `res_rds` at a DESeq2 results object and the
table also carries `baseMean`, `log2FoldChange`, `padj`, annotation and distance to TSS, so
you can ask which differential peaks carry a motif rather than only how many.

Three things about that table are worth knowing before you use it:

- `best_score` is NA in matrix mode. HOMER's `annotatePeaks.pl -nmotifs` returns counts, and
  adding `-mscore` to get scores does not work, it returns an all-zero column. Scores only
  come from `motif_position=true`.
- `pct_bg` and `n_bg` cannot be reproduced by re-scanning. HOMER GC-weights background
  sequences, so those counts are not integers. Only the target counts are checked by the
  agreement test built into step 6.
- HOMER drops your target peaks from the background before testing, so the background total
  it reports is smaller than the file you gave it.

One smaller fix in this version. The pipeline log now carries the analysis name. Without it,
two jobs submitted in the same second wrote to one filename through `tee -a` and their
output interleaved.

## Requirements

SLURM, and two shared conda environments already installed on the cluster: HOMER 5.1 with
the hg38 v7.0 genome, and R 4.5.3 with ggplot2, dplyr, stringr, readr, glue and optparse.
Paths are in `README.txt` and `CONDA_ENV_NOTES.txt`. Do not reinstall them.

## Quick start

```bash
cp -rP <this folder> /your/project/pipelines/
cd /your/project/pipelines/<this folder>   # it refuses to run from anywhere else
nano modify_this.sh                        # paths and parameters
bash modify_this.sh                        # dryRun=true: prints the plan, submits nothing
```

Read the printed plan, set `dryRun=false`, and run it again.

Two input modes. Single mode takes one foreground and one background from `modify_this.sh`.
CSV mode takes `comparisons.csv` with a header and the columns `analysis_name`, `input_bed`,
`background_bed`, and runs every row as its own job. Paths must be absolute and
`analysis_name` is restricted to letters, numbers and underscores.

`test_data/` holds six BED and CSV files, so the pipeline can be run from a fresh clone
without preparing anything.

## Limits

hg38 only, and the conda environments are specific to the MDC Berlin cluster.

Where you put the folder matters. Project-relative paths in `comparisons.csv` resolve
against two levels up, so the pipeline expects to sit at
`<project>/pipelines/<this folder>/`.

De novo motif discovery is off by default and enabled with `de_novo=true`.

## Credit

This is an inhouse script from Bunina Lab at MDC. Builds on HOMER (Heinz et al. 2010). Figures use R with ggplot2. Please cite HOMER.
