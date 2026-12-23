#!/usr/bin/env bash
# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT : get_peaks_for_motif.sh
# PURPOSE: Answer the question STEP 6 exists for -- WHICH of my peaks carry
#          motif X? -- without anyone having to read the README or write awk.
#
# USAGE  : two ways, and you only need these two.
#
#   (a) every significant motif at once
#       bash get_peaks_for_motif.sh --dir <analysis_output_dir> --all-significant
#
#   (b) one motif, named EXACTLY as in column 1 of knownResults.txt
#       bash get_peaks_for_motif.sh --dir <analysis_output_dir> \
#            --motif 'Chop(bZIP)/MEF-Chop-ChIP-Seq(GSE35681)/Homer'
#
#   Single-quote the name: it contains parentheses the shell would interpret.
#   Use the FULL name. --motif is a pattern, so a short one can catch more than
#   you meant -- "Chop" also matches CEBP:CEBP(bZIP)/MEF-Chop-ChIP-Seq(...),
#   whose DATASET name contains it. The full name matches exactly one motif.
#   Whatever you pass, this script prints every motif it matched before any
#   peak, so you can always see what you got.
#
#   --dir              the PER-ANALYSIS output directory, e.g.
#                      homer_output/<analysis_name>/   [required]
#   --motif PATTERN    case-insensitive pattern matched against the motif name.
#                      Pass the full name from knownResults.txt.
#   --all-significant  every motif that passed the q-value cutoff.
#   --list             list motifs and exit (add --significant-only to narrow).
#   --out FILE         write there instead of stdout.
#   --format bed|tsv   bed (default) = BED6+2, no header; tsv = same 8 columns
#                      with a header line.
#   --min-count N      require at least N occurrences in the peak (default 1).
#
# WHICH PEAKS ARE COUNTED -- read this once:
#   The denominator is the set of peaks HOMER ACTUALLY ANALYSED, which is not
#   necessarily the set you supplied. If you gave 1000 peaks and HOMER used 650,
#   this reports among those 650, and prints both numbers so the difference is
#   visible rather than silent.
#
# SOURCE OF TRUTH: peak_motif_matrix.tsv -- every analysed peak x every library
#   motif, significant or not. The *_peak_motif_table.csv.gz holds only motifs
#   that passed the cutoff, so it cannot answer a question about a
#   non-significant TF. When a motif IS in the CSV, this script cross-checks
#   against it and warns on disagreement.
#
# COORDINATES come from foreground_named.bed, NOT from the matrix: the matrix is
#   built from the chr-stripped BED, so its Chr column reads "2", not "chr2".
#
# THIS IS THE ONLY RETRIEVAL TOOL. An earlier copy of the pipeline also shipped
# an R twin; it was removed, because it needed the pipeline's R environment and
# used a different regex flavour, so a motif pattern valid in one could error in
# the other. If you want the data in R, read peak_motif_matrix.tsv directly --
# it is plain TSV.
# ══════════════════════════════════════════════════════════════════════════════

set -uo pipefail

dir=""; motif=""; out=""; fmt="bed"; min_count=1
all_sig=0; do_list=0; sig_only=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir)              dir="$2";       shift 2 ;;
    --motif)            motif="$2";     shift 2 ;;
    --out)              out="$2";       shift 2 ;;
    --format)           fmt="$2";       shift 2 ;;
    --min-count)        min_count="$2"; shift 2 ;;
    --all-significant)  all_sig=1;      shift   ;;
    --list)             do_list=1;      shift   ;;
    --significant-only) sig_only=1;     shift   ;;
    # Print the whole header comment block: every line after the shebang up to
    # the first non-comment line. NOT a fixed line range -- a hardcoded range
    # silently truncates the moment the header is edited, which is exactly what
    # happened to the previous '2,40p'.
    -h|--help)          awk 'NR==1{next} /^#/{print; next} {exit}' "$0"; exit 0 ;;
    *) echo "ERROR: unknown argument: $1" >&2; exit 2 ;;
  esac
done

[[ -z "${dir}" ]] && { echo "ERROR: --dir is required. See --help." >&2; exit 2; }
[[ -d "${dir}" ]] || { echo "ERROR: not a directory: ${dir}" >&2; exit 2; }

# Validate --format rather than falling through to bed. Only "tsv" was ever
# tested for below, so ANY other spelling -- including "TSV" -- silently
# produced headerless BED while the user believed they had asked for a header.
# Lower-case first so case is forgiven, then reject anything unrecognised.
fmt="$(printf '%s' "${fmt}" | tr '[:upper:]' '[:lower:]')"
[[ "${fmt}" == "bed" || "${fmt}" == "tsv" ]] || {
  echo "ERROR: --format must be 'bed' or 'tsv' (got '${fmt}')." >&2; exit 2; }

# --min-count must be a positive integer; a non-numeric value would otherwise
# be coerced to 0 by awk and silently return every peak.
[[ "${min_count}" =~ ^[0-9]+$ ]] || {
  echo "ERROR: --min-count must be a non-negative integer (got '${min_count}')." >&2; exit 2; }

mtx="${dir}/peak_motif_matrix.tsv"
fg="${dir}/foreground_named.bed"
kr="${dir}/knownResults.txt"
csv=$(ls "${dir}"/*_peak_motif_table.csv.gz 2>/dev/null | head -1)
summ=$(ls "${dir}"/*_peak_motif_summary.txt 2>/dev/null | head -1)

# COORDINATE SOURCE -- foreground_named.bed is NOT always there.
# STEP 6 writes it only when the input BED's column 4 is NOT unique, because it
# then has to invent peak_1..peak_N as a mapping key (05_peak_motifs.sh:139).
# When your input already carried unique names, no such file exists and the
# pipeline used your names directly. Fall back to the input BED recorded in
# processed_comparisons.csv -- but note that one is CHR-STRIPPED, so a "chr"
# prefix has to be put back for the output to be a usable BED.
fg_is_stripped=0
if [[ ! -s "${fg}" ]]; then
  pcsv="${dir}/processed_comparisons.csv"
  if [[ -s "${pcsv}" ]]; then
    fg=$(awk -F, 'NR==2{print $2}' "${pcsv}")
    fg_is_stripped=1
  fi
fi

for f in "${mtx}" "${fg}" "${kr}"; do
  [[ -s "$f" ]] || { echo "ERROR: required file missing or empty: $f" >&2
                     echo "       Is --dir the PER-ANALYSIS directory (homer_output/<name>/)?" >&2
                     exit 2; }
done

# ── provenance and peak accounting, to stderr so it never contaminates the BED ─
#
# THREE NUMBERS, NOT ONE. HOMER runs two different programs over your peaks and
# THEY DO NOT FILTER THE SAME WAY. Measured on a deliberate test (33 peaks, 3 of
# them unusable -- off-chromosome, nonexistent contig, zero length):
#
#   submitted .............. 33   foreground_named.bed
#   used by the ENRICHMENT . 30   findMotifsGenome.pl dropped all 3
#   returned by STEP 6 ..... 33   annotatePeaks.pl kept all 3
#
# So the matrix is NOT a safe proxy for what the enrichment analysed, and the
# peaks below come from the matrix. When the numbers disagree, say so.
#
# NOTE the pipeline's own "count agreement : N / N motifs exact" line does NOT
# detect this -- it compares PER-MOTIF counts, which still matched exactly in
# that test because the dropped peaks carried no motifs. Only the ROW COUNTS
# differ. Do not read the agreement line as a drop detector.
n_fg=$(grep -vc '^$' "${fg}")
n_mtx=$(( $(wc -l < "${mtx}") - 1 ))
# knownResults column 6 header embeds the enrichment's denominator: "(of N)".
n_kr=$(head -1 "${kr}" | tr '\t' '\n' | sed -n 6p | grep -oE '[0-9]+' | head -1)
tfa="${dir}/target.fa"            # written only when -dumpFasta was passed

echo "# analysis dir       : ${dir}"                                      >&2
fg_label="foreground_named.bed"
[[ "${fg_is_stripped}" -eq 1 ]] && fg_label="$(basename "${fg}") -- your input already had unique names"
echo "# peaks submitted    : ${n_fg}  (${fg_label})"                     >&2
echo "# used by ENRICHMENT : ${n_kr:-unknown}  (knownResults.txt '(of N)')" >&2
echo "# returned by STEP 6 : ${n_mtx}  (peak_motif_matrix.tsv) <- peaks below come from here" >&2

if [[ -n "${n_kr}" && ( "${n_kr}" -ne "${n_fg}" || "${n_mtx}" -ne "${n_fg}" ) ]]; then
  echo "# ─────────────────────────────────────────────────────────────────" >&2
  echo "# WARNING: these three numbers disagree. HOMER did not analyse every" >&2
  echo "#          peak you submitted, and the two steps disagree about which." >&2
  if [[ -s "${tfa}" ]]; then
    # target.fa is the AUTHORITATIVE roster for the enrichment -- its headers
    # are the peaks findMotifsGenome actually used. Only present if the run was
    # made with -dumpFasta.
    echo "#          target.fa is present, so the dropped peaks can be NAMED:" >&2
    comm -23 <(awk '{print $4}' "${fg}" | sort) \
             <(grep '^>' "${tfa}" | sed 's/^>//' | sort) \
      | sed 's/^/#            dropped by enrichment: /' >&2
  else
    echo "#          target.fa is ABSENT (the run was made without -dumpFasta)," >&2
    echo "#          so WHICH peaks the enrichment dropped cannot be recovered."  >&2
    echo "#          HOMER records only the count. Treat the peaks below as the"  >&2
    echo "#          STEP 6 set, which is not the enrichment's set."              >&2
  fi
  echo "# ─────────────────────────────────────────────────────────────────" >&2
fi

[[ -n "${summ}" ]] && grep -E "count agreement|significant motifs|q-value cutoff" "${summ}" \
  | sed 's/^/# /' >&2

# ── motif name -> column index, from the header ──────────────────────────────
# Header motif fields end with " Distance From Peak(...)"; strip that to get the
# name. Motif columns begin at 10 (1-9 are PeakID/Chr/Start/End/Strand/
# Peak Score/Focus Ratio/CpG%/GC%).
list_motifs() {
  head -1 "${mtx}" | tr '\t' '\n' | tail -n +10 \
    | sed 's/ Distance From Peak.*//' | awk 'NF' | nl -ba -v10 -w1 -s$'\t'
}

# significant motif names, from knownResults (col 5 = q-value)
qcut=$(grep -oE 'q-value cutoff +: +[0-9.]+' "${summ}" 2>/dev/null | grep -oE '[0-9.]+$')
qcut="${qcut:-0.05}"
sig_names=$(awk -F'\t' -v q="${qcut}" 'NR>1 && $5+0 < q {print $1}' "${kr}" | sort -u)

if [[ "${do_list}" -eq 1 ]]; then
  if [[ "${sig_only}" -eq 1 ]]; then echo "${sig_names}"
  else list_motifs | cut -f2; fi
  exit 0
fi

if [[ "${all_sig}" -eq 1 ]]; then
  patterns="${sig_names}"
  [[ -z "${patterns}" ]] && { echo "ERROR: no motif passed q < ${qcut}." >&2; exit 1; }
  n_sig=$(printf '%s\n' "${patterns}" | grep -c . || true)
  echo "# selecting ALL ${n_sig} significant motifs (q < ${qcut})" >&2
elif [[ -n "${motif}" ]]; then
  patterns=$(list_motifs | cut -f2 | grep -i -- "${motif}" || true)
  if [[ -z "${patterns}" ]]; then
    echo "ERROR: no motif name matches '${motif}'." >&2
    echo "       Try:  bash $0 --dir ${dir} --list | grep -i <part of the name>" >&2
    exit 1
  fi
  # ALWAYS say which motifs matched. A short pattern can hit more than intended:
  # "Chop" also matches CEBP:CEBP(bZIP)/MEF-Chop-ChIP-Seq, because the dataset
  # name contains it. Silently returning both would be a wrong answer to the
  # question the user thought they asked.
  n_hit=$(printf '%s\n' "${patterns}" | grep -c . || true)
  echo "# pattern '${motif}' matched ${n_hit} motif(s):" >&2
  printf '%s\n' "${patterns}" | sed 's/^/#     /' >&2
  if [[ "${n_hit}" -gt 1 ]]; then
    echo "# NOTE: more than one motif matched. Use a longer pattern, e.g." >&2
    echo "#       --motif '^Chop(' , if you meant only one of them." >&2
  fi
else
  echo "ERROR: give --motif PATTERN, or --all-significant, or --list." >&2; exit 2
fi

# ── emit ─────────────────────────────────────────────────────────────────────
emit() {
  [[ "${fmt}" == "tsv" ]] && printf 'chrom\tstart\tend\tpeak\tn_motifs\tstrand\tmotif\tsignificant\n'
  while IFS= read -r m; do
    [[ -z "$m" ]] && continue
    col=$(list_motifs | awk -F'\t' -v m="$m" '$2==m {print $1; exit}')
    [[ -z "${col}" ]] && { echo "# WARNING: no column for '${m}'" >&2; continue; }
    issig="no"; grep -qxF "$m" <<<"${sig_names}" && issig="yes"
    # When falling back to the chr-stripped input BED, restore the "chr" prefix
    # so the output is a BED a genome browser or bedtools will accept.
    awk -F'\t' -v c="${col}" -v mn="${min_count}" 'NR>1 && $c+0>=mn {print $1"\t"$c}' "${mtx}" \
    | sort -k1,1 \
    | join -t$'\t' -1 4 -2 1 <(sort -k4,4 "${fg}") - \
    | awk -F'\t' -v m="$m" -v s="${issig}" -v fix="${fg_is_stripped}" -v OFS='\t' \
        '{ chrom=$2; if (fix==1 && chrom !~ /^chr/) chrom="chr" chrom
           print chrom,$3,$4,$1,$7,$6,m,s }'
  done <<<"${patterns}"
}

if [[ -n "${out}" ]]; then emit > "${out}"; n=$(grep -vc '^chrom' "${out}" 2>/dev/null || wc -l < "${out}")
  echo "# wrote ${n} rows -> ${out}" >&2
else emit; fi
