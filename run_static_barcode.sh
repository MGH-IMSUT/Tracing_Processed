#!/usr/bin/env bash
# Static barcode extraction with Bartender, for every *.fastq / *.fastq.gz (or .fq / .fq.gz) under
# the current directory (searched recursively), then one CSV per group of Experiments.
#
#   extract  : bartender_extractor_com -q '?' -p ATTAA[21]CCTAG -m 2        (per sample)
#   cluster  : bartender_single_com -d 3                                    (per sample)
#   combine  : bartender_combiner_com                                       (per Experiment, Lineage order)
#   prefix   : with BARCODE_PREFIX, only barcodes (Center) starting with one of the given sequences
#              are kept (e.g. BARCODE_PREFIX=GTG, or BARCODE_PREFIX="GAC GGA"); empty = all barcodes
#   filter   : COUNT_MODE=cell (default): counts < MIN_COUNT (default 50) are set to 0; COUNT_MODE=max:
#              barcodes whose largest count is < MIN_COUNT (default 4) are removed, counts kept as they are;
#              barcodes that are 0 in every Lineage
#              are removed
#   contam   : with -f <preset> (or CONTAM_FILTER=<preset>), barcodes seen only in given sets of Lineages (CONTAM1_RULES) are
#              removed per Experiment, before the frequency is computed (see below)
#   log10    : log10((frequency + 0.000001) * 100), frequency = count / column total in the Experiment
#   output   : one Excel file per group: the Experiment name without its trailing number
#              (B1, B2, ... -> B.xlsx ; Hhex1, ... -> Hhex.xlsx ; B1s, B2s, ... -> Bs.xlsx), all its Experiments in one
#              table, sheet "BC", laid out as
#                         Center                 P4   P8  ...
#                  Ex1    GACTTCATTCACATGTATTCT  -4   ...
#              (first column = Ex + the Experiment's number: B1 -> Ex1, Hhex2 -> Ex2)
#
# File naming: <Experiment>-<Lineage><separator>...  with separator  .  _  or  -
#   B1-T4.fastq.gz             -> Experiment B1,    Lineage T4    -> B.csv
#   Hhex2-P16_S3_R1.fastq      -> Experiment Hhex2, Lineage P16   -> Hhex.csv
#   B1-HSC-run2.fq.gz          -> Experiment B1,    Lineage HSC
#
# Lineage order: give the Lineages on the command line (as for run_CPtracer_all.sh), or edit
# targets=(...) below. That order is used for the combiner (time_point_1, 2, ...) and for the columns
# of the CSVs. Only the Lineages given are analysed (fastq of other Lineages are skipped); with no
# Lineages given, all are used in natural order.
#
# Contamination filter (-f <preset>, or CONTAM_FILTER=<preset>): a barcode is removed when every Lineage in which it is
# detected (count >= MIN_COUNT) belongs to one rule's set. CONTAM1_RULES lists the rules per Experiment:
#   "<Exp>,<Exp>: <rule>, <rule> ; <Exp>: <rule> ..."      Experiments not listed are not filtered
#   rule = a set of Lineages, written  12w (every Lineage ending in 12: P12 R12 G12 B12 T12)
#                                  or  P16+R16 (the Lineages named), or both: 12w+HSC
#          then optionally  !T  : not removed if it is detected in a Lineage of the set starting with T
#                           #1  : removed only if it is detected in exactly one Lineage
# Preset 1 = the rules of the curation workbooks of HhexKO.xlsx; run on the Bartender output used
# there, they give HhexKO.xlsx exactly (3,242 barcodes):
#   Hhex1,Hhex2: P16+R16, 12w ; Hhex3: 12w, P8+R8+G8+B8+T12, 16w, HSC+MPP2+MPP3+MPP4#1 ; Hhex4: P12+G12+B12, P8+R8+G8+B8+T12, 8w, 16w, HSC+MPP2+MPP3+MPP4#1
# CONTAM1_EXCEPTIONS=<file>: barcodes decided one by one, applied after the rules. Tab-separated,
#   Experiment  Center  action      (action = keep or remove; header line optional)
# Removed barcodes are listed in <group>_contam1_removed.csv.
#
# Usage (run in the folder that holds the fastq files):
#   bash run_static_barcode.sh P4 P8 P12 P16 P20 R4 R8 R12 R16 R20 G4 G8 G12 G16 G20 \
#                              B4 B8 B12 B16 B20 T8 T12 T16 T20 HSC MPP2 MPP3 MPP4
#   bash run_static_barcode.sh                         # targets=(...) below, or natural order if empty
#   BARCODE_PREFIX=GTG bash run_static_barcode.sh P4 P8 ...   # keep only barcodes starting with GTG
#   BARCODE_PREFIX="GAC GGA" bash run_static_barcode.sh ...   # keep barcodes starting with GAC or GGA
#   MIN_COUNT=50 bash run_static_barcode.sh            # counts < MIN_COUNT -> 0 (default 50)
#   MIN_COUNT_BY="Mllt1: G20=3, B20=10" bash ...        # own MIN_COUNT for these Lineages (preset 3 sets
#                                                        Mllt1 G20=3, B20=10 and Mllt4 MPP4=3; MIN_COUNT_BY= turns it off)
#   KMEANS_K=9 KMEANS_SEED=1 bash ... -f 3 ...          # then R kmeans(k) after set.seed(seed) on the log10 table of
#                                                        each output file; the cluster with the lowest mean centre is
#                                                        removed (list: <group>_kmeans_clusters.csv; needs Rscript)
#   FREQ_BASE=raw bash ...                              # frequency = count / total of every combiner barcode
#   COUNT_MODE=max MAX_EXCLUDE="CLP" bash ...           # max taken without the Lineages listed
#   COUNT_MODE=max bash run_static_barcode.sh          # instead: remove barcodes whose max count over all
#                                                        Lineages is < MIN_COUNT (default 4); other counts kept
#   bash run_static_barcode.sh -f 1 P4 P8 ... MPP4       # contamination filter, preset 1 (Hhex)
#   CONTAM_FILTER=1 bash run_static_barcode.sh P4 ...    # the same
#   CONTAM1_RULES="B1,B2: 12w" bash run_static_barcode.sh -f 1 ...   # own rules instead of the preset
#   CONTAM1_EXCEPTIONS=my_exceptions.tsv bash run_static_barcode.sh -f 1 ...
#   bash run_static_barcode.sh -c -f 1 P4 P8 ... MPP4    # start after Bartender: reuse the combiner output
#                       that an earlier run wrote in ./static_barcode/ (only the filter / frequency / xlsx
#                       step is run again; the Lineages given set the column order)
#   EXPERIMENTS="B1 B2" bash run_static_barcode.sh     # only these Experiments
#   BARTENDER_ENV=bartender_env bash run_static_barcode.sh   # run Bartender inside this conda env
#   CLEAN=1 bash run_static_barcode.sh                 # delete the decompressed fastq after extraction
#   FORCE=1 bash run_static_barcode.sh                 # redo every step
#
# Output (folder WORK, default ./static_barcode/):
#   <group>.xlsx           sheet BC: Ex, Center, <Lineage columns>  (log10 frequency)
#   <group>_counts.csv     Experiment, barcode_id, Center, <Lineage columns> (counts after the filter)
#   <group>_contam1_removed.csv   barcodes removed by contamination filter 1, with the rule and counts
#   <Experiment>/<Experiment>_total_*.csv           combiner output
#   <Experiment>/<Experiment>_sample_order.tsv      time_point -> Lineage
#   <Experiment>/<sample>/                          extractor and bartender_single output
#
# Resume: every step leaves a .done mark; a re-run skips finished steps (FORCE=1 redoes them).
# Requires: bartender_extractor_com, bartender_single_com, bartender_combiner_com, gzip,
#           python3 with openpyxl (for the .xlsx)

# Lineage order (used when no Lineages are given on the command line)
targets=()
# targets=("P4" "P8" "P12" "P16" "P20" "R4" "R8" "R12" "R16" "R20" "G4" "G8" "G12" "G16" "G20"
#          "B4" "B8" "B12" "B16" "B20" "T8" "T12" "T16" "T20" "HSC" "MPP2" "MPP3" "MPP4")

set -uo pipefail

INPUT_DIR="${INPUT_DIR:-.}"
WORK="${WORK:-./static_barcode}"
EXPERIMENTS="${EXPERIMENTS:-}"
MAX_EXCLUDE="${MAX_EXCLUDE:-}"           # COUNT_MODE=max: Lineages left out of the max (e.g. "CLP")
MIN_COUNT_BY="${MIN_COUNT_BY-__preset__}"  # own MIN_COUNT for some Lineages: "Exp: Lin=n, Lin=n ; Exp: Lin=n" (COUNT_MODE=cell)
KMEANS_K="${KMEANS_K:-0}"                 # >0: k-means (R kmeans) on the log10 table of each output group,
KMEANS_SEED="${KMEANS_SEED:-1}"           #     set.seed(KMEANS_SEED); the cluster with the lowest mean centre is removed
FREQ_BASE="${FREQ_BASE:-kept}"            # kept: frequency over the barcodes kept ; raw: over every combiner barcode
case "$FREQ_BASE" in kept|raw) ;; *) echo "FREQ_BASE must be kept or raw" >&2; exit 1 ;; esac
COUNT_MODE="${COUNT_MODE:-cell}"          # cell: each count < MIN_COUNT -> 0 ; max: remove barcodes whose max < MIN_COUNT
case "$COUNT_MODE" in
  cell) MIN_COUNT="${MIN_COUNT:-50}" ;;
  max)  MIN_COUNT="${MIN_COUNT:-4}" ;;
  *) echo "COUNT_MODE must be cell or max" >&2; exit 1 ;;
esac
BARCODE_PREFIX="${BARCODE_PREFIX:-}"            # keep only barcodes starting with one of these (empty = all)
PATTERN="${PATTERN:-ATTAA[21]CCTAG}"
EXTRACT_MISMATCH="${EXTRACT_MISMATCH:-2}"
CLUSTER_D="${CLUSTER_D:-3}"
BARTENDER_ENV="${BARTENDER_ENV:-}"
CONTAM_FILTER="${CONTAM_FILTER:-0}"
FROM_COMBINER="${FROM_COMBINER:-0}"

# ---- options before the Lineages: -f <preset> (contamination filter preset), -h ----
# Presets (add more here): "<rules>|<frequency>", frequency = after (computed on the barcodes kept,
# default) or before (computed before the filter, as in a curation that only deleted rows)
#   1 = Hhex series (rules of the HhexKO.xlsx curation)
#   2 = BO series   (rules of the Bex4OE.xlsx curation)
#   3 = Mllt series (rules of the Mllt1-4.xlsx curation; the k-means step of Mllt3KO.xlsx: KMEANS_K=9 KMEANS_SEED=1)
contam_preset() {
  case "$1" in
    1) echo "Hhex1,Hhex2: P16+R16, 12w ; Hhex3: 12w, P8+R8+G8+B8+T12, 16w, HSC+MPP2+MPP3+MPP4#1 ; Hhex4: P12+G12+B12, P8+R8+G8+B8+T12, 8w, 16w, HSC+MPP2+MPP3+MPP4#1|after" ;;
    2) echo "BO1,BO2,BO3: P8+R12+T8|before" ;;
    3) echo "Mllt1: P4 ; Mllt3: P16+R16+T16, HSC+MPP2+MPP3+MPP4#1 ; Mllt4: P16+R16+T16, HSC+MPP2+MPP3+MPP4#1, P4|after|Mllt1: G20=3, B20=10 ; Mllt4: MPP4=3" ;;
    *) return 1 ;;
  esac
}
while [ "$#" -gt 0 ]; do
  case "$1" in
    -f|--filter)  [ "$#" -ge 2 ] || { echo "-f needs a preset number" >&2; exit 1; }
                  CONTAM_FILTER="$2"; shift 2 ;;
    -f*)          CONTAM_FILTER="${1#-f}"; shift ;;
    -c|--from-combiner) FROM_COMBINER=1; shift ;;
    -h|--help)    sed -n '2,75p' "$0"; exit 0 ;;
    --)           shift; break ;;
    *)            break ;;
  esac
done
if [ "$CONTAM_FILTER" != "0" ]; then
  [ -n "${CONTAM1_RULES:-}" ] && CONTAM1_RULES_USER=1
  if [ -z "${CONTAM1_RULES:-}" ]; then
    pr="$(contam_preset "$CONTAM_FILTER")" || { echo "unknown contamination filter preset: $CONTAM_FILTER" >&2; exit 1; }
    IFS='|' read -r pr_rules pr_freq pr_minby <<< "$pr"
    CONTAM1_RULES="$pr_rules"; [ -n "${pr_freq:-}" ] && CONTAM_FREQ="${CONTAM_FREQ:-$pr_freq}"
  fi
  pr2="$(contam_preset "$CONTAM_FILTER")" && IFS='|' read -r _ _ pr_minby <<< "$pr2"
  [ "$MIN_COUNT_BY" = "__preset__" ] && MIN_COUNT_BY="${pr_minby:-}"
  CONTAM_PRESET="$CONTAM_FILTER"; CONTAM_FILTER=1
fi
[ "$MIN_COUNT_BY" = "__preset__" ] && MIN_COUNT_BY=""
CONTAM1_RULES="${CONTAM1_RULES:-}"
CONTAM_FREQ="${CONTAM_FREQ:-after}"       # after | before : frequency on the barcodes kept, or before the filter
case "$CONTAM_FREQ" in after|before) ;; *) echo "CONTAM_FREQ must be after or before" >&2; exit 1 ;; esac
[ -n "$CONTAM1_RULES" ] || CONTAM_FREQ=after
CONTAM1_EXCEPTIONS="${CONTAM1_EXCEPTIONS:-}"
[ "$CONTAM_FILTER" = "1" ] || { CONTAM1_RULES=""; CONTAM1_EXCEPTIONS=""; }
if [ -n "$CONTAM1_EXCEPTIONS" ]; then
  [ -f "$CONTAM1_EXCEPTIONS" ] || { echo "CONTAM1_EXCEPTIONS not found: $CONTAM1_EXCEPTIONS" >&2; exit 1; }
  CONTAM1_EXCEPTIONS="$(cd "$(dirname "$CONTAM1_EXCEPTIONS")" && pwd)/$(basename "$CONTAM1_EXCEPTIONS")"
fi
CLEAN="${CLEAN:-0}"
FORCE="${FORCE:-0}"

[ "$#" -gt 0 ] && targets=("$@")
TARGETS="${targets[*]:-}"

INPUT_DIR="$(cd "$INPUT_DIR" && pwd)" || { echo "INPUT_DIR not found" >&2; exit 1; }
mkdir -p "$WORK/scripts"
WORK="$(cd "$WORK" && pwd)"
LOG="$WORK/run.log"

# ---- Bartender inside a conda env (optional) ----
if [ -n "$BARTENDER_ENV" ]; then
  command -v conda >/dev/null 2>&1 || { echo "conda not found, but BARTENDER_ENV is set" >&2; exit 1; }
  # shellcheck disable=SC1091
  source "$(conda info --base)/etc/profile.d/conda.sh"
fi
bt() {   # bt <command> [args...]
  if [ -n "$BARTENDER_ENV" ]; then
    conda activate "$BARTENDER_ENV" || return 1
    "$@"; local rc=$?
    conda deactivate
    return $rc
  fi
  "$@"
}
missing=0
if [ "$FROM_COMBINER" != "1" ]; then
  for c in bartender_extractor_com bartender_single_com bartender_combiner_com; do
    bt command -v "$c" >/dev/null 2>&1 || { echo "command not found: $c${BARTENDER_ENV:+ (in conda env $BARTENDER_ENV)}" >&2; missing=1; }
  done
fi
for c in python3 gzip; do command -v "$c" >/dev/null 2>&1 || { echo "command not found: $c" >&2; missing=1; }; done
python3 -c "import openpyxl" 2>/dev/null || { echo "python3 cannot import openpyxl (needed for the .xlsx): pip install openpyxl" >&2; missing=1; }
if [ "$KMEANS_K" != "0" ]; then command -v Rscript >/dev/null || { echo "Rscript not found (needed for KMEANS_K)" >&2; missing=1; }; fi
[ "$missing" -eq 0 ] || exit 1

stage_done() {   # stage_done <mark> <key> [inputs...]
  local mark="$1" key="$2"; shift 2
  [ "$FORCE" = "1" ] && return 1
  [ -f "$mark" ] && [ "$(cat "$mark")" = "$key" ] || return 1
  local f; for f in "$@"; do [ -e "$f" ] && [ "$f" -nt "$mark" ] && return 1; done
  return 0
}
mark_done() { echo "$2" > "$1"; }

log_settings() {
  echo "Lineage order: ${TARGETS:-(natural order)}" | tee -a "$LOG"
  if [ -n "$BARCODE_PREFIX" ]; then echo "Barcodes kept: starting with $BARCODE_PREFIX" | tee -a "$LOG"
  else echo "Barcodes kept: all" | tee -a "$LOG"; fi
  if [ "$COUNT_MODE" = "max" ]; then echo "Count filter: barcodes with max count < $MIN_COUNT removed (COUNT_MODE=max${MAX_EXCLUDE:+, max without $MAX_EXCLUDE})" | tee -a "$LOG"
  else echo "Count filter: counts < $MIN_COUNT -> 0 (COUNT_MODE=cell)${MIN_COUNT_BY:+, own thresholds: $MIN_COUNT_BY}" | tee -a "$LOG"; fi
  if [ -n "$CONTAM1_RULES" ]; then
    echo "Contamination filter (preset ${CONTAM_PRESET:-1}${CONTAM1_RULES_USER:+, own rules}): $CONTAM1_RULES" | tee -a "$LOG"
    echo "Frequency: $CONTAM_FREQ the filter (CONTAM_FREQ)" | tee -a "$LOG"
  else
    echo "Contamination filter: none (use -f <preset>)" | tee -a "$LOG"
  fi
  [ -n "$CONTAM1_EXCEPTIONS" ] && echo "Contamination filter exceptions: $CONTAM1_EXCEPTIONS" | tee -a "$LOG"
  echo "Frequency base: $FREQ_BASE (FREQ_BASE)" | tee -a "$LOG"
  if [ "$KMEANS_K" != "0" ]; then echo "k-means: k=$KMEANS_K, set.seed($KMEANS_SEED), lowest-mean cluster removed" | tee -a "$LOG"; fi
  return 0
}

rm -f "$WORK/failed.txt"
if [ "$FROM_COMBINER" = "1" ]; then
# ---- -c: start after Bartender, from this script's own combiner output in $WORK ----
#      $WORK/<Experiment>/<Experiment>_total_cluster.csv (or _total_combined.csv) + <Experiment>_sample_order.tsv
  EXPS=""
  for edir in "$WORK"/*/; do
    exp="$(basename "$edir")"
    case "$exp" in scripts|._*) continue ;; esac
    if [ -n "$EXPERIMENTS" ]; then case " $EXPERIMENTS " in *" $exp "*) ;; *) continue ;; esac; fi
    ls "$edir/${exp}"_total*.csv >/dev/null 2>&1 && [ -s "$edir/${exp}_sample_order.tsv" ] || continue
    EXPS="$EXPS$exp "
  done
  EXPS=$(echo "$EXPS" | tr ' ' '\n' | grep -v '^$' | sort -uV | tr '\n' ' ')
  [ -n "$EXPS" ] || { echo "No Bartender combiner output in $WORK (run once without -c first)" >&2; exit 1; }
  echo "Start after Bartender (-c), combiner output in $WORK, Experiments: $EXPS" | tee -a "$LOG"
  echo "Lineages per time_point: from each <Experiment>_sample_order.tsv" | tee -a "$LOG"
  if [ -n "$TARGETS" ]; then
    for exp in $EXPS; do
      ex=$(awk -F'\t' -v t=" $TARGETS " 'NR>1 && !index(t, " " $3 " ") {printf "%s ", $3}' "$WORK/$exp/${exp}_sample_order.tsv")
      [ -n "$ex" ] && echo "note: $exp was combined with Lineages not given now ($ex); they are left out of the tables, but the clusters were formed with them. Run again without -c (FORCE=1) to combine only the Lineages given." | tee -a "$LOG"
    done
  fi
  log_settings
else
# ---- input files -> manifest: Experiment, sample, Lineage, path ----
MANIFEST="$WORK/input_manifest.tsv"
printf "Experiment\tsample\tLineage\tpath\n" > "$MANIFEST"
find "$INPUT_DIR" -type f \( -name '*.fastq' -o -name '*.fastq.gz' -o -name '*.fq' -o -name '*.fq.gz' \) \
     -not -path "$WORK/*" | sort -V | while read -r f; do
  name="$(basename "$f")"
  case "$name" in ._*) continue ;; esac   # macOS resource-fork files on external disks
  case "$name" in *-*) ;; *) echo "skip (no '-' in name): $f" >&2; continue ;; esac
  exp="${name%%-*}"                       # B1
  rest="${name#*-}"                       # T4_S1.fastq.gz
  lineage="${rest%%[._-]*}"               # T4
  [ -n "$exp" ] && [ -n "$lineage" ] || { echo "skip (cannot read Experiment/Lineage): $f" >&2; continue; }
  printf "%s\t%s\t%s\t%s\n" "$exp" "${exp}-${lineage}" "$lineage" "$f"
done >> "$MANIFEST"
if [ -n "$EXPERIMENTS" ]; then
  awk -F'\t' -v m=" $EXPERIMENTS " 'NR==1 || index(m, " " $1 " ")' "$MANIFEST" > "$MANIFEST.tmp" && mv "$MANIFEST.tmp" "$MANIFEST"
fi
if [ -n "$TARGETS" ]; then               # only the Lineages given are analysed
  skipped=$(awk -F'\t' -v t=" $TARGETS " 'NR>1 && !index(t, " " $3 " ") {print $3}' "$MANIFEST" | sort -uV | tr '\n' ' ')
  awk -F'\t' -v t=" $TARGETS " 'NR==1 || index(t, " " $3 " ")' "$MANIFEST" > "$MANIFEST.tmp" && mv "$MANIFEST.tmp" "$MANIFEST"
fi
dups=$(awk -F'\t' 'NR>1{c[$2]++} END{for(k in c) if(c[k]>1) print k}' "$MANIFEST")
if [ -n "$dups" ]; then
  echo "Same Experiment-Lineage in more than one file (see $MANIFEST):" >&2; echo "$dups" | sed 's/^/  /' >&2; exit 1
fi
n_files=$(($(wc -l < "$MANIFEST") - 1))
[ "$n_files" -gt 0 ] || { echo "No fastq / fastq.gz files with '<Experiment>-<Lineage>' names under $INPUT_DIR" >&2; exit 1; }
EXPS=$(awk -F'\t' 'NR>1{print $1}' "$MANIFEST" | sort -uV | tr '\n' ' ')
echo "Found $n_files files, Experiments: $EXPS" | tee -a "$LOG"
log_settings
[ -n "${skipped:-}" ] && echo "Lineages not given on the command line (not analysed): $skipped" | tee -a "$LOG"
if [ -n "$TARGETS" ]; then
  missing_l=$(for l in $TARGETS; do awk -F'\t' -v l="$l" 'NR>1 && $3==l {f=1} END{exit !f}' "$MANIFEST" || printf "%s " "$l"; done)
  [ -n "$missing_l" ] && echo "Lineages given but with no fastq: $missing_l" | tee -a "$LOG"
fi

ordered_samples() {
  awk -F'\t' -v e="$1" -v t="$TARGETS" '
    BEGIN{ n=split(t, a, " "); for(i=1;i<=n;i++) r[a[i]]=i }
    NR>1 && $1==e { printf "%d\t%s\n", ($3 in r ? r[$3] : 100000), $2 }' "$MANIFEST" \
  | sort -t$'\t' -k1,1n -k2,2V | cut -f2
}

# ---- one sample: extractor -> bartender_single ----
process_sample() {
  local exp="$1" sample="$2" path="$3"
  local dir="$WORK/$exp/$sample"; mkdir -p "$dir"
  local m1="$dir/.extract.done" m2="$dir/.single.done"
  local k1="extract -q ? -p $PATTERN -m $EXTRACT_MISMATCH" k2="single -d $CLUSTER_D"
  if stage_done "$m1" "$k1" "$path" && [ -s "$dir/${sample}_barcode.txt" ] \
     && stage_done "$m2" "$k2" "$dir/${sample}_barcode.txt" && [ -s "$dir/${sample}_cluster.csv" ]; then
    echo "[skip] $sample"; return 0
  fi
  echo "[run ] $sample  ($(date '+%H:%M:%S'))"
  (
    set -e
    cd "$dir"
    echo "$path" > source_file.txt
    if ! stage_done "$m1" "$k1" "$path" || [ ! -s "${sample}_barcode.txt" ]; then
      rm -f "$m1" "$m2"
      case "$path" in
        *.gz) gzip -dc "$path" > "${sample}.fq"; fq="${sample}.fq" ;;   # the original .gz is kept
        *)    fq="$path" ;;
      esac
      bt bartender_extractor_com -f "$fq" -o "$sample" -q '?' -p "$PATTERN" -m "$EXTRACT_MISMATCH"
      [ "$CLEAN" = "1" ] && rm -f "${sample}.fq"
      mark_done "$m1" "$k1"
    fi
    rm -f "$m2" "${sample}_cluster.csv" "${sample}_quality.csv"
    bt bartender_single_com -f "${sample}_barcode.txt" -o "$sample" -d "$CLUSTER_D"
    mark_done "$m2" "$k2"
  ) >> "$dir/${sample}.log" 2>&1 || { echo "[FAIL] $sample -> $dir/${sample}.log" | tee -a "$WORK/failed.txt" >&2; return 0; }
}

{
for exp in $EXPS; do
  echo "===== $exp ====="
  while IFS=$'\t' read -r e sample lineage path; do
    process_sample "$e" "$sample" "$path" < /dev/null
  done < <(awk -F'\t' -v e="$exp" 'NR>1 && $1==e' "$MANIFEST")

  # combiner per Experiment, samples in Lineage order
  edir="$WORK/$exp"; order="$edir/${exp}_sample_order.tsv"
  printf "time_point\tsample\tLineage\n" > "$order.new"
  files=""; k=0; deps=()
  for s in $(ordered_samples "$exp"); do
    d="$edir/$s"
    if [ -s "$d/${s}_cluster.csv" ] && [ -s "$d/${s}_quality.csv" ]; then
      k=$((k+1))
      printf "time_point_%d\t%s\t%s\n" "$k" "$s" "${s#*-}" >> "$order.new"
      files+="$d/${s}_cluster.csv,$d/${s}_quality.csv,"
      deps+=("$d/${s}_cluster.csv" "$d/${s}_quality.csv")
    fi
  done
  files="${files%,}"
  if [ "$k" -eq 0 ]; then echo "[$exp] no samples for the combiner"; rm -f "$order.new"; continue; fi
  cmark="$edir/.combiner.done"; ckey="$(cut -f1-3 "$order.new" | tr '\n' ' ')"
  mv "$order.new" "$order"
  if stage_done "$cmark" "$ckey" "${deps[@]}" \
     && { [ -s "$edir/${exp}_total_cluster.csv" ] || [ -s "$edir/${exp}_total_combined.csv" ]; }; then
    echo "[$exp] combiner: skip (done)"; continue
  fi
  rm -f "$cmark"
  echo "[$exp] combiner: $k samples -> ${exp}_total"
  if ( cd "$edir" && bt bartender_combiner_com -f "$files" -o "${exp}_total" ) > "$edir/${exp}_combiner.log" 2>&1; then
    mark_done "$cmark" "$ckey"
  else
    echo "[FAIL] $exp combiner -> $edir/${exp}_combiner.log" | tee -a "$WORK/failed.txt"
  fi
done
} 2>&1 | tee -a "$LOG"
fi

# ---- filter, log10 frequency, one CSV per group ----
cat > "$WORK/scripts/static_merge.py" <<'PY'
import csv, glob, math, os, re, sys
work, exps, targets, min_count = sys.argv[1], sys.argv[2].split(), sys.argv[3].split(), float(sys.argv[4])
prefixes = tuple(p.upper() for p in (sys.argv[5].split() if len(sys.argv) > 5 else []))
contam_spec = sys.argv[6] if len(sys.argv) > 6 else ""
exc_file = sys.argv[7] if len(sys.argv) > 7 else ""
freq_mode = sys.argv[8] if len(sys.argv) > 8 else "after"
count_mode = sys.argv[9] if len(sys.argv) > 9 else "cell"
max_skip = set(sys.argv[10].split()) if len(sys.argv) > 10 else set()
freq_base = sys.argv[11] if len(sys.argv) > 11 else "kept"
minby_spec = sys.argv[12] if len(sys.argv) > 12 else ""
kmeans_k = int(sys.argv[13]) if len(sys.argv) > 13 and sys.argv[13] else 0
kmeans_seed = int(sys.argv[14]) if len(sys.argv) > 14 and sys.argv[14] else 1
minby = {}                               # "Mllt1: G20=3, B20=10 ; Mllt4: MPP4=3" -> {(exp, Lineage): n}
for part in minby_spec.split(";"):
    if ":" in part:
        es, ls = part.split(":", 1)
        for x in ls.split(","):
            if "=" in x:
                l, n = x.split("=", 1)
                for e in es.split(","):
                    minby[(e.strip(), l.strip())] = float(n)
PSEUDO = 1e-6
tp_re = re.compile(r"time_point_?(\d+)", re.I)

def natkey(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]

def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0

def group_of(exp):                      # B1 -> B, Hhex2 -> Hhex, B1s -> Bs (no number: the name itself)
    g = re.sub(r"\d+([a-z]*)$", r"\1", exp)
    return g or exp

def parse_contam(spec):                  # "E1,E2: r1, r2 ; E3: r3" -> {exp: [rule text, ...]}
    out = {}
    for part in spec.split(";"):
        if not part.strip():
            continue
        if ":" not in part:
            sys.exit(f"CONTAM1_RULES: missing ':' in '{part.strip()}'")
        es, rs = part.split(":", 1)
        rules = [r.strip() for r in rs.split(",") if r.strip()]
        for e in es.split(","):
            if e.strip():
                out.setdefault(e.strip(), []).extend(rules)
    return out

def rule_matcher(rule, lineages):        # rule text -> function(set of detected Lineages) -> bool
    r = rule.replace(" ", "")
    single = r.endswith("#1"); r = r[:-2] if single else r
    not_t = r.endswith("!T"); r = r[:-2] if not_t else r
    members = set()
    for tok in r.split("+"):
        m = re.fullmatch(r"(\d+)w", tok, re.I)
        if m:
            hit = {l for l in lineages if re.fullmatch(r"[A-Za-z]+" + m.group(1), l)}
        else:
            hit = {tok} & set(lineages)
        if not hit:
            print(f"  note: '{tok}' in rule '{rule}' matches no Lineage")
        members |= hit
    tset = {l for l in members if l.upper().startswith("T")}
    def f(det):
        if not det or not det <= members:
            return False
        if single and len(det) != 1:
            return False
        if not_t and det & tset:
            return False
        return True
    return f

contam = parse_contam(contam_spec)
exceptions = {}                          # (exp, center) -> "keep" / "remove"
if exc_file:
    with open(exc_file) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3 or p[2].strip().lower() not in ("keep", "remove"):
                continue                 # header or malformed line
            exceptions[(p[0].strip(), p[1].strip().upper())] = p[2].strip().lower()

groups = {}
for exp in exps:
    groups.setdefault(group_of(exp), []).append(exp)

for g, members in groups.items():
    rows, lins = [], set()          # rows: (exp, barcode_id, center, {Lineage: count})
    tot_raw = {}                    # column totals over every combiner barcode (FREQ_BASE=raw)
    for exp in sorted(members, key=natkey):
        edir = os.path.join(work, exp)
        cands = [p for p in sorted(glob.glob(os.path.join(edir, f"{exp}_total*.csv")))]
        pref = [p for suf in ("_cluster.csv", "_combined.csv") for p in cands if p.endswith(suf)]
        if not (pref or cands):
            print(f"[{exp}] no combiner output"); continue
        comb = (pref or cands)[0]
        order = {}
        with open(os.path.join(edir, f"{exp}_sample_order.tsv")) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                order[int(r["time_point"].split("_")[-1])] = r["Lineage"]
        with open(comb, newline="") as f:
            rd = csv.reader(f)
            header = [h.strip() for h in next(rd)]
            tp = [(i, int(m.group(1))) for i, h in enumerate(header) if (m := tp_re.fullmatch(h))]
            if not tp:
                n = len(order); tp = [(len(header) - n + j, j + 1) for j in range(n)]
            ci = next((i for i, h in enumerate(header) if h.lower() == "center"), None)
            k = kept = other = 0
            for row in rd:
                if not row:
                    continue
                k += 1
                center = row[ci].strip() if ci is not None else ""
                for i, t in tp:
                    if targets and order[t] not in targets:
                        continue
                    v = num(row[i]) if i < len(row) else 0.0
                    tot_raw[(exp, order[t])] = tot_raw.get((exp, order[t]), 0.0) + v
                if prefixes and not center.upper().startswith(prefixes):   # not one of the chosen barcodes
                    other += 1
                    continue
                counts = {}
                for i, t in tp:
                    if targets and order[t] not in targets:             # Lineage not given -> not used
                        continue
                    v = num(row[i]) if i < len(row) else 0.0
                    if count_mode == "cell":
                        mc_ = minby.get((exp, order[t]), min_count)      # MIN_COUNT_BY, else MIN_COUNT
                        counts[order[t]] = v if v >= mc_ else 0.0        # < threshold -> 0
                    else:
                        counts[order[t]] = v                             # kept as counted
                    lins.add(order[t])
                if count_mode == "max":
                    vals = [v for l, v in counts.items() if l not in max_skip]
                    if max(vals, default=0.0) < min_count:               # max over Lineages < MIN_COUNT
                        continue
                elif not any(v > 0 for v in counts.values()):            # 0 in every Lineage -> removed
                    continue
                kept += 1
                rows.append((exp, f"{exp}_{k}", center, counts))
        pre = f"{other} not starting with {'/'.join(prefixes)} removed, " if prefixes else ""
        rule = (f"counts < {min_count:g} -> 0" if count_mode == "cell"
                else f"barcodes with max count < {min_count:g} removed")
        print(f"[{exp}] {os.path.basename(comb)}: {k} barcodes, {pre}{rule}, {kept} kept")
    if not rows:
        continue
    rank = {t: i for i, t in enumerate(targets)}
    cols = sorted(lins, key=lambda x: (rank.get(x, len(rank)), natkey(x)))
    tot_before = {}
    for exp, _, _, c in rows:
        for l in cols:
            tot_before[(exp, l)] = tot_before.get((exp, l), 0.0) + c.get(l, 0.0)
    if any(e in contam for e in members) or any(k[0] in members for k in exceptions):   # contamination filter 1
        removed, keep = [], []
        for exp in sorted(members, key=natkey):
            rules = contam.get(exp, [])
            has_exc = any(k[0] == exp for k in exceptions)
            if not rules and not has_exc:
                continue
            fs = [(r, rule_matcher(r, cols)) for r in rules]
            n_rm = {r: 0 for r in rules}; n0 = sum(1 for x in rows if x[0] == exp); n_exc_k = n_exc_r = 0
            for x in rows:
                if x[0] != exp:
                    continue
                det = {l for l, v in x[3].items() if v > 0}
                hit = next((r for r, f in fs if f(det)), None)
                act = exceptions.get((exp, x[2].upper()))
                if act == "keep" and hit:
                    n_exc_k += 1; hit = None
                elif act == "remove" and not hit:
                    n_exc_r += 1; hit = "exception"
                if hit:
                    n_rm[hit] = n_rm.get(hit, 0) + 1; removed.append((x, hit))
            n_rm.pop("exception", None)
            msg = ", ".join(f"{r} -> {n}" for r, n in n_rm.items())
            if has_exc:
                msg += f"{', ' if msg else ''}exceptions: {n_exc_k} kept, {n_exc_r} removed"
            print(f"[{exp}] contamination filter 1: {msg}; {n0 - len([1 for y, _ in removed if y[0] == exp])} of {n0} kept")
        drop = {id(x) for x, _ in removed}
        rows = [x for x in rows if id(x) not in drop]
        with open(os.path.join(work, f"{g}_contam1_removed.csv"), "w", newline="") as fr_:
            w = csv.writer(fr_); w.writerow(["Experiment", "barcode_id", "Center", "rule"] + cols)
            for (exp, bid, center, c), r in removed:
                w.writerow([exp, bid, center, r] + [f"{c.get(l, 0.0):g}" for l in cols])
    tot = {}
    for exp, _, _, c in rows:
        for l in cols:
            tot[(exp, l)] = tot.get((exp, l), 0.0) + c.get(l, 0.0)
    if freq_mode == "before":                   # frequency as computed before the contamination filter
        tot = tot_before
    if freq_base == "raw":                      # frequency over every combiner barcode (no filter at all)
        tot = tot_raw
    def ex_label(exp, members_sorted):          # B1 -> Ex1, Hhex2 -> Ex2; no number -> position
        m = re.search(r"(\d+)[a-z]*$", exp)
        return f"Ex{m.group(1)}" if m else f"Ex{members_sorted.index(exp) + 1}"
    msorted = sorted(members, key=natkey)
    table = []                                  # (exp, bid, center, counts, log10 values)
    for exp, bid, center, c in rows:
        vals = []
        for l in cols:
            t = tot[(exp, l)]
            fr = c.get(l, 0.0) / t if t > 0 else 0.0
            vals.append(round(math.log10((fr + PSEUDO) * 100), 6))
        table.append((exp, bid, center, c, vals))
    if kmeans_k > 0 and len(table) > kmeans_k:  # k-means on the log10 table, lowest-mean cluster removed
        import subprocess, tempfile
        with tempfile.TemporaryDirectory() as td:
            mi, mo = os.path.join(td, "m.tsv"), os.path.join(td, "cl.txt")
            with open(mi, "w") as fm:
                for x in table:
                    fm.write("\t".join(repr(v) for v in x[4]) + "\n")
            rcode = ("m <- as.matrix(read.delim(commandArgs(TRUE)[1], header=FALSE)); "
                     f"set.seed({kmeans_seed}); km <- kmeans(m, {kmeans_k}); "
                     "low <- which.min(rowMeans(km$centers)); "
                     "writeLines(c(as.character(low), as.character(km$cluster)), commandArgs(TRUE)[2])")
            subprocess.run(["Rscript", "-e", rcode, mi, mo], check=True)
            res = open(mo).read().split()
        low, cl = int(res[0]), [int(v) for v in res[1:]]
        with open(os.path.join(work, f"{g}_kmeans_clusters.csv"), "w", newline="") as fk:
            wk = csv.writer(fk); wk.writerow(["Experiment", "barcode_id", "Center", "cluster", "removed"])
            for x, k_ in zip(table, cl):
                wk.writerow([x[0], x[1], x[2], k_, "yes" if k_ == low else ""])
        n_low = cl.count(low)
        table = [x for x, k_ in zip(table, cl) if k_ != low]
        print(f"[{g}] k-means k={kmeans_k} set.seed({kmeans_seed}): cluster {low} (lowest mean centre, {n_low} barcodes) removed; {len(table)} kept")
    rows = [x[:4] for x in table]
    from openpyxl import Workbook
    wb = Workbook(); ws = wb.active; ws.title = "BC"
    ws.append([None, "Center"] + cols)
    head = ["Experiment", "barcode_id", "Center"] + cols
    with open(os.path.join(work, f"{g}_counts.csv"), "w", newline="") as fc:
        wc = csv.writer(fc); wc.writerow(head)
        for exp, bid, center, c, vals in table:
            wc.writerow([exp, bid, center] + [f"{c.get(l, 0.0):g}" for l in cols])
            ws.append([ex_label(exp, msorted), center] + vals)
    out = os.path.join(work, f"{g}.xlsx")
    wb.save(out)
    labels = ", ".join(f"{e}={ex_label(e, msorted)}" for e in msorted)
    print(f"{g}.xlsx (sheet BC): {len(rows)} barcodes from {labels}; {len(cols)} Lineages: {' '.join(cols)}")
PY

MKEY="exps=$EXPS | targets=$TARGETS | mode=$COUNT_MODE min=$MIN_COUNT maxex=$MAX_EXCLUDE base=$FREQ_BASE minby=$MIN_COUNT_BY km=$KMEANS_K/$KMEANS_SEED | prefix=$BARCODE_PREFIX | contam1=$CONTAM1_RULES | freq=$CONTAM_FREQ | exc=$CONTAM1_EXCEPTIONS | xlsx"
MMARK="$WORK/.merge.done"
mdeps=(); for e in $EXPS; do mdeps+=("$WORK/$e/.combiner.done"); done
[ -n "$CONTAM1_EXCEPTIONS" ] && mdeps+=("$CONTAM1_EXCEPTIONS")
if stage_done "$MMARK" "$MKEY" "${mdeps[@]}" && ls "$WORK"/*.xlsx >/dev/null 2>&1; then
  echo "filter / log10 / CSV: skip (done)" | tee -a "$LOG"
elif python3 "$WORK/scripts/static_merge.py" "$WORK" "$EXPS" "$TARGETS" "$MIN_COUNT" "$BARCODE_PREFIX" "$CONTAM1_RULES" "$CONTAM1_EXCEPTIONS" "$CONTAM_FREQ" "$COUNT_MODE" "$MAX_EXCLUDE" "$FREQ_BASE" "$MIN_COUNT_BY" "$KMEANS_K" "$KMEANS_SEED" 2>&1 | tee -a "$LOG"; then
  mark_done "$MMARK" "$MKEY"
else
  echo "[FAIL] filter / log10 / CSV (see $LOG)" | tee -a "$WORK/failed.txt"
fi

if [ -s "$WORK/failed.txt" ]; then
  echo "Some steps failed: see $WORK/failed.txt (re-run to retry only those)"; exit 1
fi
echo "Done: $WORK"
