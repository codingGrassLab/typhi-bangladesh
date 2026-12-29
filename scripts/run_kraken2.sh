#!/usr/bin/env bash
set -uo pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
CLEAN="$BASE/fastq_clean"
OUT="$BASE/results/kraken2"
WORK="$BASE/work"
SAMPLES="$BASE/samples.tsv"
FASTP_LOG="$WORK/fastp_run.tsv"
: "${DB:=$HOME/db/k2_standard_08_GB_20261022}"

: "${KRAKEN2:=kraken2}"

THREADS="${THREADS:-10}"
SALMONELLA_TAXID=590
SENTERICA_TAXID=28901
TYPHI_TAXID=90370

for p in "$CLEAN" "$SAMPLES" "$FASTP_LOG"; do
    [ -e "$p" ] || { echo "ERROR: missing $p" >&2; exit 1; }
done
command -v "$KRAKEN2" >/dev/null || { echo "ERROR: kraken2 not on PATH; activate the bioinformatics environment" >&2; exit 1; }
for f in hash.k2d opts.k2d taxo.k2d; do
    [ -s "$DB/$f" ] || { echo "ERROR: database file missing: $DB/$f" >&2; exit 1; }
done

RUNLOG="$WORK/kraken2_run.csv"
mkdir -p "$OUT" "$WORK"
RUNLOG_HEADER='run,model,pairs_expected,pairs_processed,classified_pct,salmonella_pairs,salmonella_pct,senterica_pairs,senterica_pct,typhi_pairs,typhi_pct,non_salmonella_pct,top_other_species,top_other_pct,seconds,status'

ALL="$WORK/.kraken2_all"
awk -F'\t' '
  FNR==1 { for (i=1;i<=NF;i++) h[FILENAME,$i]=i; next }
  FILENAME==ARGV[1] {
      if ($(h[FILENAME,"status"])=="ok")
          pairs[$(h[FILENAME,"run"])] = $(h[FILENAME,"reads_after"]) / 2
      next
  }
  $(h[FILENAME,"keep"])=="yes" {
      r = $(h[FILENAME,"run_accession"])
      printf "%s\t%s\t%s\n", r, $(h[FILENAME,"instrument_model"]), (r in pairs ? pairs[r] : "NA")
  }' "$FASTP_LOG" "$SAMPLES" | sort > "$ALL"

TODO="$WORK/.kraken2_todo"
: > "$TODO"
n_todo=0
while IFS=$'\t' read -r run model pairs; do
    if [ -s "$OUT/${run}.k2report" ] && [ -s "$OUT/${run}.log" ]; then
        continue
    fi
    if [ ! -s "$CLEAN/${run}_1.fastq.gz" ] || [ ! -s "$CLEAN/${run}_2.fastq.gz" ]; then
        continue
    fi
    if [ "$pairs" = NA ]; then
        continue
    fi
    printf '%s\t%s\t%s\n' "$run" "$model" "$pairs" >> "$TODO"
    n_todo=$((n_todo+1))
done < "$ALL"

if [ "$n_todo" -eq 0 ]; then exit 0; fi
[ -f "$RUNLOG" ] || echo "$RUNLOG_HEADER" > "$RUNLOG"

report_numbers() {
    awk -F'\t' -v sg="$SALMONELLA_TAXID" -v se="$SENTERICA_TAXID" \
               -v ty="$TYPHI_TAXID" '
      { tid=$5; n=$2; name=$6; sub(/^ +/, "", name) }
      tid==0  { uncl=n }
      tid==1  { root=n }
      tid==sg { salm=n }
      tid==se { sen=n }
      tid==ty { typhi=n }
      {
          depth = match($6, /[^ ]/) - 1
          path[depth] = tid
          for (d in path) if (d+0 > depth) delete path[d]
          in_salm = 0
          for (d in path) if (path[d]==sg) in_salm = 1
      }
      $4=="S" && !in_salm && n>top { top=n; topname=name }
      END {
          total = uncl + root
          printf "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n",
                 total, root, salm, sen, typhi, root-salm, top,
                 (topname=="" ? "none" : topname)
      }' "$1"
}

while IFS=$'\t' read -r run model expected; do
    [ -n "$run" ] || { echo "ERROR: empty run accession in todo list" >&2; exit 1; }

    rep="$OUT/${run}.k2report"; log="$OUT/${run}.log"
    rep_part="${rep}.part";       log_part="${log}.part"
    rm -f "${rep_part:?}" "${log_part:?}"

    t0=$(date +%s)
    if ! "$KRAKEN2" \
            --db "$DB" --memory-mapping \
            --threads "$THREADS" \
            --paired --gzip-compressed \
            --output /dev/null \
            --report "$rep_part" \
            "$CLEAN/${run}_1.fastq.gz" "$CLEAN/${run}_2.fastq.gz" \
            2> "$log_part"; then
        echo "  kraken2 FAILED -- see $log_part" >&2
        tail -5 "$log_part" >&2
        echo "$run,\"$model\",$expected,,,,,,,,,,,,$(( $(date +%s) - t0 )),kraken2_failed" >> "$RUNLOG"
        exit 1
    fi
    secs=$(( $(date +%s) - t0 ))

    if [ ! -s "$rep_part" ]; then
        echo "  VERIFY FAILED: empty report" >&2
        echo "$run,\"$model\",$expected,,,,,,,,,,,,$secs,verify_failed" >> "$RUNLOG"
        exit 1
    fi
    processed=$(awk '/sequences \(.*\) processed/{print $1; exit}' "$log_part")
    nums=$(report_numbers "$rep_part")
    total=$(printf      '%s' "$nums" | cut -f1)
    classified=$(printf '%s' "$nums" | cut -f2)
    salm=$(printf       '%s' "$nums" | cut -f3)
    sen=$(printf        '%s' "$nums" | cut -f4)
    typhi=$(printf      '%s' "$nums" | cut -f5)
    nonsalm=$(printf    '%s' "$nums" | cut -f6)
    topn=$(printf       '%s' "$nums" | cut -f7)
    topname=$(printf    '%s' "$nums" | cut -f8)

    reason=""
    [ -n "$processed" ] || reason="no 'sequences processed' line in the Kraken2 log"
    [ -z "$reason" ] && [ "$processed" -ne "$expected" ] && \
        reason="Kraken2 processed $processed pairs, fastp left $expected"
    [ -z "$reason" ] && [ "$total" -ne "$expected" ] && \
        reason="report accounts for $total pairs, fastp left $expected"
    if [ -n "$reason" ]; then
        echo "  VERIFY FAILED: $reason" >&2
        echo "$run,\"$model\",$expected,${processed:-},,,,,,,,,,,$secs,verify_failed" >> "$RUNLOG"
        exit 1
    fi

    mv -f "$rep_part" "$rep"
    mv -f "$log_part" "$log"

    pct() { awk -v a="$1" -v b="$total" 'BEGIN{printf "%.2f", (b>0) ? 100*a/b : 0}'; }
    cls_pct=$(pct "$classified")
    salm_pct=$(pct "$salm")
    sen_pct=$(pct "$sen")
    typhi_pct=$(pct "$typhi")
    nonsalm_pct=$(pct "$nonsalm")
    top_pct=$(pct "$topn")

    printf '%s,"%s",%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,"%s",%s,%s,ok\n' \
        "$run" "$model" "$expected" "$processed" "$cls_pct" \
        "$salm" "$salm_pct" "$sen" "$sen_pct" "$typhi" "$typhi_pct" \
        "$nonsalm_pct" "$topname" "$top_pct" "$secs" >> "$RUNLOG"
done < "$TODO"
