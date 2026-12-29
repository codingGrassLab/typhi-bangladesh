#!/usr/bin/env bash
set -uo pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
RAW="$BASE/fastq"
CLEAN="$BASE/fastq_clean"
REPORTS="$BASE/results/fastp"
WORK="$BASE/work"
SAMPLES="$BASE/samples.tsv"

: "${FASTP:=fastp}"
: "${PY:=python3}"

THREADS="${THREADS:-10}"
COMPRESSION="${COMPRESSION:-4}"
MIN_SURVIVE_PCT="${MIN_SURVIVE_PCT:-60}"
MIN_DEPTH_X="${MIN_DEPTH_X:-20}"
HOST_RESERVE_GIB="${HOST_RESERVE_GIB:-8}"
GENOME_BP=4809037

COMMON_OPTS=(
    --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 20
    --length_required 50
    --detect_adapter_for_pe
)
TWO_COLOUR_RE='NextSeq|NovaSeq'

GIB=1073741824
DELETE_RAW=1

case "${1:-}" in
    --keep-raw) DELETE_RAW=0 ;;
    "")         ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
esac

for p in "$RAW" "$SAMPLES"; do
    [ -e "$p" ] || { echo "ERROR: missing $p" >&2; exit 1; }
done
command -v "$FASTP" >/dev/null || { echo "ERROR: fastp not on PATH; activate the bioinformatics environment" >&2; exit 1; }
command -v "$PY" >/dev/null    || { echo "ERROR: python3 not on PATH" >&2; exit 1; }
[ -n "${RAW:-}" ] && [ -n "${CLEAN:-}" ] || { echo "ERROR: empty path variable" >&2; exit 1; }

mkdir -p "$CLEAN" "$REPORTS" "$WORK"

LOG="$WORK/fastp_run.tsv"
LOG_HEADER='run\tmodel\tpolyg\traw_bytes\tclean_bytes\treads_before\treads_after\tsurvive_pct\tbases_before\tbases_after\tq30_before\tq30_after\tlen_before\tlen_after\tadapter_reads\tadapter_bases\tadapter_seq_r1\tadapter_seq_r2\ttoo_short\tdepth_after\tseconds\tstatus'

ALL="$WORK/.fastp_all"
awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $(h["keep"])=="yes" {
      n = split($(h["fastq_bytes"]), b, ";")
      s = 0; for (i=1;i<=n;i++) s += b[i]
      printf "%s\t%s\t%d\n", $(h["run_accession"]), $(h["instrument_model"]), s
  }' "$SAMPLES" | sort > "$ALL"

TODO="$WORK/.fastp_todo"
: > "$TODO"
n_todo=0
while IFS=$'\t' read -r run model bytes; do
    if [ -s "$CLEAN/${run}_1.fastq.gz" ] && [ -s "$CLEAN/${run}_2.fastq.gz" ] \
       && [ -s "$REPORTS/${run}.json" ]; then
        continue
    fi
    if [ ! -s "$RAW/${run}_1.fastq.gz" ] || [ ! -s "$RAW/${run}_2.fastq.gz" ]; then
        continue
    fi
    printf '%s\t%s\t%s\n' "$run" "$model" "$bytes" >> "$TODO"
    n_todo=$((n_todo+1))
done < "$ALL"

if [ "$n_todo" -eq 0 ]; then exit 0; fi
[ -f "$LOG" ] || printf "$LOG_HEADER\n" > "$LOG"

json_stats() {
    "$PY" - "$1" <<'PY'
import json, sys
try:
    d = json.load(open(sys.argv[1]))
    s = d["summary"]; b = s["before_filtering"]; a = s["after_filtering"]
    ac = d.get("adapter_cutting") or {}
    fr = d.get("filtering_result") or {}
    print("\t".join(str(x) for x in [
        b["total_reads"], a["total_reads"], b["total_bases"], a["total_bases"],
        "%.4f" % b.get("q30_rate", 0), "%.4f" % a.get("q30_rate", 0),
        ac.get("adapter_trimmed_reads", 0), ac.get("adapter_trimmed_bases", 0),
        fr.get("too_short_reads", 0),
        b.get("read1_mean_length", 0), a.get("read1_mean_length", 0),
        ac.get("read1_adapter_sequence", "none") or "none",
        ac.get("read2_adapter_sequence", "none") or "none",
    ]))
except Exception as e:
    print("PARSE_ERROR\t%s" % e)
    sys.exit(1)
PY
}

verify_sample() {
    local run="$1" st="$2"
    local c1="$CLEAN/${run}_1.fastq.gz" c2="$CLEAN/${run}_2.fastq.gz"

    [ -s "$c1" ] || { echo "clean_1 missing or empty"; return 1; }
    [ -s "$c2" ] || { echo "clean_2 missing or empty"; return 1; }
    gzip -t "$c1" 2>/dev/null || { echo "clean_1 gzip corrupt"; return 1; }
    gzip -t "$c2" 2>/dev/null || { echo "clean_2 gzip corrupt"; return 1; }
    case "$st" in PARSE_ERROR*) echo "json unreadable"; return 1 ;; esac

    local rb ra ba surv depth
    rb=$(printf '%s' "$st" | cut -f1)
    ra=$(printf '%s' "$st" | cut -f2)
    ba=$(printf '%s' "$st" | cut -f4)
    [ "${rb:-0}" -gt 0 ] 2>/dev/null || { echo "no reads reported"; return 1; }

    surv=$(awk -v a="$ra" -v b="$rb" 'BEGIN{printf "%.2f", 100*a/b}')
    depth=$(awk -v b="$ba" -v g=$GENOME_BP 'BEGIN{printf "%.1f", b/g}')

    awk -v s="$surv" -v m="$MIN_SURVIVE_PCT" 'BEGIN{exit !(s>=m)}' \
        || { echo "only ${surv}% of reads survived (need ${MIN_SURVIVE_PCT}%)"; return 1; }
    awk -v d="$depth" -v m="$MIN_DEPTH_X" 'BEGIN{exit !(d>=m)}' \
        || { echo "only ${depth}x coverage left (need ${MIN_DEPTH_X}x)"; return 1; }

    return 0
}

while IFS=$'\t' read -r run model rawb; do
    [ -n "$run" ] || { echo "ERROR: empty run accession in todo list" >&2; exit 1; }

    polyg=no
    printf '%s' "$model" | grep -Eq "$TWO_COLOUR_RE" && polyg=yes

    host_avail=$(df -B1 --output=avail "$BASE" | tail -1)
    if [ "$host_avail" -lt $(( HOST_RESERVE_GIB * GIB )) ]; then
        echo "ERROR: only $(awk -v a=$host_avail -v g=$GIB 'BEGIN{printf "%.1f", a/g}') GiB free on the data drive," >&2
        echo "       below the ${HOST_RESERVE_GIB} GiB reserve. Stopping." >&2
        exit 1
    fi

    opts=("${COMMON_OPTS[@]}")
    if [ "$polyg" = yes ]; then opts+=(--trim_poly_g); else opts+=(--disable_trim_poly_g); fi

    t0=$(date +%s)
    if ! "$FASTP" \
            -i "$RAW/${run}_1.fastq.gz" -I "$RAW/${run}_2.fastq.gz" \
            -o "$CLEAN/${run}_1.fastq.gz" -O "$CLEAN/${run}_2.fastq.gz" \
            "${opts[@]}" \
            --thread "$THREADS" --compression "$COMPRESSION" \
            --json "$REPORTS/${run}.json" --html "$REPORTS/${run}.html" \
            --report_title "$run  ($model)" \
            2> "$REPORTS/${run}.stderr"; then
        echo "  fastp FAILED -- see $REPORTS/${run}.stderr" >&2
        tail -5 "$REPORTS/${run}.stderr" >&2
        rm -f "${CLEAN:?}/${run:?}_1.fastq.gz" "${CLEAN:?}/${run:?}_2.fastq.gz"
        printf '%s\t%s\t%s\t%s\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t%s\tfastp_failed\n' \
            "$run" "$model" "$polyg" "$rawb" "$(( $(date +%s) - t0 ))" >> "$LOG"
        exit 1
    fi
    secs=$(( $(date +%s) - t0 ))

    st=$(json_stats "$REPORTS/${run}.json")
    reason=$(verify_sample "$run" "$st"); vrc=$?

    c1b=$(stat -c %s "$CLEAN/${run}_1.fastq.gz" 2>/dev/null || echo 0)
    c2b=$(stat -c %s "$CLEAN/${run}_2.fastq.gz" 2>/dev/null || echo 0)
    cleanb=$(( c1b + c2b ))

    rb=$(printf  '%s' "$st" | cut -f1)
    ra=$(printf  '%s' "$st" | cut -f2)
    bb=$(printf  '%s' "$st" | cut -f3)
    ba=$(printf  '%s' "$st" | cut -f4)
    q3b=$(printf '%s' "$st" | cut -f5)
    q3a=$(printf '%s' "$st" | cut -f6)
    adr=$(printf '%s' "$st" | cut -f7)
    adb=$(printf '%s' "$st" | cut -f8)
    shr=$(printf '%s' "$st" | cut -f9)
    lnb=$(printf '%s' "$st" | cut -f10)
    lna=$(printf '%s' "$st" | cut -f11)
    as1=$(printf '%s' "$st" | cut -f12)
    as2=$(printf '%s' "$st" | cut -f13)
    surv=$(awk -v a="${ra:-0}" -v b="${rb:-1}" 'BEGIN{printf "%.2f", 100*a/b}')
    depth=$(awk -v b="${ba:-0}" -v g=$GENOME_BP 'BEGIN{printf "%.1f", b/g}')
    st_txt=ok
    [ "$vrc" -ne 0 ] && st_txt="verify_failed"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$run" "$model" "$polyg" "$rawb" "$cleanb" "$rb" "$ra" "$surv" \
        "$bb" "$ba" "$q3b" "$q3a" "$lnb" "$lna" "$adr" "$adb" "$as1" "$as2" \
        "$shr" "$depth" "$secs" "$st_txt" >> "$LOG"

    if [ "$vrc" -ne 0 ]; then
        echo "  VERIFY FAILED: $reason" >&2
        mv -f "${CLEAN:?}/${run:?}_1.fastq.gz" "${CLEAN:?}/${run:?}_1.fastq.gz.rejected" 2>/dev/null
        mv -f "${CLEAN:?}/${run:?}_2.fastq.gz" "${CLEAN:?}/${run:?}_2.fastq.gz.rejected" 2>/dev/null
        echo "  the raw pair is untouched" >&2
        exit 1
    fi

    if [ "$DELETE_RAW" -eq 1 ]; then
        rm -f "${RAW:?}/${run:?}_1.fastq.gz" "${RAW:?}/${run:?}_2.fastq.gz"
    fi
done < "$TODO"
