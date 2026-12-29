#!/usr/bin/env bash
set -euo pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
RAW="$BASE/fastq"
OUT="$BASE/results/fastqc"
WORK="$BASE/work"
LOG="$WORK/fastqc_run.tsv"
SAMPLES="$BASE/samples.tsv"

STAGE_ROOT="${STAGE_ROOT:-$HOME/stage}"
STAGE="$STAGE_ROOT/fastqc_stage"

BATCH_GIB="${BATCH_GIB:-20}"
RESERVE_GIB="${RESERVE_GIB:-15}"
HOST_RESERVE_GIB="${HOST_RESERVE_GIB:-25}"
THREADS="${THREADS:-10}"

: "${FASTQC:=fastqc}"

GIB=1073741824

for p in "$RAW" "$SAMPLES"; do
    [ -e "$p" ] || { echo "ERROR: missing $p" >&2; exit 1; }
done
command -v "$FASTQC" >/dev/null || { echo "ERROR: fastqc not on PATH; activate the bioinformatics environment" >&2; exit 1; }
command -v java >/dev/null || { echo "ERROR: java not on PATH" >&2; exit 1; }

mkdir -p "$OUT" "$WORK" "$STAGE_ROOT"

fstype=$(findmnt -no FSTYPE --target "$STAGE_ROOT")
if [ "$fstype" != "ext4" ]; then
    echo "ERROR: staging dir $STAGE_ROOT is on '$fstype', not ext4" >&2
    exit 1
fi

cleanup() { rm -rf "$STAGE"; }
trap cleanup EXIT INT TERM

EXPECTED="$WORK/expected_fastq_sizes.tsv"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
    $(h["keep"])=="yes" {
        n = split($(h["fastq_bytes"]), b, ";")
        for (i=1; i<=n; i++) printf "%s_%d.fastq.gz\t%s\n", $(h["run_accession"]), i, b[i]
    }' "$SAMPLES" | sort > "$EXPECTED"

TODO="$WORK/.fastqc_todo"
SKIP="$WORK/.fastqc_incomplete"
: > "$TODO"; : > "$SKIP"

n_todo=0
while IFS=$'\t' read -r name want; do
    f="$RAW/$name"
    [ -f "$f" ] || continue
    base="${name%.fastq.gz}"
    if [ -f "$OUT/${base}_fastqc.html" ]; then
        continue
    fi
    have=$(stat -c %s "$f")
    if [ "$have" != "$want" ]; then
        printf '%s\thave=%s\twant=%s\n' "$name" "$have" "$want" >> "$SKIP"
        continue
    fi
    printf '%s\t%s\n' "$name" "$have" >> "$TODO"
    n_todo=$((n_todo+1))
done < "$EXPECTED"

if [ "$n_todo" -eq 0 ]; then
    exit 0
fi
[ -f "$LOG" ] || printf 'batch\tfile\tbytes\tstatus\tseconds\n' > "$LOG"

batch=0

while [ -s "$TODO" ]; do
    batch=$((batch+1))

    avail=$(df -B1 --output=avail "$STAGE_ROOT" | tail -1)
    usable=$(( avail - RESERVE_GIB * GIB ))
    limit=$(( BATCH_GIB * GIB ))
    [ "$usable" -lt "$limit" ] && limit="$usable"

    host_avail=$(df -B1 --output=avail "$BASE" | tail -1)
    host_usable=$(( host_avail - HOST_RESERVE_GIB * GIB ))
    [ "$host_usable" -lt "$limit" ] && limit="$host_usable"

    if [ "$limit" -lt $((2 * GIB)) ]; then
        echo "ERROR: not enough room to stage a batch." >&2
        printf '       ext4 free : %.1f GiB   (reserve %s GiB)\n' \
               "$(awk -v a=$avail -v g=$GIB 'BEGIN{print a/g}')" "$RESERVE_GIB" >&2
        printf '       host free : %.1f GiB   (reserve %s GiB)\n' \
               "$(awk -v h=$host_avail -v g=$GIB 'BEGIN{print h/g}')" "$HOST_RESERVE_GIB" >&2
        exit 1
    fi

    BATCH_LIST="$WORK/.fastqc_batch"
    awk -F'\t' -v lim="$limit" 'BEGIN{s=0}
        { if (NR==1 || s + $2 <= lim) { print; s += $2 } else exit }' "$TODO" > "$BATCH_LIST"
    nb=$(wc -l < "$BATCH_LIST")

    rm -rf "$STAGE"; mkdir -p "$STAGE/in" "$STAGE/out"

    bad=0
    while IFS=$'\t' read -r name want; do
        if ! cp -p "$RAW/$name" "$STAGE/in/$name"; then
            echo "  copy FAILED: $name" >&2
            printf '%s\t%s\t%s\tcopy_failed\t0\n' "$batch" "$name" "$want" >> "$LOG"
            rm -f "$STAGE/in/$name"; bad=$((bad+1)); continue
        fi
        got=$(stat -c %s "$STAGE/in/$name")
        if [ "$got" != "$want" ]; then
            echo "  size mismatch after copy: $name ($got vs $want)" >&2
            printf '%s\t%s\t%s\tcopy_size_mismatch\t0\n' "$batch" "$name" "$want" >> "$LOG"
            rm -f "$STAGE/in/$name"; bad=$((bad+1))
        fi
    done < "$BATCH_LIST"

    staged=$(ls -1 "$STAGE/in" | wc -l)
    if [ "$bad" -gt 3 ]; then
        echo "  $bad files failed to copy in one batch; stopping" >&2
        df -h "$BASE" "$STAGE_ROOT" >&2
        exit 1
    fi
    [ "$staged" -eq 0 ] && { echo "  nothing staged, aborting" >&2; exit 1; }

    t0=$(date +%s)
    "$FASTQC" -t "$THREADS" --outdir "$STAGE/out" "$STAGE"/in/*.fastq.gz
    fq_sec=$(( $(date +%s) - t0 ))

    cp -p "$STAGE"/out/*_fastqc.html "$STAGE"/out/*_fastqc.zip "$OUT"/

    per=$(awk -v s="$fq_sec" -v n="$staged" 'BEGIN{printf "%.2f", s/n}')
    while IFS=$'\t' read -r name want; do
        base="${name%.fastq.gz}"
        if [ -f "$OUT/${base}_fastqc.html" ]; then
            printf '%s\t%s\t%s\tok\t%s\n' "$batch" "$name" "$want" "$per" >> "$LOG"
        fi
    done < "$BATCH_LIST"

    rm -rf "$STAGE"

    tail -n +$((nb+1)) "$TODO" > "$TODO.next" && mv "$TODO.next" "$TODO"
done
