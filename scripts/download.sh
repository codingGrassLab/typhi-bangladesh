#!/usr/bin/env bash

set -uo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
TSV="$ROOT/samples.tsv"
OUT="$ROOT/fastq"
LOG="$ROOT/work/download_log.tsv"
TASKS="$ROOT/work/download_tasks.tsv"
JOBS="${JOBS:-4}"

mkdir -p "$OUT" "$ROOT/work"

if [ "${1:-}" = "--one" ]; then
    IFS=$'\t' read -r run url md5 <<< "$2"
    name="$(basename "$url")"
    f="$OUT/$name"

    if [ -s "$f" ] && [ "$(md5sum "$f" | cut -d' ' -f1)" = "$md5" ]; then
        printf '%s\t%s\tcached\t%s\n' "$run" "$name" "$(stat -c%s "$f")" >> "$LOG"
        exit 0
    fi

    rm -f "$f"
    wget --tries=10 --waitretry=15 --retry-connrefused \
         --timeout=30 --read-timeout=120 \
         -O "$f" "https://$url"

    if [ ! -s "$f" ]; then
        printf '%s\t%s\tFAILED\t0\n' "$run" "$name" >> "$LOG"
        rm -f "$f"
        exit 0
    fi

    got="$(md5sum "$f" | cut -d' ' -f1)"
    if [ "$got" = "$md5" ]; then
        printf '%s\t%s\tok\t%s\n' "$run" "$name" "$(stat -c%s "$f")" >> "$LOG"
    else
        printf '%s\t%s\tFAILED\t0\n' "$run" "$name" >> "$LOG"
        rm -f "$f"
    fi
    exit 0
fi

awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $(h["keep"])=="yes" {
    n = split($(h["fastq_ftp"]), u, ";")
    split($(h["fastq_md5"]), m, ";")
    for (i=1;i<=n;i++) print $(h["run_accession"]) "\t" u[i] "\t" m[i]
  }' "$TSV" > "$TASKS"

xargs -a "$TASKS" -d '\n' -P "$JOBS" -I{} bash "$0" --one {}

total=$(wc -l < "$TASKS")
have=$(ls -1 "$OUT" | grep -c '\.fastq\.gz$' || true)
if [ "$have" -lt "$total" ]; then
    printf '%d of %d files missing\n' "$((total - have))" "$total" >&2
    exit 1
fi
