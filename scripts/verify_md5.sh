#!/usr/bin/env bash

set -uo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
TSV="$ROOT/samples.tsv"
OUT="$ROOT/fastq"
LIST="$ROOT/work/fastq_md5.tsv"
LOG="$ROOT/work/md5_verify.log"
JOBS="${JOBS:-4}"

mkdir -p "$ROOT/work"

if [ "${1:-}" = "--one" ]; then
    IFS=$'\t' read -r name want <<< "$2"
    f="$OUT/$name"

    if [ ! -s "$f" ]; then
        printf '%s\tMISSING\t%s\t-\n' "$name" "$want" >> "$LOG"
        exit 0
    fi

    got="$(md5sum "$f" | cut -d' ' -f1)"
    if [ "$got" = "$want" ]; then
        printf '%s\tOK\t%s\t%s\n' "$name" "$want" "$got" >> "$LOG"
    else
        printf '%s\tBAD\t%s\t%s\n' "$name" "$want" "$got" >> "$LOG"
    fi
    exit 0
fi

report() {
    [ -s "$LOG" ] || return 1
    local bad
    bad=$(awk -F'\t' '$2!="OK"{printf "  %-10s %s\n", $2, $1}' "$LOG")
    if [ -n "$bad" ]; then
        printf '%s\n' "$bad" >&2
        return 1
    fi
    [ "$(wc -l < "$LOG")" -eq "$(wc -l < "$LIST")" ] || return 1
    return 0
}

awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $(h["keep"])=="yes" {
    n = split($(h["fastq_ftp"]), u, ";")
    split($(h["fastq_md5"]), m, ";")
    for (i=1;i<=n;i++) { f=u[i]; sub(/.*\//, "", f); print f "\t" m[i] }
  }' "$TSV" > "$LIST"

if [ "${1:-}" = "--report" ]; then
    report
    exit $?
fi

: > "$LOG"
xargs -a "$LIST" -d '\n' -P "$JOBS" -I{} bash "$0" --one {}

report
