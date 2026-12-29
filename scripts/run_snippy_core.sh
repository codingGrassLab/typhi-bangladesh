#!/usr/bin/env bash
set -u
set -o pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
SNIPPY_DIR="$BASE/results/snippy"
REF="$BASE/ref/CT18.gbk"
OUT="$BASE/results/core"
LOG="$BASE/work/snippy_core.log"
: "${SNIPPY_CORE:=snippy-core}"
: "${SNIPPY_CLEAN:=snippy-clean_full_aln}"
REF_BASES=4809037

[ -s "$REF" ] || { echo "ERROR: reference not found: $REF" >&2; exit 1; }
[ -d "$SNIPPY_DIR" ] || { echo "ERROR: missing $SNIPPY_DIR" >&2; exit 1; }
command -v "$SNIPPY_CORE" >/dev/null \
    || { echo "ERROR: snippy-core not on PATH; activate the bioinformatics environment" >&2; exit 1; }
command -v "$SNIPPY_CLEAN" >/dev/null \
    || { echo "ERROR: snippy-clean_full_aln not on PATH" >&2; exit 1; }

n_samples=$(find "$SNIPPY_DIR" -mindepth 1 -maxdepth 1 -type d | wc -l)
[ "$n_samples" -gt 0 ] \
    || { echo "ERROR: no per-sample output in $SNIPPY_DIR" >&2; exit 1; }

ref_len=$(awk '/^LOCUS/ {print $3; exit}' "$REF")
[ "$ref_len" = "$REF_BASES" ] \
    || { echo "ERROR: reference length is $ref_len, expected $REF_BASES" >&2; exit 1; }

mkdir -p "$OUT" "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1
cd "$OUT" || exit 1

"$SNIPPY_CORE" --ref "$REF" "$SNIPPY_DIR"/*/
rc=$?
[ "$rc" -eq 0 ] || exit "$rc"
[ -s core.full.aln ] || exit 1

"$SNIPPY_CLEAN" core.full.aln > clean.full.aln
rc=$?
[ "$rc" -eq 0 ] || exit "$rc"

aln_taxa=$(grep -c '^>' core.full.aln)
aln_len=$(awk '/^>/ {if (seen) exit; seen = 1; next} {s += length($0)} END {print s + 0}' core.full.aln)
core_taxa=$(grep -c '^>' core.aln)

[ "$aln_taxa" -eq $((n_samples + 1)) ] \
    || { echo "ERROR: core.full.aln holds $aln_taxa taxa, expected $((n_samples + 1))" >&2; exit 1; }
[ "$aln_len" -eq "$REF_BASES" ] \
    || { echo "ERROR: core.full.aln is $aln_len columns, expected $REF_BASES" >&2; exit 1; }
[ "$core_taxa" -eq "$aln_taxa" ] \
    || { echo "ERROR: core.aln holds $core_taxa taxa, core.full.aln $aln_taxa" >&2; exit 1; }
[ -s clean.full.aln ] && [ -s core.tab ] && [ -s core.txt ] || exit 1
