#!/usr/bin/env bash
set -u

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
ALN="$BASE/results/gubbins/out.filtered_polymorphic_sites.fasta"
OUT="$BASE/results/iqtree"
LOG="$BASE/work/iqtree_run.log"
: "${IQTREE:=iqtree}"
RUN="$HOME/iqtree_run"
THREADS=8
MODEL=GTR+F+ASC+G4
BOOT=1000
SEED=1234

[ -s "$ALN" ] || { echo "alignment not found: $ALN" >&2; exit 1; }
command -v "$IQTREE" >/dev/null || { echo "iqtree not on PATH; activate the phylo environment" >&2; exit 1; }
mkdir -p "$RUN" "$OUT" "$(dirname "$LOG")" || exit 1

exec > >(tee -a "$LOG") 2>&1

cp -f "$ALN" "$RUN/in.fasta" || exit 1
cd "$RUN" || exit 1

"$IQTREE" -s in.fasta -m "$MODEL" -B "$BOOT" \
    -T "$THREADS" --seed "$SEED" --prefix out
rc=$?

[ "$rc" -eq 0 ] && [ -s out.treefile ] || exit 1

cp -f out.treefile out.contree out.iqtree out.log out.mldist "$OUT"/ 2>/dev/null
