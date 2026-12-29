#!/usr/bin/env bash

set -uo pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
ALN="$BASE/results/core/clean.full.aln"
OUT="$BASE/results/gubbins"
LOG="$BASE/work/gubbins_run.log"
RUN="$HOME/gubbins_run"
THREADS="${THREADS:-8}"

: "${GUBBINS:=run_gubbins.py}"

last_tree() {
    ls -1t "$RUN"/*/*iteration_*.tre 2>/dev/null | grep -v '\.rooted$' | head -1
}

[ -s "$ALN" ] || { echo "ERROR: missing $ALN" >&2; exit 1; }
command -v "$GUBBINS" >/dev/null || { echo "ERROR: run_gubbins.py not on PATH; activate the phylo environment" >&2; exit 1; }
if pgrep -f 'run_gubbins.py' > /dev/null; then
    echo "ERROR: a Gubbins run is already in progress" >&2
    exit 1
fi

mkdir -p "$RUN" "$OUT" "$(dirname "$LOG")"

exec > >(tee -a "$LOG") 2>&1

resume=$(last_tree)
need=$(( $(stat -c%s "$ALN") / 1048576 + 4096 ))
free_ext4=$(df -Pm "$RUN" | awk 'NR==2 {print $4}')

[ "$free_ext4" -gt "$need" ] || { echo "ERROR: not enough room in ext4" >&2; exit 1; }

if [ ! -s "$RUN/in.aln" ] || [ "$(stat -c%s "$RUN/in.aln")" != "$(stat -c%s "$ALN")" ]; then
    cp "$ALN" "$RUN/in.aln" || { echo "ERROR: copy failed" >&2; exit 1; }
fi

cd "$RUN" || exit 1
"$GUBBINS" --threads "$THREADS" --prefix out --no-cleanup \
    ${resume:+--resume "$resume"} in.aln
rc=$?

[ "$rc" -eq 0 ] || exit 1

cp "$RUN"/out.* "$OUT/" || { echo "ERROR: could not copy the results back" >&2; exit 1; }
