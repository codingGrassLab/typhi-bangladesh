#!/usr/bin/env bash
set -uo pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
CLEAN="$BASE/fastq_clean"
OUT="$BASE/results/mykrobe"
WORK="$BASE/work"
SAMPLES="$BASE/samples.tsv"

: "${MYKROBE:=mykrobe}"
: "${PYTHON:=python3}"

SPECIES=typhi
THREADS="${THREADS:-8}"
JOBS="${JOBS:-1}"

for p in "$CLEAN" "$SAMPLES"; do
    [ -e "$p" ] || { echo "ERROR: missing $p" >&2; exit 1; }
done
command -v "$MYKROBE" >/dev/null || { echo "ERROR: mykrobe not on PATH; activate the mykrobe environment" >&2; exit 1; }
command -v "$PYTHON" >/dev/null  || { echo "ERROR: python3 not on PATH" >&2; exit 1; }

PANEL=$("$MYKROBE" panels describe 2>/dev/null \
        | awk -v s="$SPECIES" '$1==s && $2!="Species" {print $3; exit}')
[ -n "$PANEL" ] && [ "$PANEL" != None ] || {
    echo "ERROR: no $SPECIES panel installed." >&2
    echo "  run: mykrobe panels update_metadata && mykrobe panels update_species all" >&2
    exit 1
}

cores=$(nproc 2>/dev/null || echo 0)
if [ "$cores" -gt 0 ] && [ $(( JOBS * THREADS )) -gt "$cores" ]; then
    printf 'NOTE: %s jobs x %s threads = %s, more than the %s cores available.\n' \
           "$JOBS" "$THREADS" "$(( JOBS * THREADS ))" "$cores" >&2
fi

RUNLOG="$WORK/mykrobe_run.csv"
mkdir -p "$OUT" "$WORK"
RUNLOG_HEADER='run,genotype,n_genotypes,gtgc_genotype,agreement,good_nodes,tree_depth,species_probe,species_cov,species_depth,resistant_to,plasmids,seconds,status'
BLANKS=',,,,,,,,,'

READER="$WORK/.mykrobe_read_json.py"
cat > "$READER" <<'PYEOF'
import json, sys

path, want = sys.argv[1], sys.argv[2]
with open(path, encoding="utf-8") as fh:
    doc = json.load(fh)
if want not in doc:
    sys.exit(f"sample {want} not in {path}; found {list(doc)}")
s = doc[want]

phylo = s.get("phylogenetics", {})
lineage = phylo.get("lineage", {})

genotypes = [g for g in (lineage.get("lineage") or []) if g]
summary = lineage.get("calls_summary") or {}
good = [str(summary.get(g, {}).get("good_nodes", "")) for g in genotypes]
depth = [str(summary.get(g, {}).get("tree_depth", "")) for g in genotypes]

sp_name = sp_cov = sp_depth = ""
for name, info in (phylo.get("species") or {}).items():
    sp_name = name
    if isinstance(info, dict):
        sp_cov = info.get("percent_coverage", "")
        sp_depth = info.get("median_depth", "")
    break

PLASMID_PREFIX = ("Inc",)
PLASMID_EXACT = {"p0111", "pST", "z66"}
resistant, plasmids = [], []
for key, call in (s.get("susceptibility") or {}).items():
    if call.get("predict") == "S":
        continue
    if key.startswith(PLASMID_PREFIX) or key in PLASMID_EXACT:
        plasmids.append(key)
    else:
        resistant.append(key)

print("\t".join(str(x) for x in (
    "|".join(genotypes), len(genotypes),
    "|".join(good), "|".join(depth),
    sp_name, sp_cov, sp_depth,
    " ".join(sorted(resistant)) or "-",
    " ".join(sorted(plasmids)) or "-")))
PYEOF

agreement() {
    local ours="$1" theirs="$2" best=different g
    [ -n "$ours" ]   || { echo no_call; return; }
    [ -n "$theirs" ] || { echo no_published_call; return; }

    local -a list
    IFS='|' read -r -a list <<< "$ours"
    for g in "${list[@]}"; do
        if   [ "$g" = "$theirs" ];                   then best=same; break
        elif [ "${g#"$theirs".}" != "$g" ];          then best=deeper
        elif [ "${theirs#"$g".}" != "$theirs" ] && [ "$best" = different ]; then best=shallower
        fi
    done

    if [ "${#list[@]}" -gt 1 ]; then echo "mixed_$best"; else echo "$best"; fi
}

ALL="$WORK/.mykrobe_all"
awk -F'\t' '
  NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
  $(h["keep"])=="yes" { printf "%s\t%s\n", $(h["run_accession"]), $(h["gtgc_genotype"]) }
' "$SAMPLES" | sort > "$ALL"

TODO="$WORK/.mykrobe_todo"
: > "$TODO"
n_todo=0
while IFS=$'\t' read -r run gtgc; do
    if [ -s "$OUT/${run}.json" ]; then
        continue
    fi
    if [ ! -s "$CLEAN/${run}_1.fastq.gz" ] || [ ! -s "$CLEAN/${run}_2.fastq.gz" ]; then
        continue
    fi
    printf '%s\t%s\n' "$run" "$gtgc" >> "$TODO"
    n_todo=$((n_todo+1))
done < "$ALL"

if [ "$n_todo" -eq 0 ]; then exit 0; fi

LOCK="$WORK/.mykrobe_run.lock"
exec 9> "$LOCK"
if ! flock -n 9; then
    echo "ERROR: another run_mykrobe.sh is already running" >&2
    exit 1
fi

[ -f "$RUNLOG" ] || echo "$RUNLOG_HEADER" > "$RUNLOG"
before=$(wc -l < "$RUNLOG")

cd "$WORK" || exit 1
SKELETON="$PWD/mykrobe/data/skeletons/${SPECIES}-${SPECIES}-${SPECIES}-${SPECIES}_21.ctx"

process_one() {
    local run="$1" gtgc="$2" idx="$3" src="$4"
    local json="$OUT/${run}.json" log="$OUT/${run}.log"
    local json_part="${json}.part" log_part="${log}.part"
    rm -f "${json_part:?}" "${log_part:?}"

    local t0 secs
    t0=$(date +%s)
    if ! "$MYKROBE" predict \
            -S "$SPECIES" \
            -s "$run" \
            -i "$src/${run}_1.fastq.gz" "$src/${run}_2.fastq.gz" \
            -O json \
            -o "$json_part" \
            -t "$THREADS" \
            > /dev/null 2> "$log_part"; then
        secs=$(( $(date +%s) - t0 ))
        printf '%s,,,%s%s%s,mykrobe_failed\n' "$run" "$gtgc" "$BLANKS" "$secs" >> "$RUNLOG"
        printf '[%5d/%-5d] %-14s MYKROBE FAILED -- see %s\n' \
               "$idx" "$n_todo" "$run" "$log_part" >&2
        tail -3 "$log_part" >&2
        return 1
    fi
    secs=$(( $(date +%s) - t0 ))

    if [ ! -s "$json_part" ]; then
        printf '%s,,,%s%s%s,empty_json\n' "$run" "$gtgc" "$BLANKS" "$secs" >> "$RUNLOG"
        printf '[%5d/%-5d] %-14s VERIFY FAILED: empty JSON\n' "$idx" "$n_todo" "$run" >&2
        return 1
    fi

    local fields err
    if ! fields=$("$PYTHON" "$READER" "$json_part" "$run" 2>&1); then
        err=$(printf '%s' "$fields" | tail -1 | tr ',"' '  ')
        printf '%s,,,%s%s%s,bad_json\n' "$run" "$gtgc" "$BLANKS" "$secs" >> "$RUNLOG"
        printf '[%5d/%-5d] %-14s VERIFY FAILED: %s\n' "$idx" "$n_todo" "$run" "$err" >&2
        return 1
    fi

    local genotypes n_geno good depth sp_name sp_cov sp_depth resistant plasmids
    IFS=$'\t' read -r genotypes n_geno good depth sp_name sp_cov sp_depth \
                     resistant plasmids <<< "$fields"

    if ! mv -f "$json_part" "$json" 2>/dev/null; then
        printf '[%5d/%-5d] %-14s could not rename its output; skipped\n' \
               "$idx" "$n_todo" "$run" >&2
        return 1
    fi
    mv -f "$log_part" "$log" 2>/dev/null || true

    local agree
    agree=$(agreement "$genotypes" "$gtgc")

    printf '%s,"%s",%s,%s,%s,"%s","%s",%s,%s,%s,"%s","%s",%s,ok\n' \
        "$run" "$genotypes" "$n_geno" "$gtgc" "$agree" "$good" "$depth" \
        "$sp_name" "$sp_cov" "$sp_depth" "$resistant" "$plasmids" "$secs" >> "$RUNLOG"
}

run_list() {
    local src="$1" list="$2" run gtgc
    while IFS=$'\t' read -r run gtgc; do
        i=$((i+1))
        [ -n "$run" ] || { echo "ERROR: empty run accession" >&2; exit 1; }
        if [ ! -s "$SKELETON" ] || [ "$JOBS" -le 1 ]; then
            process_one "$run" "$gtgc" "$i" "$src" || true
        else
            while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n 2>/dev/null || break; done
            process_one "$run" "$gtgc" "$i" "$src" &
        fi
    done < "$list"
    wait
}

i=0
run_list "$CLEAN" "$TODO"

bad_rows=$(tail -n +$((before + 1)) "$RUNLOG" | awk -F',' '$NF!="ok"' | wc -l)
[ "$bad_rows" -gt 0 ] && exit 1
exit 0
