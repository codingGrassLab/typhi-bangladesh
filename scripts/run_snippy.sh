#!/usr/bin/env bash
set -u

BASE="$(cd "$(dirname "$0")/.." && pwd)"
CLEAN="$BASE/fastq_clean"
OUT="$BASE/results/snippy"
WORK="$BASE/work"
PART="$WORK/.snippy_part"
SAMPLES="$BASE/samples.tsv"
REF="$BASE/ref/CT18.gbk"
RUNLOG="$WORK/snippy_run.csv"

MYKROBE_DIR="$BASE/results/mykrobe"

REF_BASES=4809037

: "${SNIPPY:=snippy}"

THREADS="${THREADS:-8}"
JOBS="${JOBS:-1}"
RAM="${RAM:-4}"
MIN_FREE_MB="${MIN_FREE_MB:-5000}"

DELETE_READS=yes

KEEP_FILES="snps.aligned.fa snps.vcf snps.tab snps.txt snps.log"

RUNLOG_HEADER='run,seconds,variant_total,snp,mnp,ins,del,complex,aligned_bases,pct_aligned,het_n,lowcov_N,zerocov_dash,reads_deleted,status,note'

case "${1:-}" in
    --keep-reads) DELETE_READS=no ;;
    "")           ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
esac

mkdir -p "$WORK"
LOCK="$WORK/.snippy_run.lock"
exec 9> "$LOCK"
if ! flock -n 9; then
    echo "ERROR: another run_snippy.sh is already running" >&2
    exit 1
fi

die() { echo "ERROR: $*" >&2; exit 1; }

command -v "$SNIPPY" >/dev/null 2>&1 || die "snippy is not on PATH; activate the bioinformatics environment"
command -v flock  >/dev/null 2>&1 || die "flock is not available"
[ -s "$REF" ]      || die "reference not found: $REF"
[ -s "$SAMPLES" ]  || die "samples.tsv not found: $SAMPLES"

ref_len=$(awk '/^LOCUS/ {print $3; exit}' "$REF")
[ "$ref_len" = "$REF_BASES" ] || \
    die "reference length is $ref_len, expected $REF_BASES. Wrong reference?"

free_mb() { df -Pm "$1" 2>/dev/null | awk 'NR==2 {print $4}'; }

mkdir -p "$OUT" "$PART" "$(dirname "$RUNLOG")"

ALL="$WORK/.snippy_all"
TODO="$WORK/.snippy_todo"
LOST="$WORK/.snippy_lost"
NEVER="$WORK/.snippy_never"
STOPFILE="$WORK/.snippy_stop"
FAILED_LOGS="$WORK/snippy_failed"

build_lists() {
    awk -F'\t' '
        NR==1 { for (i=1;i<=NF;i++) h[$i]=i; next }
        $(h["keep"])=="yes" { print $(h["run_accession"]) }' "$SAMPLES" \
        | sort > "$ALL"

    : > "$TODO"
    : > "$LOST"
    : > "$NEVER"
    local run
    while read -r run; do
        [ -n "$run" ] || continue
        if [ -d "$OUT/$run" ]; then
            continue
        elif [ -s "$CLEAN/${run}_1.fastq.gz" ] && [ -s "$CLEAN/${run}_2.fastq.gz" ]; then
            printf '%s\n' "$run" >> "$TODO"
        elif [ -e "$CLEAN/${run}_1.fastq.gz" ] || [ -e "$CLEAN/${run}_2.fastq.gz" ]; then
            printf '%s\tone read file only\n' "$run" >> "$LOST"
        elif [ ! -e "$MYKROBE_DIR/$run.json" ]; then
            printf '%s\n' "$run" >> "$NEVER"
        else
            printf '%s\treads gone, no snippy output\n' "$run" >> "$LOST"
        fi
    done < "$ALL"
}

clear_stale_parts() {
    local d
    for d in "$PART"/* "$PART"/.[!.]*; do
        [ -e "$d" ] || continue
        rm -rf "${d:?}"
    done
    return 0
}

csv_append() {
    flock 8
    printf '%s\n' "$1" >> "$RUNLOG"
} 8>>"$RUNLOG.lock"

scan_aligned() {
    awk '
        /^>/ { next }
        {
            line = $0
            total += length(line)
            t = line; acgt += gsub(/[ACGTacgt]/, "", t)
            t = line; het  += gsub(/n/, "", t)
            t = line; lowc += gsub(/N/, "", t)
            t = line; zero += gsub(/-/, "", t)
        }
        END { printf "%d %d %d %d %d\n", total+0, acgt+0, het+0, lowc+0, zero+0 }
    ' "$1"
}

save_failure_log() {
    local run="$1" src="$2"
    if [ -s "$src" ]; then
        mkdir -p "$FAILED_LOGS"
        mv -f "$src" "$FAILED_LOGS/$run.log" 2>/dev/null || rm -f "$src"
    else
        rm -f "$src"
    fi
    return 0
}

run_one() {
    local run="$1" idx="$2" n_todo="$3"
    local r1="$CLEAN/${run}_1.fastq.gz"
    local r2="$CLEAN/${run}_2.fastq.gz"
    local part="$PART/$run"
    local staged="$PART/$run.keep"
    local started elapsed

    local free; free=$(free_mb "$OUT")
    if [ -n "$free" ] && [ "$free" -lt "$MIN_FREE_MB" ]; then
        printf '[%5d/%-5d] %-14s STOPPING: only %s MB free, need %s MB\n' \
               "$idx" "$n_todo" "$run" "$free" "$MIN_FREE_MB" >&2
        : > "$STOPFILE"
        return 9
    fi

    rm -rf "${part:?}" "${staged:?}"
    started=$(date +%s)

    if ! "$SNIPPY" --cpus "$THREADS" --ram "$RAM" --outdir "$part" \
                --ref "$REF" --R1 "$r1" --R2 "$r2" >"$part.stdout" 2>&1
    then
        elapsed=$(( $(date +%s) - started ))
        printf '[%5d/%-5d] %-14s FAILED after %ss, reads kept\n' \
               "$idx" "$n_todo" "$run" "$elapsed" >&2
        tail -3 "$part.stdout" 2>/dev/null | sed 's/^/           /' >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,snippy exited non-zero"
        rm -rf "${part:?}"
        save_failure_log "$run" "$part.stdout"
        return 1
    fi
    elapsed=$(( $(date +%s) - started ))

    local f missing=
    for f in $KEEP_FILES; do
        [ -s "$part/$f" ] || missing="$missing $f"
    done
    if [ -n "$missing" ]; then
        printf '[%5d/%-5d] %-14s missing output:%s -- reads kept\n' \
               "$idx" "$n_todo" "$run" "$missing" >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,missing:${missing# }"
        rm -rf "${part:?}"; save_failure_log "$run" "$part.stdout"
        return 1
    fi

    if ! grep -q '^VariantTotal' "$part/snps.txt"; then
        printf '[%5d/%-5d] %-14s snps.txt has no VariantTotal -- reads kept\n' \
               "$idx" "$n_todo" "$run" >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,snps.txt incomplete"
        rm -rf "${part:?}"; save_failure_log "$run" "$part.stdout"
        return 1
    fi

    local total=0 acgt=0 het=0 lowc=0 zero=0
    read -r total acgt het lowc zero < <(scan_aligned "$part/snps.aligned.fa") || true
    if [ "${total:-0}" != "$REF_BASES" ]; then
        printf '[%5d/%-5d] %-14s aligned.fa is %s bases, expected %s -- reads kept\n' \
               "$idx" "$n_todo" "$run" "$total" "$REF_BASES" >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,aligned.fa is $total bases not $REF_BASES"
        rm -rf "${part:?}"; save_failure_log "$run" "$part.stdout"
        return 1
    fi

    local vcf_sample
    vcf_sample=$(awk '/^#CHROM/ {print $NF; exit}' "$part/snps.vcf")
    if [ "$vcf_sample" != "$run" ]; then
        printf '[%5d/%-5d] %-14s VCF names %s -- reads kept\n' \
               "$idx" "$n_todo" "$run" "${vcf_sample:-nothing}" >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,vcf sample is ${vcf_sample:-empty}"
        rm -rf "${part:?}"; save_failure_log "$run" "$part.stdout"
        return 1
    fi

    local vt snp mnp ins del cpx
    vt=$( awk '$1=="VariantTotal"   {print $2}' "$part/snps.txt")
    snp=$(awk '$1=="Variant-SNP"    {print $2}' "$part/snps.txt")
    mnp=$(awk '$1=="Variant-MNP"    {print $2}' "$part/snps.txt")
    ins=$(awk '$1=="Variant-INS"    {print $2}' "$part/snps.txt")
    del=$(awk '$1=="Variant-DEL"    {print $2}' "$part/snps.txt")
    cpx=$(awk '$1=="Variant-COMPLEX"{print $2}' "$part/snps.txt")
    local pct; pct=$(awk -v a="$acgt" -v t="$total" 'BEGIN{printf "%.4f", t?100*a/t:0}')

    mkdir -p "$staged"
    for f in $KEEP_FILES; do
        mv -f "$part/$f" "$staged/$f" || {
            printf '[%5d/%-5d] %-14s could not stage %s -- reads kept\n' \
                   "$idx" "$n_todo" "$run" "$f" >&2
            csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,could not stage $f"
            rm -rf "${part:?}" "${staged:?}"; save_failure_log "$run" "$part.stdout"
            return 1
        }
    done

    if ! mv -T "$staged" "$OUT/$run" 2>/dev/null; then
        printf '[%5d/%-5d] %-14s could not publish its output -- reads kept\n' \
               "$idx" "$n_todo" "$run" >&2
        csv_append "$run,$elapsed,,,,,,,,,,,,no,failed,could not rename into results"
        rm -rf "${part:?}" "${staged:?}"; save_failure_log "$run" "$part.stdout"
        return 1
    fi

    rm -rf "${part:?}"
    rm -f "$part.stdout"

    local deleted=no
    if [ "$DELETE_READS" = yes ]; then
        rm -f "${r1:?}" "${r2:?}" && deleted=yes
    fi

    csv_append "$run,$elapsed,$vt,$snp,$mnp,$ins,$del,$cpx,$acgt,$pct,$het,$lowc,$zero,$deleted,ok,"
    return 0
}

clear_stale_parts
build_lists

n_todo=$(wc -l < "$TODO")
n_lost=$(wc -l < "$LOST")

if [ "$n_lost" -gt 0 ]; then
    echo "WARNING: $n_lost samples are unrecoverable:" >&2
    sed 's/^/  /' "$LOST" >&2
fi

if [ "$JOBS" -gt 1 ] && [ $(( JOBS * RAM )) -gt 8 ]; then
    printf 'WARNING: %s jobs x %s GB exceeds the memory WSL is given.\n' "$JOBS" "$RAM" >&2
fi

if [ "$n_todo" -eq 0 ]; then
    exit 0
fi

[ -s "$RUNLOG" ] || printf '%s\n' "$RUNLOG_HEADER" > "$RUNLOG"
before=$(wc -l < "$RUNLOG")

idx=0
stop=no
rm -f "$STOPFILE"

while read -r run; do
    [ -n "$run" ] || continue
    if [ "$stop" = yes ] || [ -e "$STOPFILE" ]; then stop=yes; break; fi
    idx=$((idx+1))

    if [ "$JOBS" -le 1 ]; then
        run_one "$run" "$idx" "$n_todo"
        [ $? -eq 9 ] && stop=yes
    else
        while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
        run_one "$run" "$idx" "$n_todo" &
    fi
done < "$TODO"

wait

if [ "$stop" = yes ]; then
    exit 1
fi

bad_rows=$(tail -n +$((before + 1)) "$RUNLOG" | awk -F',' '$15!="ok"' | wc -l)
[ "$bad_rows" -gt 0 ] && exit 1
exit 0
