#!/usr/bin/env bash
set -u
set -o pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
ALN="$BASE/results/gubbins/out.filtered_polymorphic_sites.fasta"
OUT="$BASE/results/fastbaps"
LOG="$BASE/work/fastbaps_run.log"
: "${RSCRIPT:=Rscript}"
PRIOR=optimise.symmetric
SEED=1234

mkdir -p "$OUT" "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

[ -s "$ALN" ] || exit 1
command -v "$RSCRIPT" >/dev/null || { echo "ERROR: Rscript not on PATH; activate the fastbaps environment" >&2; exit 1; }

"$RSCRIPT" --vanilla - "$ALN" "$OUT" "$PRIOR" "$SEED" <<'REOF'
suppressMessages({
    library(fastbaps)
    library(ape)
})

args  <- commandArgs(trailingOnly = TRUE)
aln   <- args[1]
out   <- args[2]
prior <- args[3]
seed  <- as.integer(args[4])
set.seed(seed)

sparse.data <- import_fasta_sparse_nt(aln)
sparse.data <- optimise_prior(sparse.data, type = prior)
baps.hc     <- fast_baps(sparse.data)
clusters    <- best_baps_partition(sparse.data, baps.hc)

df <- data.frame(sample  = names(clusters),
                 cluster = as.integer(clusters),
                 stringsAsFactors = FALSE)
df <- df[order(df$cluster, df$sample), ]

write.csv(df, file.path(out, "fastbaps_clusters.csv"),
          row.names = FALSE, quote = FALSE)

tab <- sort(table(df$cluster), decreasing = TRUE)
con <- file(file.path(out, "fastbaps_summary.txt"), "w")
writeLines(c("fastBAPS population clusters",
             paste0("samples : ", nrow(df)),
             paste0("clusters: ", length(tab)),
             paste0("prior   : ", prior),
             paste0("seed    : ", seed),
             "",
             sprintf("%-10s %8s", "cluster", "samples")), con)
for (k in names(tab)) writeLines(sprintf("%-10s %8d", k, tab[[k]]), con)
close(con)
REOF

rc=$?
[ "$rc" -eq 0 ] || exit "$rc"
[ -s "$OUT/fastbaps_clusters.csv" ] || exit 1
