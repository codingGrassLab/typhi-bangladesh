#!/usr/bin/env bash
set -u
set -o pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
TREE="$BASE/results/microreact/tree.nwk"
META="$BASE/results/microreact/metadata.csv"
OUT="$BASE/figures"
SUMMARY="$BASE/results/summary/resistance_by_drug.tsv"
LOG="$BASE/work/figure_build.log"
: "${RSCRIPT:=Rscript}"
MIN_N=40
OUTGROUP=ERR1764877

mkdir -p "$OUT" "$(dirname "$SUMMARY")" "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

for f in "$TREE" "$META"; do
    [ -s "$f" ] || exit 1
done
command -v "$RSCRIPT" >/dev/null || { echo "ERROR: Rscript not on PATH; activate the phylo environment" >&2; exit 1; }

"$RSCRIPT" --vanilla - "$TREE" "$META" "$OUT" "$MIN_N" "$OUTGROUP" "$SUMMARY" <<'REOF'
suppressMessages({
    library(ape); library(ggtree); library(ggplot2)
    library(dplyr); library(tidyr); library(patchwork); library(scales)
})

args   <- commandArgs(trailingOnly = TRUE)
tree_f <- args[1]; meta_f <- args[2]; out_d <- args[3]
min_n  <- as.integer(args[4]); outgroup <- args[5]; summary_f <- args[6]

tr <- read.tree(tree_f)
md <- read.csv(meta_f, stringsAsFactors = FALSE, colClasses = "character")
stopifnot(setequal(tr$tip.label, md$id))
stopifnot(outgroup %in% tr$tip.label)

keep <- md %>%
    filter(genotype != "") %>%
    count(genotype) %>%
    filter(n >= min_n) %>%
    arrange(genotype) %>%
    pull(genotype)

md <- md %>% mutate(grp = ifelse(genotype %in% keep, genotype, "Other"),
                    grp = factor(grp, levels = c(keep, "Other")))

fam <- function(g) substr(g, 1, 1)
pal <- character(0)
blues   <- c("#9ecae1", "#4292c6", "#08519c", "#2171b5", "#6baed6")
greens  <- c("#a1d99b", "#41ab5d", "#006d2c", "#238b45", "#74c476")
oranges <- c("#fdae6b", "#e6550d", "#a63603", "#fd8d3c", "#d94801")
bi <- gi <- oi <- 0
for (g in keep) {
    f <- fam(g)
    if (f == "2")      { bi <- bi + 1; pal[g] <- blues[((bi - 1) %% length(blues)) + 1] }
    else if (f == "3") { gi <- gi + 1; pal[g] <- greens[((gi - 1) %% length(greens)) + 1] }
    else if (f == "4") { oi <- oi + 1; pal[g] <- oranges[((oi - 1) %% length(oranges)) + 1] }
    else               { pal[g] <- "#737373" }
}
pal["Other"] <- "#d9d9d9"

base <- theme_classic(base_size = 8) +
    theme(axis.text  = element_text(colour = "black"),
          axis.title = element_text(colour = "black"),
          legend.key.size = unit(3, "mm"),
          legend.title = element_text(face = "plain"),
          plot.tag = element_text(face = "bold", size = 10))

tr_in <- drop.tip(tr, outgroup)
md_in <- md %>% filter(id != outgroup)

pA <- ggtree(tr_in, size = 0.12, colour = "grey30") %<+% md_in +
    geom_tippoint(aes(colour = grp), size = 0.30, stroke = 0) +
    scale_colour_manual(values = pal, name = "Genotype", drop = FALSE) +
    geom_treescale(width = 0.002, fontsize = 2.2, linesize = 0.3, offset = 30) +
    theme_tree() +
    theme(plot.tag = element_text(face = "bold", size = 10),
          legend.position = "none") +
    labs(tag = "A")

byyear <- md %>% filter(year != "") %>%
    mutate(year = as.integer(year)) %>%
    count(year, grp)
pB <- ggplot(byyear, aes(x = year, y = n, fill = grp)) +
    geom_col(width = 0.85, linewidth = 0) +
    scale_fill_manual(values = pal, name = "Genotype", drop = FALSE) +
    scale_x_continuous(breaks = c(seq(1985, 2015, 5), 2019),
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Year of collection", y = "Isolates", tag = "B") +
    guides(fill = guide_legend(ncol = 1)) +
    base +
    theme(legend.position = "right")

drugs <- c("ampicillin", "chloramphenicol", "trimethoprim", "sulfonamides",
           "ciprofloxacin", "azithromycin", "ceftriaxone", "tetracycline",
           "carbapenem")
res <- md %>% select(id, all_of(drugs)) %>%
    pivot_longer(-id, names_to = "drug", values_to = "call") %>%
    filter(call != "") %>%
    group_by(drug) %>%
    summarise(total  = n(),
              strict = sum(call == "R"),
              minor  = sum(call == "r"),
              .groups = "drop") %>%
    mutate(resistant = strict + minor,
           pct = 100 * resistant / total)

write.table(res %>% arrange(desc(resistant)) %>%
                mutate(pct = sprintf("%.1f", pct)),
            file = summary_f, sep = "\t", quote = FALSE,
            row.names = FALSE, fileEncoding = "UTF-8")

res <- res %>% mutate(drug = factor(drug, levels = drug[order(resistant)]))

pC <- ggplot(res, aes(x = resistant, y = drug)) +
    geom_col(width = 0.7, fill = "#525252", linewidth = 0) +
    geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = -0.15, size = 2.4) +
    scale_x_continuous(limits = c(0, max(res$resistant) * 1.30),
                       expand = expansion(mult = c(0, 0)),
                       labels = label_comma()) +
    labs(x = "Isolates with resistance determinants", y = NULL, tag = "C") +
    base

fig <- (pA | (pB / pC)) + plot_layout(widths = c(1, 1.15))

ggsave(file.path(out_d, "figure1_collection_overview.pdf"), fig,
       width = 185, height = 155, units = "mm", device = "pdf")
ggsave(file.path(out_d, "figure1_collection_overview.png"), fig,
       width = 185, height = 155, units = "mm", dpi = 300)
REOF
rc=$?

[ "$rc" -eq 0 ] || exit "$rc"
[ -s "$OUT/figure1_collection_overview.pdf" ] \
    && [ -s "$OUT/figure1_collection_overview.png" ] \
    && [ -s "$SUMMARY" ] || exit 1
