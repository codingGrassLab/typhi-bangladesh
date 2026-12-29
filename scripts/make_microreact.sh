#!/usr/bin/env bash
set -u
set -o pipefail

BASE="$(cd "$(dirname "$0")/.." && pwd)"
[ "$#" -eq 0 ] || { echo "unexpected argument: $1" >&2; exit 2; }
TREE="$BASE/results/iqtree/out.treefile"
SAMPLES="$BASE/samples.tsv"
MYKROBE="$BASE/results/mykrobe/mykrobe_summary.csv"
BAPS="$BASE/results/fastbaps/fastbaps_clusters.csv"
OUT="$BASE/results/microreact"
LOG="$BASE/work/microreact_build.log"
: "${RSCRIPT:=Rscript}"
: "${PYTHON:=python3}"
OUTGROUP=ERR1764877

mkdir -p "$OUT" "$(dirname "$LOG")"
exec > >(tee -a "$LOG") 2>&1

for f in "$TREE" "$SAMPLES" "$MYKROBE" "$BAPS"; do
    [ -s "$f" ] || exit 1
done
command -v "$RSCRIPT" >/dev/null || { echo "ERROR: Rscript not on PATH; activate the phylo environment" >&2; exit 1; }
command -v "$PYTHON" >/dev/null  || { echo "ERROR: python3 not on PATH" >&2; exit 1; }

"$RSCRIPT" --vanilla - "$TREE" "$OUT/tree.nwk" "$OUTGROUP" <<'REOF'
suppressMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
tr <- read.tree(args[1])
og <- args[3]
if (!(og %in% tr$tip.label)) stop("outgroup not in the tree: ", og)
tr <- root(tr, outgroup = og, resolve.root = TRUE)
if (!is.rooted(tr)) stop("rooting failed")
write.tree(tr, args[2])
REOF
rc=$?
[ "$rc" -eq 0 ] || exit "$rc"

"$PYTHON" - "$OUT/tree.nwk" "$SAMPLES" "$MYKROBE" "$BAPS" "$OUT/metadata.csv" <<'PYEOF'
import csv, re, sys

tree_file, samples_file, mykrobe_file, baps_file, out_file = sys.argv[1:6]

with open(tree_file, encoding="utf-8") as f:
    text = f.read().strip()
tips, i, n = [], 0, len(text)
while i < n:
    c = text[i]
    if c in '(,':
        i += 1
        continue
    if c == ')':
        i += 1
        m = re.match(r'[^,()]*', text[i:])
        i += len(m.group(0))
        continue
    m = re.match(r'([A-Za-z0-9_.\-]+)', text[i:])
    if m:
        tips.append(m.group(1))
        i += len(m.group(0))
        m2 = re.match(r':[0-9.eE+\-]+', text[i:])
        if m2:
            i += len(m2.group(0))
    else:
        i += 1

samples = {}
with open(samples_file, newline='', encoding='utf-8') as f:
    for row in csv.DictReader(f, delimiter='\t'):
        if row.get("keep") == "yes":
            samples[row["run_accession"]] = row

myk = {}
with open(mykrobe_file, newline='', encoding='utf-8') as f:
    for row in csv.DictReader(f):
        myk[row["run_accession"]] = row

baps = {}
with open(baps_file, newline='', encoding='utf-8') as f:
    for row in csv.DictReader(f):
        baps[row["sample"]] = row["cluster"]

absent_s = [t for t in tips if t != "Reference" and t not in samples]
absent_m = [t for t in tips if t != "Reference" and t not in myk]
if absent_s or absent_m:
    sys.exit("%d tips have no samples.tsv row (%s), %d have no Mykrobe row (%s)"
             % (len(absent_s), ", ".join(absent_s[:3]) or "-",
                len(absent_m), ", ".join(absent_m[:3]) or "-"))

CENTROID = {
    "Bangladesh":     (23.6850,  90.3563),
    "United Kingdom": (55.3781,  -3.4360),
    "USA":            (37.0902, -95.7129),
    "Australia":      (-25.2744, 133.7751),
    "Singapore":      (1.3521,   103.8198),
    "France":         (46.2276,   2.2137),
}

def clean(v):
    v = (v or "").strip()
    return "" if v.lower() in ("", "na", "n/a", "none", "missing", "not provided") else v

def date_parts(s):
    s = clean(s)
    m = re.match(r'^(\d{4})(?:-(\d{2}))?(?:-(\d{2}))?$', s)
    if not m:
        return "", "", ""
    return m.group(1) or "", m.group(2) or "", m.group(3) or ""

DRUGS = ["ampicillin", "chloramphenicol", "trimethoprim", "sulfonamides",
         "ciprofloxacin", "azithromycin", "ceftriaxone", "tetracycline",
         "carbapenem"]

header = (["id", "year", "month", "day",
           "genotype", "primary_lineage", "gtgc_genotype", "genotype_agreement",
           "fastbaps_cluster",
           "country_origin", "country_diagnosed", "travel_associated",
           "latitude", "longitude",
           "n_resistant", "n_resistant_minor", "resistant_to"]
          + DRUGS
          + ["n_plasmids", "study_accession", "instrument_model",
             "est_coverage", "role"])

rows = []
for tip in tips:
    s = samples.get(tip, {})
    m = myk.get(tip, {})

    if tip == "Reference":
        rows.append({"id": "Reference", "genotype": "3.2.1",
                     "primary_lineage": "3", "role": "reference genome CT18",
                     "fastbaps_cluster": baps.get(tip, "")})
        continue

    gt = clean(m.get("genotype"))
    y, mo, d = date_parts(s.get("collection_date"))
    if not y:
        y = clean(s.get("year"))

    diagnosed = clean(s.get("country_diagnosed"))
    lat, lon = CENTROID.get(diagnosed, ("", ""))

    r = {
        "id": tip,
        "year": y, "month": mo, "day": d,
        "genotype": gt,
        "primary_lineage": gt.split('.')[0] if gt else "",
        "gtgc_genotype": clean(m.get("gtgc_genotype")) or clean(s.get("gtgc_genotype")),
        "genotype_agreement": clean(m.get("agreement")),
        "fastbaps_cluster": baps.get(tip, ""),
        "country_origin": clean(s.get("country_origin")),
        "country_diagnosed": diagnosed,
        "travel_associated": clean(s.get("travel_associated")),
        "latitude": lat, "longitude": lon,
        "n_resistant": clean(m.get("n_resistant")),
        "n_resistant_minor": clean(m.get("n_resistant_minor")),
        "resistant_to": clean(m.get("resistant_to")),
        "n_plasmids": clean(m.get("n_plasmids")),
        "study_accession": clean(s.get("study_accession")),
        "instrument_model": clean(s.get("instrument_model")),
        "est_coverage": clean(s.get("est_coverage")),
        "role": "isolate",
    }
    for drug in DRUGS:
        r[drug] = clean(m.get(drug))
    rows.append(r)

with open(out_file, "w", newline='', encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=header)
    w.writeheader()
    for r in rows:
        w.writerow({k: r.get(k, "") for k in header})
PYEOF
rc=$?

[ "$rc" -eq 0 ] || exit "$rc"
[ -s "$OUT/tree.nwk" ] && [ -s "$OUT/metadata.csv" ] || exit 1
