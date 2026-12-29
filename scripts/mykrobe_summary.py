#!/usr/bin/env python3
import csv
import glob
import json
import os
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
JSON_DIR = os.path.join(BASE, "results", "mykrobe")
SAMPLES = os.path.join(BASE, "samples.tsv")
OUT = os.path.join(JSON_DIR, "mykrobe_summary.csv")

DRUGS = [
    "ampicillin",
    "azithromycin",
    "carbapenem",
    "ceftriaxone",
    "chloramphenicol",
    "ciprofloxacin",
    "sulfonamides",
    "tetracycline",
    "trimethoprim",
]

RESISTANT = "R"
MINOR = "r"
NO_CALL = "N"

def read_json(path):
    with open(path, encoding="utf-8") as fh:
        doc = json.load(fh)

    if len(doc) != 1:
        raise ValueError(f"{os.path.basename(path)}: expected one sample, "
                         f"found {len(doc)}")
    name, body = next(iter(doc.items()))

    r = {"run_accession": name}

    phylo = body.get("phylogenetics") or {}
    lineage = phylo.get("lineage") or {}
    genotypes = [g for g in (lineage.get("lineage") or []) if g]
    summary = lineage.get("calls_summary") or {}

    r["genotypes"] = genotypes
    r["n_genotypes"] = len(genotypes)
    r["good_nodes"] = [summary.get(g, {}).get("good_nodes", "") for g in genotypes]
    r["tree_depth"] = [summary.get(g, {}).get("tree_depth", "") for g in genotypes]

    def one(block):
        if not block:
            return "", "", ""
        n, v = next(iter(block.items()))
        return n, v.get("percent_coverage", ""), v.get("median_depth", "")

    r["species"], r["species_coverage"], r["species_depth"] = one(phylo.get("species"))
    r["phylo_group"], r["phylo_group_coverage"], r["phylo_group_depth"] =\
        one(phylo.get("phylo_group"))

    sus = body.get("susceptibility") or {}
    r["drug"] = {}
    r["resistant_to"] = []
    r["resistance_genes"] = []
    r["plasmids"] = []
    r["minor"] = []
    r["minor_drugs"] = []
    r["uncalled"] = []

    for entry, call in sorted(sus.items()):
        predicted = (call or {}).get("predict", "")

        if predicted == MINOR:
            r["minor"].append(entry)
        elif predicted == NO_CALL:
            r["uncalled"].append(entry)

        if entry in DRUGS:
            r["drug"][entry] = predicted
            if predicted == MINOR:
                r["minor_drugs"].append(entry)
            if predicted == RESISTANT:
                r["resistant_to"].append(entry)
                for gene in sorted((call.get("called_by") or {})):
                    if gene not in r["resistance_genes"]:
                        r["resistance_genes"].append(gene)
        elif entry.startswith("Inc") or entry in ("p0111", "pST", "z66"):
            if predicted == RESISTANT:
                r["plasmids"].append(entry)

    for drug in DRUGS:
        r["drug"].setdefault(drug, "")

    version = body.get("version") or {}
    r["mykrobe_version"] = version.get("mykrobe-predictor", "")
    r["panel_version"] = version.get("panel", "")
    r["kmer"] = body.get("kmer", "")
    return r

def read_published(path):
    published = {}
    with open(path, encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            published[row["run_accession"]] = (
                row.get("gtgc_genotype", "").strip(),
                row.get("gtgc_confidence", "").strip(),
            )
    return published

RANK = {"different": 0, "shallower": 1, "deeper": 2, "same": 3}

def agreement(ours, theirs):
    if not ours:
        return "no_call"
    if not theirs:
        return "no_published_call"

    best = "different"
    for g in ours:
        if g == theirs:
            verdict = "same"
        elif g.startswith(theirs + "."):
            verdict = "deeper"
        elif theirs.startswith(g + "."):
            verdict = "shallower"
        else:
            verdict = "different"
        if RANK[verdict] > RANK[best]:
            best = verdict

    return ("mixed_" + best) if len(ours) > 1 else best

def verdict(r):
    if r["n_genotypes"] == 0:
        return "no genotype called"
    if r["agreement"] in ("different", "mixed_different"):
        return f"genotype conflicts with the published call ({r['gtgc_genotype']})"
    return ""

def main():
    paths = sorted(glob.glob(os.path.join(JSON_DIR, "*.json")))
    if not paths:
        sys.exit(f"no mykrobe JSON in {JSON_DIR}")

    published = read_published(SAMPLES)

    rows = []
    for path in paths:
        r = read_json(path)
        r["gtgc_genotype"], r["gtgc_confidence"] = published.get(
            r["run_accession"], ("", ""))
        r["agreement"] = agreement(r["genotypes"], r["gtgc_genotype"])
        r["drop_reason"] = verdict(r)
        r["keep"] = "no" if r["drop_reason"] else "yes"
        rows.append(r)

    columns = (["run_accession", "genotype", "n_genotypes", "good_nodes",
                "tree_depth", "gtgc_genotype", "gtgc_confidence", "agreement",
                "species", "species_coverage", "species_depth",
                "phylo_group", "phylo_group_coverage", "phylo_group_depth",
                "n_resistant", "n_resistant_minor", "resistant_to",
                "resistance_genes"]
               + DRUGS
               + ["n_plasmids", "plasmids",
                  "minor_calls", "uncalled",
                  "mykrobe_version", "panel_version", "kmer",
                  "keep", "drop_reason"])

    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(columns)
        for r in sorted(rows, key=lambda r: r["run_accession"]):
            w.writerow([
                r["run_accession"],
                "|".join(r["genotypes"]),
                r["n_genotypes"],
                "|".join(str(n) for n in r["good_nodes"]),
                "|".join(str(n) for n in r["tree_depth"]),
                r["gtgc_genotype"],
                r["gtgc_confidence"],
                r["agreement"],
                r["species"], r["species_coverage"], r["species_depth"],
                r["phylo_group"], r["phylo_group_coverage"], r["phylo_group_depth"],
                len(r["resistant_to"]),
                len(r["minor_drugs"]),
                " ".join(r["resistant_to"]),
                " ".join(r["resistance_genes"]),
            ] + [r["drug"].get(d, "") for d in DRUGS] + [
                len(r["plasmids"]),
                " ".join(r["plasmids"]),
                " ".join(r["minor"]),
                " ".join(r["uncalled"]),
                r["mykrobe_version"], r["panel_version"], r["kmer"],
                r["keep"], r["drop_reason"],
            ])

    return 0

if __name__ == "__main__":
    sys.exit(main())
