#!/usr/bin/env python3
import csv
import os

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GENOME  = 4_809_037
MIN_COV = 30.0
COUNTRY = "Bangladesh"
OUT     = os.path.join(BASE, "samples.tsv")
ENA     = os.path.join(BASE, "work", "ena_metadata.tsv")
GTGC    = os.path.join(BASE, "work", "tgc", "TGC_data.csv")

def tsv(path):
    with open(path, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

ena = tsv(ENA)

with open(GTGC, encoding="utf-8-sig") as f:
    gtgc_all = list(csv.DictReader(f))

gtgc = [r for r in gtgc_all
        if COUNTRY in (r.get("Country", "").strip(),
                       r.get("Country_Origin", "").strip())]

by_run  = {r["Data Accession"].strip(): r for r in gtgc if r["Data Accession"].strip()}
pool = {}
for r in ena:
    acc = r["run_accession"]
    g = by_run.get(acc)
    if g is None:
        continue
    bc = r["base_count"].strip()
    r["base_count"]   = bc if bc.isdigit() else "0"
    r["est_coverage"] = f"{int(r['base_count']) / GENOME:.1f}"

    ena_year = r["collection_date"].strip()[:4]
    if ena_year.isdigit():
        r["year"], r["year_source"] = ena_year, "ena"
    elif g.get("Year", "").strip().isdigit():
        r["year"], r["year_source"] = g["Year"].strip(), "gtgc"
    else:
        r["year"], r["year_source"] = "", "none"

    r["country_diagnosed"]  = g.get("Country", "").strip()
    r["country_origin"]     = g.get("Country_Origin", "").strip()
    r["travel_associated"]  = g.get("Travel Associated", "").strip()
    r["travel_country"]     = g.get("Travel Country", "").strip()
    r["gtgc_genotype"]      = g.get("Final_genotype", "").strip()
    r["gtgc_confidence"]    = g.get("confidence", "").strip()
    r["gtgc_n50"]           = g.get("N50", "").strip()
    r["gtgc_contigs"]       = g.get("NO. CONTIGS", "").strip()
    r["gtgc_exclude"]       = g.get("exclude_assembly", "").strip()
    r["gtgc_pmid"]          = g.get("PMID", "").strip()
    pool[acc] = r

def failure(r):
    if r["library_strategy"] != "WGS":                    return "not WGS"
    if r["instrument_platform"] != "ILLUMINA":            return "not Illumina"
    if r["library_layout"] != "PAIRED":                   return "not paired"
    n = len([u for u in r["fastq_ftp"].split(";") if u])
    if n != 2:                                            return f"fastq files = {n}"
    if len([u for u in r["fastq_md5"].split(";") if u]) != 2: return "md5 missing"
    if int(r["base_count"]) / GENOME < MIN_COV:           return f"coverage {r['est_coverage']}x < {MIN_COV:.0f}x"
    if r["gtgc_exclude"].upper() == "TRUE":               return "GTGC assembly QC fail"
    if not r["year"]:                                     return "no year"
    return ""

for r in pool.values():
    r["drop_reason"] = failure(r)
    r["keep"] = "no" if r["drop_reason"] else "yes"

cols = ["run_accession", "sample_accession", "study_accession",
        "year", "year_source", "collection_date", "country",
        "country_diagnosed", "country_origin", "travel_associated", "travel_country",
        "est_coverage", "base_count", "read_count",
        "instrument_platform", "instrument_model", "library_layout", "library_strategy",
        "gtgc_genotype", "gtgc_confidence", "gtgc_n50", "gtgc_contigs",
        "gtgc_exclude", "gtgc_pmid",
        "keep", "drop_reason",
        "fastq_ftp", "fastq_md5", "fastq_bytes"]

ordered = sorted(pool.values(), key=lambda r: (r["year"] or "9999", r["run_accession"]))

with open(OUT, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t",
                       extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(ordered)

