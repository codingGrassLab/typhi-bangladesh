#!/usr/bin/env python3
import csv
import os
import sys
import urllib.parse
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GTGC = os.path.join(BASE, "work", "tgc", "TGC_data.csv")
ACCS = os.path.join(BASE, "work", "gtgc_accessions.txt")
OUT  = os.path.join(BASE, "work", "ena_metadata.tsv")

COUNTRY = "Bangladesh"
ENDPOINT = "https://www.ebi.ac.uk/ena/portal/api/search"
FIELDS = ("run_accession,sample_accession,study_accession,collection_date,country,"
          "instrument_platform,instrument_model,library_layout,library_strategy,"
          "base_count,read_count,fastq_ftp,fastq_md5,fastq_bytes")

def accessions():
    with open(GTGC, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    picked = [r for r in rows
              if r.get("Country_Origin", "").strip() == COUNTRY
              or r.get("Country", "").strip() == COUNTRY]
    accs = sorted({r["Data Accession"].strip() for r in picked if r["Data Accession"].strip()})
    return accs

def fetch(accs):
    body = urllib.parse.urlencode({
        "result": "read_run",
        "includeAccessions": ",".join(accs),
        "fields": FIELDS,
        "format": "tsv",
    }).encode()
    req = urllib.request.Request(ENDPOINT, data=body,
                                 headers={"Content-Type": "application/x-www-form-urlencoded"})
    with urllib.request.urlopen(req, timeout=300) as resp:
        return resp.read().decode("utf-8")

def main():
    accs = accessions()
    os.makedirs(os.path.dirname(ACCS), exist_ok=True)
    with open(ACCS, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(accs) + "\n")

    text = fetch(accs)

    head, *body = text.rstrip("\n").split("\n")
    body.sort(key=lambda line: line.split("\t")[0])
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join([head] + body) + "\n")

    got = set()
    with open(OUT, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            got.add(r["run_accession"])
    absent = sorted(set(accs) - got)
    if absent:
        sys.exit(f"ENA returned no row for {len(absent)} accessions: "
                 + ", ".join(absent[:5]))
    return 0

if __name__ == "__main__":
    sys.exit(main())
