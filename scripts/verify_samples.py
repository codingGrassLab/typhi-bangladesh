#!/usr/bin/env python3
import csv, os, sys, collections

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLES = os.path.join(BASE, "samples.tsv")
ENA     = os.path.join(BASE, "work", "ena_metadata.tsv")
GTGC    = os.path.join(BASE, "work", "tgc", "TGC_data.csv")
GENOME  = 4_809_037
MIN_COV = 30.0
COUNTRY = "Bangladesh"
fails   = []

def check(label, ok, detail=""):
    if not ok:
        fails.append(f"{label} -- {detail}" if detail else label)

def tsv(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))

rows = tsv(SAMPLES)
kept = [r for r in rows if r["keep"] == "yes"]
drop = [r for r in rows if r["keep"] == "no"]

ena = {r["run_accession"]: r for r in tsv(ENA)}
with open(GTGC, encoding="utf-8-sig") as f:
    release = list(csv.DictReader(f))
bd = [r for r in release
      if COUNTRY in (r.get("Country", "").strip(), r.get("Country_Origin", "").strip())]
g_run = {r["Data Accession"].strip(): r for r in bd if r["Data Accession"].strip()}

check("kept + dropped = all rows", len(kept) + len(drop) == len(rows),
      f"{len(kept)} + {len(drop)} = {len(rows)}")
check("keep column holds only yes/no", {r["keep"] for r in rows} == {"yes", "no"})
check("every kept row has an empty drop_reason",
      all(r["drop_reason"] == "" for r in kept))
check("every dropped row has a drop_reason",
      all(r["drop_reason"] != "" for r in drop))

listed  = set(g_run)
present = {r["run_accession"] for r in rows}
check("every row is a genome the release lists", not (present - listed),
      f"strangers: {sorted(present - listed)[:3]}")
check("every listed genome has a row", not (listed - present),
      f"absent: {sorted(listed - present)[:3]}")
check("row count equals the release's count", len(rows) == len(listed),
      f"{len(rows)} vs {len(listed)}")
bad = [r["run_accession"] for r in rows if r["country_origin"] != COUNTRY
       and r["country_diagnosed"] != COUNTRY]
check("every row is Bangladeshi by one of the two columns", not bad,
      f"offenders: {bad[:3]}")

for col in ("run_accession", "sample_accession"):
    v = [r[col] for r in kept]
    dups = [k for k, n in collections.Counter(v).items() if n > 1]
    check(f"{col} unique among kept", not dups,
          f"{len(set(v))} distinct" + (f"  dups: {dups[:3]}" if dups else ""))
check("one run per genome in the release itself",
      len({r["Sample Accession"].strip() for r in bd if r["Sample Accession"].strip()}) == len(g_run))
urls = [u for r in kept for u in r["fastq_ftp"].split(";") if u]
md5s = [m for r in kept for m in r["fastq_md5"].split(";") if m]
check("every fastq URL appears once", len(urls) == len(set(urls)), f"{len(urls)} urls")
check("every md5 appears once", len(md5s) == len(set(md5s)), f"{len(md5s)} md5s")
check("url count = 2 x kept", len(urls) == 2 * len(kept))

def failure(acc):
    r = ena.get(acc)
    if r is None:
        return "no ENA row"
    g = g_run.get(acc, {})
    bc = r["base_count"].strip()
    cov = int(bc) / GENOME if bc.isdigit() else 0.0
    if r["library_strategy"] != "WGS":                 return "not WGS"
    if r["instrument_platform"] != "ILLUMINA":         return "not Illumina"
    if r["library_layout"] != "PAIRED":                return "not paired"
    n = len([u for u in r["fastq_ftp"].split(";") if u])
    if n != 2:                                         return f"fastq files = {n}"
    if len([u for u in r["fastq_md5"].split(";") if u]) != 2: return "md5 missing"
    if cov < MIN_COV:                                  return f"coverage {cov:.1f}x < {MIN_COV:.0f}x"
    if g.get("exclude_assembly", "").upper() == "TRUE": return "GTGC assembly QC fail"
    yr = r["collection_date"].strip()[:4]
    if not (yr.isdigit() or g.get("Year", "").strip().isdigit()): return "no year"
    return ""

mismatch = [(r["run_accession"], r["drop_reason"], failure(r["run_accession"]))
            for r in rows if r["drop_reason"] != failure(r["run_accession"])]
check("every verdict matches the one re-derived here", not mismatch,
      f"offenders: {mismatch[:2]}")

bad = [r["run_accession"] for r in kept if int(r["base_count"]) / GENOME < MIN_COV]
check(f"no kept run below {MIN_COV:.0f}x", not bad, f"offenders: {bad[:3]}")
check("every kept run is Illumina paired WGS",
      all(r["instrument_platform"] == "ILLUMINA" and r["library_layout"] == "PAIRED"
          and r["library_strategy"] == "WGS" for r in kept))
bad = [r["run_accession"] for r in kept if r["gtgc_exclude"].upper() == "TRUE"]
check("no kept run failed the release's assembly QC", not bad, f"offenders: {bad[:3]}")

absent = [r["run_accession"] for r in rows if r["run_accession"] not in ena]
check("every row has an ENA record", not absent, f"absent: {absent[:3]}")
for col in ("sample_accession", "study_accession", "instrument_model",
            "fastq_ftp", "fastq_md5", "fastq_bytes", "read_count"):
    bad = [r["run_accession"] for r in rows
           if r[col] != ena.get(r["run_accession"], {}).get(col)]
    check(f"{col} matches ENA", not bad, f"offenders: {bad[:3]}")
bad = [r["run_accession"] for r in rows
       if r["est_coverage"] != f"{int(ena.get(r['run_accession'], {}).get('base_count') or 0) / GENOME:.1f}"]
check("est_coverage = base_count / genome length", not bad, f"offenders: {bad[:3]}")

bad = [r["run_accession"] for r in rows
       if r["year_source"] == "ena" and r["collection_date"][:4] != r["year"]]
check("year_source=ena matches ENA's collection_date", not bad, f"offenders: {bad[:3]}")
bad = [r["run_accession"] for r in rows
       if r["year_source"] == "gtgc"
       and g_run.get(r["run_accession"], {}).get("Year", "").strip() != r["year"]]
check("year_source=gtgc matches the release's Year", not bad, f"offenders: {bad[:3]}")
bad = [r["run_accession"] for r in rows
       if r["year_source"] == "ena" and not r["collection_date"][:4].isdigit()]
check("year_source=ena only where ENA gave a year", not bad, f"offenders: {bad[:3]}")
for col, src in (("country_diagnosed", "Country"),
                 ("country_origin", "Country_Origin"),
                 ("travel_associated", "Travel Associated")):
    bad = [r["run_accession"] for r in rows
           if r[col] != g_run.get(r["run_accession"], {}).get(src, "").strip()]
    check(f"{col} matches the release's {src}", not bad, f"offenders: {bad[:3]}")

with open(SAMPLES, "rb") as f:
    raw = f.read()
check("no CR anywhere (pure LF)", b"\r" not in raw)
widths = {len(l.split(b"\t")) for l in raw.rstrip(b"\n").split(b"\n")}
check("every line has the same column count", len(widths) == 1, f"columns: {widths}")
check("no empty run_accession", all(r["run_accession"].strip() for r in rows))
check("no tab or newline inside any value",
      not [1 for r in rows for v in r.values() if v and ("\t" in v or "\n" in v)])

if fails:
    sys.exit("failed checks:\n  " + "\n  ".join(fails))
