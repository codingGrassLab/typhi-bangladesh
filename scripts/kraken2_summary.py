#!/usr/bin/env python3
import csv
import glob
import os
import sys

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPORTS = os.path.join(BASE, "results", "kraken2")
OUT = os.path.join(REPORTS, "kraken2_summary.csv")

SALMONELLA = "590"
SENTERICA  = "28901"
TYPHI      = "90370"

MAX_OTHER_PCT = 1.0

def read_report(path):
    total = unclassified = 0
    salmonella = senterica = typhi = 0
    salmonella_direct = 0
    top_other_name, top_other = "", 0
    runner_up_name, runner_up = "", 0
    lineage = {}

    with open(path, encoding="utf-8") as fh:
        for line in fh:
            field = line.rstrip("\n").split("\t")
            if len(field) < 6:
                continue
            clade, direct, rank, taxid, name = (
                int(field[1]), int(field[2]), field[3], field[4], field[5])

            total += direct

            depth = len(name) - len(name.lstrip(" "))
            lineage[depth] = taxid
            for deeper in [d for d in lineage if d > depth]:
                del lineage[deeper]
            inside_salmonella = SALMONELLA in lineage.values()

            if rank == "U":
                unclassified += clade
            if taxid == SALMONELLA:
                salmonella, salmonella_direct = clade, direct
            elif taxid == SENTERICA:
                senterica = clade
            elif taxid == TYPHI:
                typhi = clade

            if rank == "S" and not inside_salmonella:
                if clade > top_other:
                    runner_up_name, runner_up = top_other_name, top_other
                    top_other_name, top_other = name.strip(), clade
                elif clade > runner_up:
                    runner_up_name, runner_up = name.strip(), clade

    return {
        "total": total,
        "unclassified": unclassified,
        "salmonella": salmonella,
        "salmonella_direct": salmonella_direct,
        "senterica": senterica,
        "typhi": typhi,
        "top_other_name": top_other_name,
        "top_other": top_other,
        "runner_up_name": runner_up_name,
        "runner_up": runner_up,
    }

def verdict(row):
    reasons = []
    if row["top_other"] >= row["senterica"]:
        reasons.append(
            f"top species is {row['top_other_name'] or 'unknown'}, not S. enterica")
    if row["top_other_pct"] > MAX_OTHER_PCT:
        reasons.append(
            f"{row['top_other_name']} at {row['top_other_pct']:.2f}% "
            f"exceeds {MAX_OTHER_PCT:.1f}%")
    return "; ".join(reasons)

def main():
    reports = sorted(glob.glob(os.path.join(REPORTS, "*.k2report")))
    if not reports:
        sys.exit(f"no .k2report files in {REPORTS}")

    rows = []
    for path in reports:
        r = read_report(path)
        r["run_accession"] = os.path.basename(path)[: -len(".k2report")]

        total = r["total"] or 1
        r["salmonella_pct"]        = round(100 * r["salmonella"] / total, 4)
        r["salmonella_direct_pct"] = round(100 * r["salmonella_direct"] / total, 4)
        r["senterica_pct"]         = round(100 * r["senterica"] / total, 4)
        r["typhi_pct"]             = round(100 * r["typhi"] / total, 4)
        r["unclassified_pct"]      = round(100 * r["unclassified"] / total, 4)
        r["top_other_pct"]         = round(100 * r["top_other"] / total, 4)
        r["runner_up_pct"]         = round(100 * r["runner_up"] / total, 4)
        r["enterica_margin"]       = (round(r["senterica"] / r["top_other"], 1)
                                      if r["top_other"] else "")

        r["drop_reason"] = verdict(r)
        r["keep"] = "no" if r["drop_reason"] else "yes"
        rows.append(r)

    columns = ["run_accession", "total_reads",
               "salmonella_pct", "salmonella_direct_pct", "senterica_pct",
               "typhi_pct", "unclassified_pct",
               "top_other_name", "top_other_pct",
               "runner_up_name", "runner_up_pct", "enterica_margin",
               "keep", "drop_reason"]

    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(columns)
        for r in sorted(rows, key=lambda r: r["run_accession"]):
            w.writerow([
                r["run_accession"], r["total"],
                f"{r['salmonella_pct']:.4f}",
                f"{r['salmonella_direct_pct']:.4f}",
                f"{r['senterica_pct']:.4f}",
                f"{r['typhi_pct']:.4f}",
                f"{r['unclassified_pct']:.4f}",
                r["top_other_name"], f"{r['top_other_pct']:.4f}",
                r["runner_up_name"], f"{r['runner_up_pct']:.4f}",
                r["enterica_margin"],
                r["keep"], r["drop_reason"],
            ])

    return 0

if __name__ == "__main__":
    sys.exit(main())
