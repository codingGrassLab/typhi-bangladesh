#!/usr/bin/env python3
import collections
import csv
import io
import os
import re
import sys

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MYKROBE = os.path.join(BASE, "results", "mykrobe", "mykrobe_summary.csv")
SAMPLES = os.path.join(BASE, "samples.tsv")
TGC     = os.path.join(BASE, "work", "tgc", "TGC_data.csv")
SUMMARY = os.path.join(BASE, "results", "summary")
OUT     = os.path.join(SUMMARY, "published_comparison.tsv")

QRDR = re.compile(r"\b(gyrA|gyrB|parC|parE)_")
PMQR = ("qnrS", "qnrB", "qnrA", "qnrD")


def read_mykrobe():
    with io.open(MYKROBE, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def read_samples():
    with io.open(SAMPLES, encoding="utf-8", newline="") as fh:
        return {r["run_accession"]: r
                for r in csv.DictReader(fh, delimiter="\t")
                if r["keep"] == "yes"}


def qrdr_count(row):
    return len(QRDR.findall(row["resistance_genes"]))


def has_pmqr(row):
    return any(p in row["resistance_genes"] for p in PMQR)


def pct(n, d):
    return 100.0 * n / d if d else 0.0


def main():
    myk = read_mykrobe()
    sam = read_samples()
    n = len(myk)
    if n == 0:
        sys.stderr.write("no mykrobe results\n")
        return 1

    geno = collections.Counter(r["genotype"] for r in myk)

    def share(pred):
        return sum(v for k, v in geno.items() if pred(k))

    rows = []

    def add(claim, ours, published, source):
        rows.append((claim, ours, published, source))

    GTGC = "Carey et al. 2023, eLife, 10.7554/eLife.85867"

    add("genotype 4.3.1 and derived (H58)",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("4.3.1")), n,
                            pct(share(lambda k: k.startswith("4.3.1")), n)),
        "42% (670/1591)", GTGC)
    add("genotype 4.3.1.1 and derived",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("4.3.1.1")), n,
                            pct(share(lambda k: k.startswith("4.3.1.1")), n)),
        "34% (546/1591)", GTGC)
    add("genotype 4.3.1.3 and derived",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("4.3.1.3")), n,
                            pct(share(lambda k: k.startswith("4.3.1.3")), n)),
        "7.1% (113/1591)", GTGC)
    add("genotype 4.3.1.2 and derived",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("4.3.1.2")), n,
                            pct(share(lambda k: k.startswith("4.3.1.2")), n)),
        "0.6% (9/1591)", GTGC)
    add("genotype 3.3.2 (excluding Bd sublineages)",
        "%d/%d (%.1f%%)" % (geno["3.3.2"], n, pct(geno["3.3.2"], n)),
        "5.8% (93/1591)", GTGC)
    add("genotype 2.3.3 and derived",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("2.3.3")), n,
                            pct(share(lambda k: k.startswith("2.3.3")), n)),
        "17.2% (274/1591)", GTGC)
    add("genotype 3.2.2 and derived",
        "%d/%d (%.1f%%)" % (share(lambda k: k.startswith("3.2.2")), n,
                            pct(share(lambda k: k.startswith("3.2.2")), n)),
        "n=264/1591 (16.6% of the stated denominator)", GTGC)

    mdr = sum(1 for r in myk if r["ampicillin"] == "R"
              and r["chloramphenicol"] == "R" and r["trimethoprim"] == "R")
    add("multidrug resistant (ampicillin, chloramphenicol, co-trimoxazole)",
        "%d/%d (%.1f%%)" % (mdr, n, pct(mdr, n)), "25% (393/1591)", GTGC)

    cipns = sum(1 for r in myk if r["ciprofloxacin"] in ("R", "r"))
    add("ciprofloxacin non-susceptible",
        "%d/%d (%.1f%%)" % (cipns, n, pct(cipns, n)),
        "exceeding 95% in 2010-2020", GTGC)

    for mut, published in (("gyrA_S83F", "79%"), ("gyrA_S83Y", "9.2%")):
        c = sum(1 for r in myk if mut in r["resistance_genes"])
        add("%s carriers" % mut,
            "%d/%d (%.1f%%)" % (c, n, pct(c, n)), published, GTGC)

    cipr = [r for r in myk
            if qrdr_count(r) >= 3 or (qrdr_count(r) >= 1 and has_pmqr(r))]
    add("ciprofloxacin resistant (3 or more QRDR determinants, or QRDR with PMQR)",
        "%d/%d (%.1f%%)" % (len(cipr), n, pct(len(cipr), n)),
        "emerging, 3-6%", GTGC)

    bdq = sum(1 for r in cipr if "Bdq" in r["genotype"])
    add("4.3.1.3.Bdq share of ciprofloxacin resistant isolates",
        "%d/%d (%.1f%%)" % (bdq, len(cipr), pct(bdq, len(cipr))),
        "95%", GTGC)

    xdr = sum(1 for r in myk if r["ampicillin"] == "R"
              and r["chloramphenicol"] == "R" and r["trimethoprim"] == "R"
              and r["ciprofloxacin"] == "R" and r["ceftriaxone"] == "R")
    add("extensively drug resistant", "%d/%d" % (xdr, n),
        "not yet established outside Pakistan", GTGC)

    acr = [r for r in myk if "acrB" in r["resistance_genes"]]
    add("acrB mutants (azithromycin resistance associated)",
        "%d" % len(acr), "55 of 74 worldwide", GTGC)

    combos = set()
    for r in myk:
        for mut in ("R717Q", "R717L"):
            if mut in r["resistance_genes"]:
                combos.add((r["genotype"], mut))
    add("distinct acrB mutation and genotype combinations",
        "%d" % len(combos), "7 of 13 worldwide", GTGC)

    for gt, mut, published in (("4.3.1.1", "R717Q", "38, mainly Bangladesh"),
                               ("3.2.2", "R717Q", "12, Bangladesh")):
        c = sum(1 for r in myk if r["genotype"] == gt
                and mut in r["resistance_genes"])
        add("%s with acrB %s" % (gt, mut), "%d" % c, published, GTGC)

    cef = [r for r in myk if r["ceftriaxone"] in ("R", "r")]
    cef_gt = sorted(set(r["genotype"] for r in cef))
    cef_yr = sorted(set(sam.get(r["run_accession"], {}).get("year", "")
                        for r in cef))
    add("ceftriaxone resistant isolates",
        "%d, genotype %s, year %s" % (len(cef), "/".join(cef_gt),
                                      "/".join(y for y in cef_yr if y)),
        "2, genotype 3.3.2, CTX-M-15, year 2000", GTGC)
    add("ceftriaxone resistance gene",
        "/".join(sorted(set(g for r in cef
                            for g in r["resistance_genes"].split()
                            if "CTX" in g or "TEM" in g))),
        "CTX-M-15 with blaTEM-1", GTGC)

    bdq_acc = set(r["run_accession"] for r in myk
                  if r["genotype"] == "4.3.1.3.Bdq")
    ours_s83 = collections.Counter()
    for r in myk:
        if r["run_accession"] in bdq_acc:
            for mut in ("gyrA_S83F", "gyrA_S83Y"):
                if mut in r["resistance_genes"]:
                    ours_s83[mut] += 1
    theirs_s83 = collections.Counter()
    matched = 0
    if os.path.exists(TGC):
        with io.open(TGC, encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh):
                if row.get("Data Accession") in bdq_acc:
                    matched += 1
                    for mut in ("gyrA_S83F", "gyrA_S83Y"):
                        if row.get(mut) == "1":
                            theirs_s83[mut] += 1
    add("4.3.1.3.Bdq QRDR substitution",
        "gyrA_S83Y in %d of %d" % (ours_s83["gyrA_S83Y"], len(bdq_acc)),
        "gyrA_S83Y in %d of %d matched rows of the consortium data table; "
        "the article text states gyrA-S83F"
        % (theirs_s83["gyrA_S83Y"], matched), GTGC)

    if not os.path.isdir(SUMMARY):
        os.makedirs(SUMMARY)
    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["claim", "this_analysis", "published", "source"])
        for row in rows:
            w.writerow(row)

    width = max(len(r[0]) for r in rows)
    for claim, ours, published, _ in rows:
        print("%-*s  %-28s  %s" % (width, claim, ours, published))
    print("\nwrote %s" % OUT)
    return 0


if __name__ == "__main__":
    sys.exit(main())
