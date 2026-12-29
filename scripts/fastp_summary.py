#!/usr/bin/env python3
import csv
import json
import os
import statistics
import sys

BASE    = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SAMPLES = os.path.join(BASE, "samples.tsv")
REPORTS = os.path.join(BASE, "results", "fastp")
OUTDIR  = os.path.join(BASE, "results", "summary")
GENOME  = 4_809_037

PER_SAMPLE = os.path.join(OUTDIR, "fastp_per_sample.tsv")
BY_INSTR   = os.path.join(OUTDIR, "fastp_by_instrument.tsv")

COLS = ["run", "instrument", "poly_g_trimmed",
        "reads_before", "reads_after", "reads_retained_pct",
        "bases_before", "bases_after", "bases_retained_pct",
        "depth_before_x", "depth_after_x",
        "q30_before", "q30_after",
        "mean_length_before", "mean_length_after",
        "adapter_trimmed_reads", "adapter_sequence_r1"]

INSTR_COLS = ["instrument", "samples",
              "reads_before_total", "reads_after_total", "reads_retained_pct",
              "depth_after_median_x", "depth_after_min_x", "depth_after_max_x",
              "q30_after_median", "mean_length_after_median"]


def load_samples():
    out = {}
    with open(SAMPLES, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["keep"] == "yes":
                out[row["run_accession"]] = row["instrument_model"] or "not provided"
    return out


def read_report(run):
    path = os.path.join(REPORTS, f"{run}.json")
    if not os.path.exists(path):
        return None
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (ValueError, OSError):
        return None


def summarise(run, instrument, rep):
    before = rep["summary"]["before_filtering"]
    after  = rep["summary"]["after_filtering"]

    reads_b, reads_a = before["total_reads"], after["total_reads"]
    bases_b, bases_a = before["total_bases"], after["total_bases"]

    adapter = rep.get("adapter_cutting", {})
    poly_g  = "yes" if "--trim_poly_g" in rep.get("command", "") else "no"

    return {
        "run":                   run,
        "instrument":            instrument,
        "poly_g_trimmed":        poly_g,
        "reads_before":          reads_b,
        "reads_after":           reads_a,
        "reads_retained_pct":    f"{100.0 * reads_a / reads_b:.2f}" if reads_b else "",
        "bases_before":          bases_b,
        "bases_after":           bases_a,
        "bases_retained_pct":    f"{100.0 * bases_a / bases_b:.2f}" if bases_b else "",
        "depth_before_x":        f"{bases_b / GENOME:.2f}",
        "depth_after_x":         f"{bases_a / GENOME:.1f}",
        "q30_before":            f"{before['q30_rate']:.4f}",
        "q30_after":             f"{after['q30_rate']:.4f}",
        "mean_length_before":    before["read1_mean_length"],
        "mean_length_after":     after["read1_mean_length"],
        "adapter_trimmed_reads": adapter.get("adapter_trimmed_reads", 0),
        "adapter_sequence_r1":   adapter.get("read1_adapter_sequence", ""),
    }


def by_instrument(rows):
    groups = {}
    for r in rows:
        groups.setdefault(r["instrument"], []).append(r)

    out = []
    for instrument in sorted(groups):
        g  = groups[instrument]
        rb = sum(r["reads_before"] for r in g)
        ra = sum(r["reads_after"] for r in g)
        da = [float(r["depth_after_x"]) for r in g]
        q3 = [float(r["q30_after"]) for r in g]
        ml = [float(r["mean_length_after"]) for r in g]
        out.append({
            "instrument":               instrument,
            "samples":                  len(g),
            "reads_before_total":       rb,
            "reads_after_total":        ra,
            "reads_retained_pct":       f"{100.0 * ra / rb:.2f}" if rb else "",
            "depth_after_median_x":     f"{statistics.median(da):.1f}",
            "depth_after_min_x":        f"{min(da):.1f}",
            "depth_after_max_x":        f"{max(da):.1f}",
            "q30_after_median":         f"{statistics.median(q3):.4f}",
            "mean_length_after_median": f"{statistics.median(ml):.0f}",
        })
    return out


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    if not os.path.isdir(REPORTS):
        sys.exit(f"fastp reports not found: {REPORTS}")
    os.makedirs(OUTDIR, exist_ok=True)

    wanted = load_samples()

    rows, missing = [], []
    for run, instrument in sorted(wanted.items()):
        rep = read_report(run)
        if rep is None:
            missing.append(run)
            continue
        rows.append(summarise(run, instrument, rep))

    if missing:
        sys.exit(f"{len(missing)} of {len(wanted)} samples have no readable fastp report")

    write_tsv(PER_SAMPLE, COLS, rows)
    write_tsv(BY_INSTR, INSTR_COLS, by_instrument(rows))


if __name__ == "__main__":
    main()
