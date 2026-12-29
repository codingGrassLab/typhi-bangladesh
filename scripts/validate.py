#!/usr/bin/env python3
import collections
import csv
import os
import re
import sys

BASE      = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MYKROBE   = os.path.join(BASE, "results", "mykrobe", "mykrobe_summary.csv")
META      = os.path.join(BASE, "results", "microreact", "metadata.csv")
MARKERS   = os.path.join(BASE, "ref", "genotyphi_markers.tsv")
CORE_TAB  = os.path.join(BASE, "results", "core", "core.tab")
IQ_ALN    = os.path.join(BASE, "results", "gubbins",
                         "out.filtered_polymorphic_sites.fasta")
IQ_TREE   = os.path.join(BASE, "results", "iqtree", "out.treefile")
IQ_REPORT = os.path.join(BASE, "results", "iqtree", "out.iqtree")
GB_TREE   = os.path.join(BASE, "results", "gubbins", "out.final_tree.tre")
BAPS      = os.path.join(BASE, "results", "fastbaps", "fastbaps_clusters.csv")
SUMMARY   = os.path.join(BASE, "results", "summary")
OUT       = os.path.join(SUMMARY, "validation.tsv")
CLADES    = os.path.join(SUMMARY, "genotype_clades.tsv")
COMPOSE   = os.path.join(SUMMARY, "fastbaps_composition.tsv")
MIN_N     = 40

REFERENCE = "Reference"
BINS      = [(95, 100), (90, 94), (80, 89), (70, 79), (50, 69), (0, 49)]


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def descends(child, parent):
    return child == parent or child.startswith(parent + ".")


def parse_newick(path):
    with open(path, encoding="utf-8") as f:
        text = f.read().strip().rstrip(";")
    tips, clades, stack = [], [], [[]]
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == "(":
            stack.append([])
            i += 1
        elif c == ",":
            i += 1
        elif c == ")":
            children = stack.pop()
            members = set()
            for ch in children:
                members |= ch
            i += 1
            token = re.match(r"[^,()]*", text[i:]).group(0)
            i += len(token)
            clades.append((token.split(":")[0].strip("'\""), frozenset(members)))
            stack[-1].append(members)
        else:
            token = re.match(r"[^,()]+", text[i:]).group(0)
            i += len(token)
            name = token.split(":")[0].strip("'\"")
            stack[-1].append({len(tips)})
            tips.append(name)
    return tips, clades


def named_clades(path):
    tips, clades = parse_newick(path)
    return tips, [(lab, frozenset(tips[i] for i in members)) for lab, members in clades]


def both_sides(clades, tips):
    universe = frozenset(tips)
    sides = []
    for _, c in clades:
        sides.append(c)
        sides.append(universe - c)
    return sides


def clade_stats(sides, members):
    n = len(members)
    span, pure = None, frozenset()
    for c in sides:
        if len(c) >= n and members <= c and (span is None or len(c) < len(span)):
            span = c
        if len(c) <= n and len(c) > len(pure) and c <= members:
            pure = c
    return span if span is not None else members, pure


def monophyly(sides, groups):
    stats = {}
    for g, members in sorted(groups.items()):
        if len(members) < 2:
            continue
        span, pure = clade_stats(sides, members)
        stats[g] = (len(members), len(span) - len(members), pure)
    mono = sum(1 for v in stats.values() if v[1] == 0)
    worst = sorted(((g, v[0], len(v[2])) for g, v in stats.items() if v[1]),
                   key=lambda r: -r[1])
    return mono, len(stats), worst, stats


def splits(clades, tips, anchor):
    universe = frozenset(tips)
    out = {}
    for lab, c in clades:
        for side in (c, universe - c):
            if anchor in side:
                continue
            if 2 <= len(side) <= len(tips) - 2:
                out.setdefault(side, lab)
    return out


def rate_matrix(path):
    rates, freqs = {}, {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            m = re.match(r"\s+([ACGT])-([ACGT]):\s+([0-9.]+)", line)
            if m:
                rates[m.group(1) + m.group(2)] = float(m.group(3))
            m = re.match(r"\s+pi\(([ACGT])\)\s+=\s+([0-9.]+)", line)
            if m:
                freqs[m.group(1)] = float(m.group(2))
    return rates, freqs


def main():
    myk = read_csv(MYKROBE)
    meta = read_csv(META)
    markers = read_tsv(MARKERS)

    called = {r["id"]: r["genotype"].split("|") for r in meta if r["genotype"]}
    genotype = {t: c[0] for t, c in called.items() if len(c) == 1}
    mixed = sum(1 for c in called.values() if len(c) > 1)
    labels = sorted(set(genotype.values()))
    groups = {g: frozenset(t for t, c in called.items()
                           if all(descends(x, g) for x in c))
              for g in labels}

    rows = []

    agree = collections.Counter(r["agreement"] for r in myk)
    same = agree.get("same", 0) + agree.get("mixed_same", 0)
    rows.append(("genotype_calls",
                 "distinct GenoTyphi calls across the collection",
                 "%d single genotypes over %d isolates; %d further isolates carry "
                 "a mixed call naming two genotypes"
                 % (len(labels), len(genotype), mixed),
                 "pass"))

    rows.append(("genotype_concordance",
                 "Mykrobe genotype matches the published GTGC genotype",
                 "%d of %d isolates (%.1f%%); %d exact, %d mixed calls containing it"
                 % (same, len(myk), 100.0 * same / len(myk),
                    agree.get("same", 0), agree.get("mixed_same", 0)),
                 "pass" if same == len(myk) else "partial"))

    spec = {}
    for r in markers:
        spec.setdefault(int(r["position"]), []).append(
            (r["derived"].upper(), r["genotype"], r["ref_CT18"].upper()))

    marker_tested = marker_wrong = 0
    ref_tested = ref_wrong = 0
    found = set()
    ti = tv = 0
    PURINE = {"A", "G"}
    with open(CORE_TAB, encoding="utf-8") as f:
        header = f.readline().rstrip("\n").split("\t")
        names = header[3:]
        for line in f:
            col = line.rstrip("\n").split("\t")
            pos, ref = int(col[1]), col[2].upper()
            alleles = col[3:]
            for a in alleles:
                a = a.upper()
                if a in "ACGT" and a != ref:
                    if (a in PURINE) == (ref in PURINE):
                        ti += 1
                    else:
                        tv += 1
            if pos not in spec:
                continue
            found.add(pos)
            for derived, gt, ref_spec in spec[pos]:
                ref_tested += 1
                if ref != ref_spec:
                    ref_wrong += 1
                members = groups.get(gt)
                if not members:
                    continue
                for name, a in zip(names, alleles):
                    if name not in members:
                        continue
                    marker_tested += 1
                    if a.upper() != derived:
                        marker_wrong += 1

    rows.append(("marker_alleles",
                 "isolates carry the derived allele of every GenoTyphi marker "
                 "defining their genotype and its ancestors",
                 "%d of %d allele comparisons agree, over %d of %d markers "
                 "variable in the core alignment"
                 % (marker_tested - marker_wrong, marker_tested,
                    len(found), len(spec)),
                 "pass" if marker_wrong == 0 else "fail"))
    rows.append(("marker_reference_alleles",
                 "the reference allele called at each marker matches CT18",
                 "%d of %d marker positions agree" % (ref_tested - ref_wrong, ref_tested),
                 "pass" if ref_wrong == 0 else "fail"))

    iq_tips, iq_clades = named_clades(IQ_TREE)
    gb_tips, gb_clades = named_clades(GB_TREE)

    for key, tips, clades, label in (("monophyly_iqtree", iq_tips, iq_clades, "IQ-TREE"),
                                     ("monophyly_gubbins", gb_tips, gb_clades, "Gubbins")):
        mono, total, worst, stats = monophyly(both_sides(clades, tips), groups)
        if key == "monophyly_iqtree":
            iq_stats = stats
        detail = "; ".join("%s %d of %d" % (g, pure, n) for g, n, pure in worst[:4])
        rows.append((key,
                     "each genotype and its descendants is separated from every "
                     "other isolate by one branch of the %s tree" % label,
                     "%d of %d groups with two or more isolates; largest clade of "
                     "only its own members, for the largest exceptions: %s"
                     % (mono, total, detail or "none"),
                     "pass" if mono == total else "partial"))


    anchor = sorted(iq_tips)[0]
    iq_splits = splits(iq_clades, iq_tips, anchor)
    gb_splits = set(splits(gb_clades, gb_tips, anchor))
    binned = collections.Counter()
    shared = collections.Counter()
    strong_shared = strong_only_iq = weak = 0
    for split, lab in iq_splits.items():
        try:
            support = float(lab)
        except ValueError:
            continue
        for lo, hi in BINS:
            if lo <= support <= hi:
                binned[(lo, hi)] += 1
                if split in gb_splits:
                    shared[(lo, hi)] += 1
                break
        if support >= 95:
            if split in gb_splits:
                strong_shared += 1
            else:
                strong_only_iq += 1
        else:
            weak += 1
    total_binned = sum(binned.values())
    total_shared = sum(shared.values())
    rows.append(("branch_support",
                 "bootstrap support of the IQ-TREE branches, by bin",
                 "; ".join("%d-%d: %d of which %d also in the Gubbins tree"
                           % (lo, hi, binned[(lo, hi)], shared[(lo, hi)])
                           for lo, hi in BINS)
                 + "; %d internal branches in all" % total_binned,
                 "pass" if total_binned else "fail"))
    rows.append(("tree_agreement",
                 "IQ-TREE branches recovered by the Gubbins tree",
                 "%d of %d splits shared (%.1f%%); of the %d with support of at "
                 "least 95, %d are shared and %d are not"
                 % (total_shared, total_binned, 100.0 * total_shared / total_binned,
                    strong_shared + strong_only_iq, strong_shared, strong_only_iq),
                 "pass" if total_binned else "fail"))

    rates, freqs = rate_matrix(IQ_REPORT)
    counts = collections.Counter()
    with open(IQ_ALN, encoding="utf-8") as f:
        for line in f:
            if line[0] == ">":
                continue
            counts.update(line.strip().upper())
    total_bases = sum(counts[b] for b in "ACGT")
    worst_diff, worst_base = 0.0, ""
    for b in "ACGT":
        obs = counts[b] / total_bases
        diff = abs(obs - freqs.get(b, 0.0))
        if diff > worst_diff:
            worst_diff, worst_base = diff, b
    model_ti = (rates.get("AG", 0) + rates.get("CT", 0)) / 2
    model_tv = (rates.get("AC", 0) + rates.get("AT", 0)
                + rates.get("CG", 0) + rates.get("GT", 0)) / 4
    rows.append(("model_fit",
                 "the fitted model's base frequencies reproduce the alignment it "
                 "was given, and both the model and the raw alleles show excess "
                 "transitions",
                 "largest frequency difference %.4f at %s; transition:transversion "
                 "%.2f from the fitted rates, %.2f from %d raw allele differences"
                 % (worst_diff, worst_base, model_ti / model_tv, ti / tv, ti + tv),
                 "pass" if worst_diff < 0.01 and model_ti > model_tv and ti > tv
                 else "fail"))

    universe = frozenset(iq_tips)
    support = {}
    for lab, c in iq_clades:
        for side in (c, universe - c):
            support.setdefault(side, lab)

    exact = collections.Counter(genotype.values())
    os.makedirs(SUMMARY, exist_ok=True)
    with open(CLADES, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["genotype", "isolates_typed", "isolates_in_clade",
                    "one_branch_separates_it", "largest_clade_of_only_its_members",
                    "bootstrap"])
        for g in sorted(iq_stats, key=lambda g: -iq_stats[g][0]):
            n, intruders, pure = iq_stats[g]
            w.writerow([g, exact.get(g, 0), n,
                        "yes" if intruders == 0 else "no", len(pure),
                        support.get(groups[g] if intruders == 0 else pure, "")])

    baps = {r["sample"]: r["cluster"] for r in read_csv(BAPS)}
    comp = collections.defaultdict(collections.Counter)
    for tip, g in genotype.items():
        if tip in baps:
            comp[baps[tip]][g] += 1
    with open(COMPOSE, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["cluster", "isolates", "genotypes", "largest_genotype",
                    "largest_genotype_isolates", "purity_pct", "composition"])
        for c in sorted(comp, key=lambda c: int(c)):
            counts = comp[c]
            total = sum(counts.values())
            top, top_n = counts.most_common(1)[0]
            w.writerow([c, total, len(counts), top, top_n,
                        "%.1f" % (100.0 * top_n / total),
                        " ".join("%s:%d" % kv for kv in counts.most_common())])

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["check", "statement", "result", "status"])
        w.writerows(rows)

    if any(r[3] == "fail" for r in rows):
        sys.exit("failed checks: "
                 + ", ".join(r[0] for r in rows if r[3] == "fail"))
    return 0


sys.exit(main())
