#!/usr/bin/env python3
"""How many RNA calls are also in the DNA of the same tissue sample?

    python scripts/dna_check_compare.py [--root DIR] [--out DIR]

Reads a finished popsomatic run (config/b6_dna_check.yaml), the DNA alignments
dna/<sample>.cram and, for tumours, the DNA mutations dna/calls/<sample>.tsv.
Changes nothing in the run. Needs pysam.

calls.tsv, one row per RNA call that passes every filter, or fails only on
high_vaf (VAF above max_vaf, common for tumour clones) or only on cross_tissue
(also seen in the mouse's other library) and is otherwise eligible for the
primary set:
  set     primary | homopolymer_run | c2u_class | A>G_class | other_pass (PASS,
          not primary; first reason that applies) | high_vaf | cross_tissue
  status  inherited     alt at VAF >= 0.25 in the DNA of the mouse's other
                        sample, or >= 0.1 (and >= 3 reads) in the non-tumour
                        liver of another mouse
          confirmed     >= 2 alt reads in the sample's own DNA
          one_read      exactly 1
          absent        0, where >= 2 were expected with 95% probability if the
                        DNA had the RNA's allele fraction
          too_shallow   0 or fewer reads than that test needs
  other_alt, other_depth: the same allele summed over the other mice's
          non-tumour livers, i.e. how often the DNA shows it by error alone.
summary.tsv, per tissue, set and transcript-strand class (and all classes):
  counts by status, share confirmed out of confirmed + absent with an exact 95%
  interval, and absent calls per callable Mb. `inherited`, `one_read` and
  `too_shallow` are left out of the share and reported beside it.
recall.tsv, tumours: DNA mutations at RNA-callable bases by DNA VAF: how many
  have any alt read in the RNA, >= 3, and how many were called.

A share from tumours does not carry over to normal tissue, where real
mutations are far rarer. Absent calls per Mb is the figure to compare.
"""
import argparse
import bisect
import csv
import gzip
import math
import os
from collections import Counter, defaultdict

import pysam

BASES = "ACGT"
STATUS = ["confirmed", "absent", "one_read", "too_shallow", "inherited"]


def pileup(bam, chrom, pos, mapq, baseq=20):
    """{base: read pairs} at a 1-based position; a pair counts once."""
    seen = {}
    for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_base_quality=baseq, min_mapping_quality=mapq,
                          stepper="all", max_depth=100000, ignore_overlaps=True):
        for r in col.pileups:
            if r.query_position is None or r.alignment.is_supplementary:
                continue
            seen.setdefault(r.alignment.query_name, r.alignment.query_sequence[r.query_position].upper())
    return Counter(b for b in seen.values() if b in BASES)


def p_at_least_2(n, p):
    return 1 - (1 - p) ** n - n * p * (1 - p) ** (n - 1) if n else 0.0


def classify(vaf, own, same, others):
    """Each of own and same is (alt, depth); others a list of them."""
    alt, depth = own
    if same and same[1] and same[0] >= 2 and same[0] / same[1] >= 0.25:
        return "inherited"
    if any(a >= 3 and a / d >= 0.1 for a, d in others if d):
        return "inherited"
    if alt >= 2:
        return "confirmed"
    if alt == 1:
        return "one_read"
    return "absent" if p_at_least_2(depth, vaf) >= 0.95 else "too_shallow"


def call_set(c):
    """Which set a row of calls.tsv.gz belongs to, or None."""
    if c["primary"] == "TRUE":
        return "primary"
    if c["pass"] != "TRUE":
        ok = c["primary_eligible"] == "TRUE" and c["filters"] in ("high_vaf", "cross_tissue")
        return c["filters"] if ok else None
    if c["editing_class"] == "TRUE":
        return "A>G_class"
    if c["c2u_class"] == "TRUE":
        return "c2u_class"
    if c["homopolymer_run"] == "TRUE":
        return "homopolymer_run"
    return "other_pass"


def exact_ci(k, n, level=0.95):
    """Clopper-Pearson interval, by bisection on the binomial tail."""
    if not n:
        return float("nan"), float("nan")
    a = (1 - level) / 2

    def upper_tail(p):      # P(X >= k)
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))

    def lower_tail(p):      # P(X <= k)
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))

    def solve(f, rising):
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if (f(mid) < a) == rising:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2
    return (0.0 if k == 0 else solve(upper_tail, True)), (1.0 if k == n else solve(lower_tail, False))


def read_tsv(path):
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, cols):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def summarise(rows, mb):
    """mb: {tissue: callable Mb summed over its libraries}."""
    groups = defaultdict(Counter)
    for r in rows:
        for cl in ("all", r["class_tx"]):
            groups[r["tissue"], r["set"], cl][r["status"]] += 1
    out = []
    for (tissue, st, cl), n in sorted(groups.items()):
        k, tot = n["confirmed"], n["confirmed"] + n["absent"]
        lo, hi = exact_ci(k, tot)
        out.append(dict(tissue=tissue, set=st, class_tx=cl, n=sum(n.values()), **{s: n[s] for s in STATUS},
                        share_confirmed=f"{k / tot:.3f}" if tot else "", ci_low=f"{lo:.3f}" if tot else "",
                        ci_high=f"{hi:.3f}" if tot else "", callable_mb=f"{mb[tissue]:.1f}",
                        absent_per_mb=f"{n['absent'] / mb[tissue]:.4g}" if mb[tissue] else ""))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", default="dna/compare")
    ap.add_argument("--samples", default="config/samples_b6_dna_check.tsv")
    ap.add_argument("--ref", default="GRCm39")
    ap.add_argument("--cohort", default="inbred-B6")
    ap.add_argument("--dna-mapq", type=int, default=30)
    a = ap.parse_args()
    at = lambda *p: os.path.join(a.root, *p)  # noqa: E731
    fa = at("results", "refs", a.ref, "genome.fa")
    sheet = {r["sample"]: r for r in read_tsv(at(a.samples))}
    dna = {s: pysam.AlignmentFile(at("dna", f"{s}.cram"), reference_filename=fa) for s in sheet}
    os.makedirs(a.out, exist_ok=True)

    calls = read_tsv(at("results", "calls", a.ref, f"{a.cohort}.calls.tsv.gz"))
    rows, called = [], defaultdict(set)
    for c in calls:
        st = call_set(c)
        if st is None or c["sample"] not in sheet:
            continue
        s, me = c["sample"], sheet[c["sample"]]
        n = {t: pileup(b, c["chrom"], int(c["pos"]), a.dna_mapq) for t, b in dna.items()}
        ad = {t: (x[c["alt"]], sum(x.values())) for t, x in n.items()}
        mate = [t for t in sheet if t != s and sheet[t]["animal"] == me["animal"]]
        others = [ad[t] for t in sheet if sheet[t]["animal"] != me["animal"] and sheet[t]["tissue"] == "liver"]
        rows.append(dict({k: c[k] for k in ("sample", "chrom", "pos", "ref", "alt", "class_tx", "vaf", "depth", "filters")},
                         animal=me["animal"], tissue=me["tissue"], set=st, dna_alt=ad[s][0], dna_depth=ad[s][1],
                         same_mouse_alt=ad[mate[0]][0] if mate else "", same_mouse_depth=ad[mate[0]][1] if mate else "",
                         other_alt=sum(x for x, _ in others), other_depth=sum(d for _, d in others),
                         status=classify(float(c["vaf"]), ad[s], ad[mate[0]] if mate else None, others)))
        called[s].add((c["chrom"], int(c["pos"]), c["alt"]))
    write_tsv(os.path.join(a.out, "calls.tsv"), rows,
              ["sample", "animal", "tissue", "chrom", "pos", "ref", "alt", "class_tx", "set", "filters", "vaf", "depth",
               "status", "dna_alt", "dna_depth", "same_mouse_alt", "same_mouse_depth", "other_alt", "other_depth"])

    mb = defaultdict(float)
    for b in read_tsv(at("results", "calls", a.ref, f"{a.cohort}.burden.tsv")):
        if b["sample"] in sheet:
            mb[sheet[b["sample"]]["tissue"]] += float(b["callable_bp"]) / 1e6
    write_tsv(os.path.join(a.out, "summary.tsv"), summarise(rows, mb),
              ["tissue", "set", "class_tx", "n", *STATUS, "share_confirmed", "ci_low", "ci_high", "callable_mb",
               "absent_per_mb"])

    rec = defaultdict(Counter)
    for s in sheet:
        path = at("dna", "calls", f"{s}.tsv")
        if not os.path.exists(path):
            continue
        rna = pysam.AlignmentFile(at("results", "bam", a.ref, f"{s}.bam"))
        ok = load_bed(at("results", "callable", a.ref, f"{s}.bed"))
        for line in open(path):
            chrom, pos, _, alt, af = line.rstrip("\n").split("\t")
            pos = int(pos)
            if not in_bed(ok, chrom, pos):
                continue
            n = pileup(rna, chrom, pos, 60)[alt]
            r = rec[s, f"{min(int(float(af) * 10), 9) / 10:.1f}"]
            r["dna_mutations"] += 1
            r["rna_any_alt"] += n >= 1
            r["rna_alt3"] += n >= 3
            r["called"] += (chrom, pos, alt) in called[s]
    write_tsv(os.path.join(a.out, "recall.tsv"),
              [dict(sample=s, dna_vaf_from=v, **c) for (s, v), c in sorted(rec.items())],
              ["sample", "dna_vaf_from", "dna_mutations", "rna_any_alt", "rna_alt3", "called"])
    print(f"{len(rows)} RNA calls checked; tables in {a.out}")


def load_bed(path):
    d = defaultdict(list)
    for line in open(path):
        c, s, e = line.split("\t")[:3]
        d[c].append((int(s), int(e)))
    for v in d.values():
        v.sort()
    return d


def in_bed(bed, chrom, pos):
    v = bed.get(chrom, [])
    i = bisect.bisect_right(v, (pos - 1, float("inf"))) - 1
    return i >= 0 and v[i][0] <= pos - 1 < v[i][1]


if __name__ == "__main__":
    main()
