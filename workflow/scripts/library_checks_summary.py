"""One table per cohort: RNA of another strain, RNA damage, sex. Report only:
nothing downstream reads it. See docs/methods.md, "Library checks".

Columns: sample, animal, tissue, sex, sites, noise, {strain}_frac for every
strain, top_source, top_frac, oxo_excess, xist_rpm, y_rpm, sex_reads, flags.
Highest top_frac first. flags: foreign_rna, rna_damage, sex_mismatch,
not_scored (too few markers), comma-separated.
"""
import csv
import json
import sys
from collections import Counter

from library_check import B, read_markers

DAMAGE = {("G", "T"), ("C", "A")}   # marker changes that oxidised RNA also gives
CAP = 50                            # depth cap, so a few abundant genes don't decide
MIN_RPM = 5                         # Xist or Y reads needed to tell the sex


def bad_sites(libs):
    """Markers whose 'foreign' allele is common in the strain itself (or an
    artefact): above 2% of reads in over half of the libraries with >= 20."""
    n, high = Counter(), Counter()
    for lib in libs:
        for i, depth, foreign, _ in lib["sites"]:
            if depth >= 20:
                n[i] += 1
                high[i] += foreign > 0.02 * depth
    return {i for i, k in n.items() if k >= 3 and high[i] > k / 2}


def share(sites, col):
    """Depth-capped share of reads: each site weighs min(depth, CAP)."""
    w = [min(x[1], CAP) for x in sites]
    return sum(k * x[col] / x[1] for k, x in zip(w, sites)) / sum(w)


def oxo(mism):
    """rate(sense G>T) - rate(sense C>A), None without reads."""
    c, g = mism[B.index("C")], mism[B.index("G")]
    if not sum(c) or not sum(g):
        return None
    return g[B.index("T")] / sum(g) - c[B.index("A")] / sum(c)


def sex_from_reads(xist, y):
    if xist is None or y is None or max(xist, y) < MIN_RPM:
        return ""
    return "F" if xist > y else "M"


def summarise(libs, meta, marks, strains, max_foreign, max_oxo, min_sites):
    bad, recs = bad_sites(libs), []
    for lib, m in zip(libs, meta):
        sites = [x for x in lib["sites"] if x[0] not in bad and marks[x[0]][2:4] not in DAMAGE]
        r = {**m, "sites": len(sites), "noise": f"{share(sites, 3):.6f}" if sites else ""}
        best = None
        for t in strains:
            z = [x for x in sites if t in marks[x[0]][4]]
            f = share(z, 2) if len(z) >= max(min_sites, 1) else None
            r[f"{t}_frac"] = "" if f is None else f"{f:.6f}"
            if f is not None and (best is None or f > best[0]):
                best = (f, t)
        r["top_source"], r["top_frac"] = (best[1], f"{best[0]:.6f}") if best else ("", "")
        ox = oxo(lib["mism"])
        r["oxo_excess"] = "" if ox is None else f"{ox:.3e}"
        for k, v in (("xist_rpm", lib["xist"]), ("y_rpm", lib["y"])):
            r[k] = "" if v is None else f"{v:.3f}"
        r["sex_reads"] = sex_from_reads(lib["xist"], lib["y"])
        sheet = m["sex"][:1].upper()
        r["flags"] = ",".join(name for name, hit in (
            ("not_scored", best is None),
            ("foreign_rna", best is not None and best[0] >= max_foreign),
            ("rna_damage", ox is not None and ox >= max_oxo),
            ("sex_mismatch", bool(r["sex_reads"]) and sheet in ("F", "M") and sheet != r["sex_reads"]),
        ) if hit)
        recs.append(r)
    recs.sort(key=lambda r: -float(r["top_frac"] or 0))
    return recs, len(bad)


def main(sm):
    p = sm.params
    libs = []
    for f in sm.input.libs:
        with open(f) as fh:
            libs.append(json.load(fh))
    marks = read_markers(sm.input.markers)
    strains = [s for s in p.strains if s != p.own]
    recs, n_bad = summarise(libs, p.meta, marks, strains, float(p.max_foreign), float(p.max_oxo), int(p.min_sites))
    with open(sm.output[0], "w", newline="") as fh:
        w = csv.DictWriter(fh, list(recs[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(recs)
    print(f"{n_bad} markers dropped (allele common in the strain itself)", file=sys.stderr)
    n = Counter(k for r in recs for k in r["flags"].split(",") if k)
    print(f"{len(recs)} libraries; flags: {dict(n) or 'none'}", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
