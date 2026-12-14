"""Combine per-sample GBRS founder probabilities into per-unit allele
probabilities and haplotype blocks.

Unit = animal (DO) or line (CC). Probabilities of all samples of a unit are
averaged (same genome, more reads). Inputs are `gbrs export` TSVs on the
GRCm39 grid: first column marker, then one column per founder (A..H) or the
last 8 numeric columns; rows are renormalised to sum to 1.

Outputs:
  alleleprobs.tsv.gz : unit marker chrom pos cM A..H     (for r/qtl2)
  haplotypes.tsv     : unit chrom start end hap1 hap2   (founder letters)
"""
import gzip
import sys
from collections import defaultdict

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from _haplo import open_any, read_grid, call_haplotypes, blocks_from_markers

FOUNDERS = list("ABCDEFGH")


def read_export(path):
    probs = {}
    with open_any(path) as fh:
        first = fh.readline().rstrip("\n").split("\t")
        header = None
        try:
            [float(x) for x in first[1:]]
            rows = [first]
        except ValueError:
            header, rows = first, []
        rows += [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    if header and all(f in header for f in FOUNDERS):
        idx = [header.index(f) for f in FOUNDERS]
    else:
        idx = list(range(len(rows[0]) - 8, len(rows[0])))
    for r in rows:
        v = [max(0.0, float(r[i])) for i in idx]
        s = sum(v)
        probs[r[0]] = [x / s for x in v] if s > 0 else None
    return probs


def main(sm):
    grid = read_grid(sm.input.grid)
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sm.input.fai)}
    units = defaultdict(list)
    for unit, path in zip(sm.params.units, sm.input.exports):
        units[unit].append(read_export(path))
    with gzip.open(sm.output.alleleprobs, "wt") as ap, open(sm.output.haplotypes, "w") as hp:
        ap.write("unit\tmarker\tchrom\tpos\tcM\t" + "\t".join(FOUNDERS) + "\n")
        hp.write("unit\tchrom\tstart\tend\thap1\thap2\n")
        for unit, plist in units.items():
            per_chrom = defaultdict(list)
            for m, (c, pos, cm) in grid.items():
                vs = [p[m] for p in plist if p.get(m)]
                if not vs:
                    continue
                avg = [sum(v[k] for v in vs) / len(vs) for k in range(8)]
                ap.write(f"{unit}\t{m}\t{c}\t{pos}\t{cm if cm is not None else 'NA'}\t"
                         + "\t".join(f"{x:.4f}" for x in avg) + "\n")
                per_chrom[c].append((pos, call_haplotypes(avg)))
            for c, ms in per_chrom.items():
                ms.sort()
                for s, e, (i, j) in blocks_from_markers(ms, lens.get(c, ms[-1][0] + 1), gap=sm.params.breakpoint_gap):
                    hp.write(f"{unit}\t{c}\t{s}\t{e}\t{FOUNDERS[i]}\t{FOUNDERS[j]}\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
