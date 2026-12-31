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


def read_export(path, grid_markers=None):
    """One `gbrs export` TSV -> {marker: [8 founder probs] or None}.

    Two layouts are accepted: a marker ID in the first column (older GBRS and
    the test stub), or GBRS >= 1.0's matrix with a '# A B ... H' header and
    one row per grid marker in grid order, without IDs; those rows are
    matched to `grid_markers` by position."""
    with open_any(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    header = None
    first = lines[0]
    try:
        [float(x) for x in first]
    except ValueError:
        try:
            [float(x) for x in first[1:]]
        except ValueError:
            header = [h.lstrip("#").strip() for h in first]
            lines = lines[1:]
    try:
        [float(x) for x in lines[0]]
        has_ids = False
    except ValueError:
        has_ids = True
    if header and all(f in header for f in FOUNDERS):
        idx = [header.index(f) for f in FOUNDERS]
    else:
        idx = list(range(len(lines[0]) - 8, len(lines[0])))
    if has_ids:
        keys = [r[0] for r in lines]
    else:
        if grid_markers is None or len(grid_markers) != len(lines):
            raise ValueError(f"{path}: {len(lines)} rows without marker IDs, but the GBRS grid "
                             f"has {0 if grid_markers is None else len(grid_markers)} markers")
        keys = grid_markers
    probs = {}
    for k, r in zip(keys, lines):
        v = [max(0.0, float(r[i])) for i in idx]
        s = sum(v)
        probs[k] = [x / s for x in v] if s > 0 else None
    return probs


def unit_average(paths, grid_markers):
    """Mean founder probabilities over one unit's exports, read one at a
    time: {marker: [8 probs]} for markers with at least one usable row.
    Keeping every export of a cohort in memory took ~32 MB each (12 GB for
    376 DO libraries), so only running sums are kept."""
    sums, n = {}, {}
    for path in paths:
        for m, v in read_export(path, grid_markers).items():
            if not v:
                continue
            if m in sums:
                acc = sums[m]
                for k in range(8):
                    acc[k] += v[k]
                n[m] += 1
            else:
                sums[m], n[m] = list(v), 1
    return {m: [x / n[m] for x in acc] for m, acc in sums.items()}


def main(sm):
    grid = read_grid(sm.input.grid)
    markers = list(grid)
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sm.input.fai)}
    units = defaultdict(list)
    for unit, path in zip(sm.params.units, sm.input.exports):
        units[unit].append(path)
    with gzip.open(sm.output.alleleprobs, "wt") as ap, open(sm.output.haplotypes, "w") as hp:
        ap.write("unit\tmarker\tchrom\tpos\tcM\t" + "\t".join(FOUNDERS) + "\n")
        hp.write("unit\tchrom\tstart\tend\thap1\thap2\n")
        for unit, paths in units.items():
            avg_by_marker = unit_average(paths, markers)
            if not any(m in avg_by_marker for m in grid):
                raise ValueError(f"{unit}: no GBRS export row matches a marker of the grid "
                                 f"{sm.input.grid}; check the export format and grid version "
                                 f"({', '.join(paths)})")
            per_chrom = defaultdict(list)
            for m, (c, pos, cm) in grid.items():
                avg = avg_by_marker.get(m)
                if not avg:
                    continue
                ap.write(f"{unit}\t{m}\t{c}\t{pos}\t{cm if cm is not None else 'NA'}\t"
                         + "\t".join(f"{x:.4f}" for x in avg) + "\n")
                per_chrom[c].append((pos, call_haplotypes(avg, allow_het=sm.params.allow_het)))
            for c, ms in per_chrom.items():
                ms.sort()
                for s, e, (i, j) in blocks_from_markers(ms, lens.get(c, ms[-1][0] + 1), gap=sm.params.breakpoint_gap):
                    hp.write(f"{unit}\t{c}\t{s}\t{e}\t{FOUNDERS[i]}\t{FOUNDERS[j]}\n")
            print(f"{unit}: {len(paths)} samples, {len(avg_by_marker)} markers", flush=True)


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
