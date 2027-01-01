"""Counts of one library for the contamination, damage and sex checks.

Reads at the markers (library_markers.py) and in the 101 bp around them, and
over Xist and four Y genes. library_checks_summary.py turns the counts of a
whole cohort into one table. Output JSON:
  sites: [marker index, depth, reads with the other strain's allele, reads
          with the one remaining transversion at the site (sequencing error)]
  mism:  4 x 4 counts of reference base x read base on the RNA strand, sites
         with a common other allele and the markers left out
  xist, y: fragment ends per million mapped reads, null if the annotation has
         no such gene
"""
import json
import sys

import numpy as np
import pysam

COMP = str.maketrans("ACGT", "TGCA")
B = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
PAD = 50
MAX_READS = 20000     # per strand and window
SKIP = 0x704          # unmapped, secondary, QC fail, duplicate
XIST, YGENES = {"xist"}, {"ddx3y", "uty", "kdm5d", "eif2s3y"}


def read_markers(path):
    with open(path) as fh:
        return [(c, int(p), own, other, has.split(",")) for c, p, own, other, has in
                (line.rstrip("\n").split("\t") for line in fh)]


def windows(marks):
    """Markers within reach of each other share a window."""
    out = []
    for i, m in enumerate(marks):
        s, e = max(0, m[1] - PAD), m[1] + PAD + 1
        if out and out[-1][0] == m[0] and s <= out[-1][2]:
            out[-1][2] = max(e, out[-1][2])
            out[-1][3].append(i)
        else:
            out.append([m[0], s, e, [i]])
    return out


def count(bam, c, s, e, read1_plus, mapq, bq):
    """Base counts (4 x length, A C G T) of the reads whose read 1 (or only
    read) is on the plus strand, or on the minus strand."""
    n = [0]

    def ok(r):
        if r.flag & SKIP or r.mapping_quality < mapq or n[0] >= MAX_READS:
            return False
        if (r.is_reverse if r.is_read2 else not r.is_reverse) != read1_plus:
            return False
        n[0] += 1
        return True

    return np.array(bam.count_coverage(c, s, e, quality_threshold=bq, read_callback=ok), dtype=np.int64)


def score(bam, fa, marks, mapq, bq, strandedness):
    lens = dict(zip(bam.references, bam.lengths))
    sites, mism = [], np.zeros((4, 4), dtype=np.int64)
    for c, s, e, idx in windows(marks):
        if c not in lens:
            continue
        e = min(e, lens[c])
        r1plus, r1minus = (count(bam, c, s, e, x, mapq, bq) for x in (True, False))
        tot = r1plus + r1minus
        depth = tot.sum(0)
        if not depth.any():
            continue
        ref = np.array([B.find(b) for b in fa.fetch(c, s, e).upper()])
        use = (ref >= 0) & (depth > 0)
        for i in idx:
            _, p, own, other, _ = marks[i]
            use[p - s] = False
            if depth[p - s] >= 5:
                third = next(x for x in B if x not in (own, other, TRANSITION[own]))
                sites.append([i, int(depth[p - s]), int(tot[B.index(other), p - s]), int(tot[B.index(third), p - s])])
        alt = depth - np.where(use, tot[ref, np.arange(e - s)], 0)
        use &= ~((alt >= 3) & (alt > 0.05 * depth))      # germline or common variant
        if strandedness not in ("forward", "reverse"):
            continue
        plus, minus = (r1plus, r1minus) if strandedness == "forward" else (r1minus, r1plus)
        for k in range(4):                               # k: RNA base; 3 - k: its complement
            mism[k] += plus[:, use & (ref == k)].sum(1)
            mism[k] += minus[:, use & (ref == 3 - k)].sum(1)[::-1]
    return sites, mism


def gene_rpm(bam, genes_bed, names, mapq):
    with open(genes_bed) as fh:
        genes = [f for f in (line.rstrip("\n").split("\t") for line in fh)
                 if f[4].lower() in names and f[0] in bam.references]
    if not genes:
        return None
    ok = lambda r: not r.flag & SKIP and r.mapping_quality >= mapq
    return 1e6 * sum(bam.count(f[0], int(f[1]), int(f[2]), read_callback=ok) for f in genes) / max(bam.mapped, 1)


def main(sm):
    mapq, bq = int(sm.params.mapq), int(sm.params.bq)
    with open(sm.input.strandedness) as fh:
        head, row = (line.rstrip("\n").split("\t") for line in list(fh)[:2])
    strandedness = dict(zip(head, row))["strandedness"]
    with pysam.AlignmentFile(sm.input.bam) as bam, pysam.FastaFile(sm.input.fa) as fa:
        sites, mism = score(bam, fa, read_markers(sm.input.markers), mapq, bq, strandedness)
        out = {"sites": sites, "mism": mism.tolist(), "strandedness": strandedness,
               "xist": gene_rpm(bam, sm.input.genes, XIST, mapq), "y": gene_rpm(bam, sm.input.genes, YGENES, mapq)}
    with open(sm.output[0], "w") as fh:
        json.dump(out, fh)
    print(f"{len(sites)} markers with depth >= 5; library {strandedness}", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
