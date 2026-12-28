"""Share of callable base-alleles that primary_set.homopolymer_run leaves out.

The primary set leaves out a call when the alt base continues a run of at least
min_run identical bases that touches the site (GAAAAAA -> AAAAAAA). Such
alleles can't be counted there, so they must leave its callable bases too.
The share is measured on callable bases drawn at random (weight = animals
covered), each with its three possible changes.

The run is measured as in homopolymer_extension() of R/popsomatic.R: the
longer of the two sides, up to FLANK bases.

Output: ref, alt, n (sampled base-alleles), n_any (blocked)
"""
import sys
from collections import Counter

import pysam

from foreign_alleles import BASES, sample_positions

FLANK = 10


def run_length(left, right, base):
    """Longest run of base that touches the site: left ends just before it,
    right starts just after it."""
    return max(len(left) - len(left.rstrip(base)), len(right) - len(right.lstrip(base)))


def blocked(fa, positions, min_run):
    """{(ref, alt): [sampled, blocked]} over the 1-based positions."""
    n, hit = Counter(), Counter()
    for c, p in positions:
        ref = fa.fetch(c, p - 1, p).upper()
        if ref not in BASES:
            continue
        left = fa.fetch(c, max(0, p - 1 - FLANK), p - 1).upper()
        right = fa.fetch(c, p, p + FLANK).upper()
        for alt in BASES.replace(ref, ""):
            n[ref, alt] += 1
            hit[ref, alt] += run_length(left, right, alt) >= min_run
    return {k: [n[k], hit[k]] for k in sorted(n)}


def main(sm):
    p = sm.params
    drawn = sample_positions(sm.input.coverage, int(p.min_covered) + 1, int(p.n_sample))
    out = blocked(pysam.FastaFile(sm.input.fa), drawn, int(p.min_run))
    with open(sm.output[0], "w") as fh:
        fh.write("ref\talt\tn\tn_any\n")
        for (ref, alt), (n, k) in out.items():
            fh.write(f"{ref}\t{alt}\t{n}\t{k}\n")
    total = sum(n for n, _ in out.values())
    if total:
        print(f"share of callable base-alleles blocked: {sum(k for _, k in out.values()) / total:.4%}", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
