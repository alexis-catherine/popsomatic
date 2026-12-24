"""Sense-strand trinucleotide opportunity of a callable BED.

For callable bases inside genes of one strand only (the bases where a call
gets a transcript strand from the gene table), count each base's
trinucleotide as the transcript reads it: as on the reference for + genes,
reverse-complemented for - genes. Bases outside genes, or under genes on
both strands, have no known strand and are counted in `unknown`.

Output: sample context(64 trinucleotides, sense strand) callable
plus one row with context "unknown" (callable bases without a strand).

A substitution class that is counted on one transcript strand only (sense
G>A when sense C>T is excluded as C-to-U editing, sense T>C when sense A>G
is excluded as A-to-I editing) can only be seen at these sense bases, so
its rate and its SBS96 channels are scaled by this opportunity and not by
the both-strand one (R/popsomatic.R strand_rate_table, R/signatures.R).
"""
import itertools
from collections import Counter

import pysam

from opportunity import intersect, read_bed

COMP = str.maketrans("ACGT", "TGCA")
CONTEXTS = ["".join(t) for t in itertools.product("ACGT", repeat=3)]


def merge(ivs):
    out = []
    for s, e in sorted(ivs):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def subtract(a, b):
    """Parts of the sorted, merged intervals a that no interval of b covers."""
    out, j = [], 0
    for s, e in a:
        while j < len(b) and b[j][1] <= s:
            j += 1
        k, cur = j, s
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur:
                out.append((cur, b[k][0]))
            cur = max(cur, b[k][1])
            k += 1
        if cur < e:
            out.append((cur, e))
    return out


def read_gene_strands(path):
    """genes.bed (chrom start end gene_id gene_name strand ...) -> per
    chromosome, merged intervals covered by + genes only and by - genes only."""
    plus, minus = {}, {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6 or line.startswith(("#", "track")):
            continue
        d = plus if f[5] == "+" else minus if f[5] == "-" else None
        if d is not None:
            d.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    out = {}
    for c in set(plus) | set(minus):
        p, m = merge(plus.get(c, [])), merge(minus.get(c, []))
        out[c] = (subtract(p, m), subtract(m, p))
    return out


def count(fa, chrom, ivs, minus):
    tri = Counter()
    if chrom not in fa.references:
        return tri
    L = fa.get_reference_length(chrom)
    for s, e in ivs:
        s0, e0 = max(0, s - 1), min(L, e + 1)
        seq = fa.fetch(chrom, s0, e0).upper()
        off = s - s0
        for k in range(max(off, 1), min(off + (e - s), len(seq) - 1)):
            t = seq[k - 1:k + 2]
            tri[t.translate(COMP)[::-1] if minus else t] += 1
    return tri


def main(sm):
    fa = pysam.FastaFile(sm.input.fa)
    bed = {c: merge(v) for c, v in read_bed(sm.input.bed).items()}
    strands = read_gene_strands(sm.input.genes)
    tri, total = Counter(), 0
    for c, ivs in bed.items():
        total += sum(e - s for s, e in ivs)
        p, m = strands.get(c, ([], []))
        tri += count(fa, c, intersect(ivs, p), False)
        tri += count(fa, c, intersect(ivs, m), True)
    known = sum(tri[t] for t in CONTEXTS)
    with open(sm.output[0], "w") as out:
        out.write("sample\tcontext\tcallable\n")
        for t in CONTEXTS:
            out.write(f"{sm.wildcards.sample}\t{t}\t{tri[t]}\n")
        # no strand, a base other than ACGT nearby, or a chromosome end
        out.write(f"{sm.wildcards.sample}\tunknown\t{total - known}\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
