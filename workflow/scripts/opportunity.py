"""Base composition and trinucleotide opportunity of a callable BED.

summary.tsv: sample ref callable_bp callable_A..T ibd_callable_bp ibd_A..T
trinuc.tsv : sample context(N[C|T]N, 32 pyrimidine-centred) callable ibd
The context of a base is taken from the genome the sample was aligned to; a
purine-centred trinucleotide is counted as its reverse complement, matching
how SBS96 mutation classes are collapsed.
"""
import itertools
from collections import Counter

import pysam

COMP = str.maketrans("ACGT", "TGCA")
CONTEXTS = [a + c + b for c in "CT" for a in "ACGT" for b in "ACGT"]


def read_bed(path):
    by = {}
    for line in open(path):
        f = line.split("\t")
        if len(f) >= 3 and not line.startswith(("#", "track")):
            by.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for c in by:
        by[c].sort()
    return by


def intersect(a, b):
    out, i, j = [], 0, 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e:
            out.append((s, e))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def count(fa, by):
    comp, tri = Counter(), Counter()
    for c, ivs in by.items():
        if c not in fa.references:
            continue
        L = fa.get_reference_length(c)
        for s, e in ivs:
            s0, e0 = max(0, s - 1), min(L, e + 1)
            seq = fa.fetch(c, s0, e0).upper()
            off = s - s0
            for k in range(off, off + (e - s)):
                b = seq[k]
                comp[b] += 1
                if 0 < k < len(seq) - 1:
                    t = seq[k - 1:k + 2]
                    if b in "AG":
                        t = t.translate(COMP)[::-1]
                    tri[t] += 1
    return comp, tri


def main(sm):
    fa = pysam.FastaFile(sm.input.fa)
    bed = read_bed(sm.input.bed)
    ibd_all = read_bed(sm.input.ibd)
    ibd = {c: intersect(bed[c], ibd_all.get(c, [])) for c in bed}
    comp, tri = count(fa, bed)
    icomp, itri = count(fa, ibd)
    s, r = sm.wildcards.sample, sm.wildcards.ref
    with open(sm.output.summary, "w") as out:
        out.write("sample\tref\tcallable_bp\tcallable_A\tcallable_C\tcallable_G\tcallable_T\t"
                  "ibd_callable_bp\tibd_A\tibd_C\tibd_G\tibd_T\n")
        vals = [sum(comp[b] for b in "ACGT")] + [comp[b] for b in "ACGT"]
        ivals = [sum(icomp[b] for b in "ACGT")] + [icomp[b] for b in "ACGT"]
        out.write("\t".join([s, r] + [str(v) for v in vals + ivals]) + "\n")
    with open(sm.output.trinuc, "w") as out:
        out.write("sample\tcontext\tcallable\tibd\n")
        for t in CONTEXTS:
            out.write(f"{s}\t{t}\t{tri[t]}\t{itri[t]}\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
