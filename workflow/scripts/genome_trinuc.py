"""Trinucleotide frequencies (32 pyrimidine-centred contexts) of a genome,
estimated from random windows on the primary contigs. Used to rescale
callable-territory catalogs to genome context for SigProfiler/COSMIC."""
import random
import re
from collections import Counter

import pysam

COMP = str.maketrans("ACGT", "TGCA")
sm = snakemake  # noqa: F821
fa = pysam.FastaFile(sm.input.fa)
contig_re = re.compile(sm.params.contigs_regex)
contigs = [(c, L) for c, L in zip(fa.references, fa.lengths) if contig_re.match(c)]
total = sum(L for _, L in contigs)
rng = random.Random(1)
W, N = int(sm.params.window), int(sm.params.n_windows)
tri = Counter()
for _ in range(N):
    x = rng.randrange(total)
    for c, L in contigs:
        if x < L:
            break
        x -= L
    s = max(0, min(x, L - W))
    seq = fa.fetch(c, s, min(L, s + W)).upper()
    for k in range(1, len(seq) - 1):
        t = seq[k - 1:k + 2]
        if "N" in t:
            continue
        if t[1] in "AG":
            t = t.translate(COMP)[::-1]
        tri[t] += 1
with open(sm.output[0], "w") as out:
    out.write("context\tcount\n")
    for t in sorted(tri):
        out.write(f"{t}\t{tri[t]}\n")
