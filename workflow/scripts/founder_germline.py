"""Per-unit germline SNV genotypes from founder haplotypes and founder SNPs.

For every SNP in the founder VCF (MGP REL-2112, GRCm39, subset to the
founders and the exon territory), each unit's genotype is the sum of the alt
dosages of the two founders it carries there (B6/C57BL/6J = reference).
Writes a multi-sample VCF with one column per unit (bgzipped + indexed by
the rule). Units are lines (BXD, CC) or animals (DO).
"""
import sys
from collections import defaultdict

import numpy as np
import pysam

sm = snakemake  # noqa: F821
letters = list(sm.params.founders.keys())          # e.g. A..H or B, D
strains = [sm.params.founders[k] for k in letters]  # MGP names; '' = reference
L = {k: i for i, k in enumerate(letters)}

blocks = defaultdict(lambda: defaultdict(list))    # chrom -> unit -> [(start,end,h1,h2)]
units = []
with open(sm.input.haplotypes) as fh:
    fh.readline()
    for line in fh:
        u, c, s, e, h1, h2 = line.rstrip("\n").split("\t")
        if u not in units:
            units.append(u)
        blocks[c][u].append((int(s), int(e), L[h1], L[h2]))
U = len(units)

vcf = pysam.VariantFile(sm.input.founder_vcf)
idx = {s: i for i, s in enumerate(vcf.header.samples)}
cols = [idx.get(s) if s else None for s in strains]
for s, c in zip(strains, cols):
    if s and c is None:
        sys.exit(f"founder {s} not in {sm.input.founder_vcf}")

header = pysam.VariantHeader()
for c in vcf.header.contigs.values():
    header.contigs.add(c.name, length=c.length)
header.add_meta("FORMAT", items=[("ID", "GT"), ("Number", 1), ("Type", "String"), ("Description", "Genotype")])
header.add_meta("source", "popsomatic founder_germline (founder haplotypes x MGP founder SNPs)")
for u in units:
    header.add_sample(u)
out = pysam.VariantFile(sm.output.vcf, "w", header=header)


def segments(chrom):
    """Constant-haplotype segments: list of (start, end, h1[U], h2[U]); -1 = unknown."""
    cuts = {0}
    for u in units:
        for s, e, *_ in blocks[chrom].get(u, []):
            cuts.update((s, e))
    cuts = sorted(cuts)
    segs = []
    ptr = {u: 0 for u in units}
    for s, e in zip(cuts, cuts[1:]):
        h1 = np.full(U, -1)
        h2 = np.full(U, -1)
        for k, u in enumerate(units):
            bl = blocks[chrom].get(u, [])
            while ptr[u] < len(bl) and bl[ptr[u]][1] <= s:
                ptr[u] += 1
            if ptr[u] < len(bl) and bl[ptr[u]][0] <= s < bl[ptr[u]][1]:
                h1[k], h2[k] = bl[ptr[u]][2], bl[ptr[u]][3]
        segs.append((s, e, h1, h2))
    return segs


GT = {0: (0, 0), 1: (0, 1), 2: (1, 1)}
n_written = 0
for chrom in vcf.header.contigs:
    if chrom not in blocks:
        continue
    segs = segments(chrom)
    si = 0
    for rec in vcf.fetch(chrom):
        p0 = rec.pos - 1
        while si < len(segs) and segs[si][1] <= p0:
            si += 1
        if si >= len(segs):
            break
        _, _, h1, h2 = segs[si]
        fv = np.zeros(len(letters))
        for k, c in enumerate(cols):
            if c is None:
                continue
            gt = rec.samples[c]["GT"]
            if None in gt:
                fv[k] = np.nan
            else:
                fv[k] = 1.0 if sum(1 for a in gt if a and a > 0) == 2 else (np.nan if any(gt) else 0.0)
        known = (h1 >= 0) & (h2 >= 0)
        dos = np.full(U, np.nan)
        dos[known] = fv[h1[known]] + fv[h2[known]]
        if not np.any(dos > 0):
            continue
        new = out.new_record(contig=chrom, start=p0, stop=p0 + 1, alleles=(rec.ref, rec.alts[0]))
        for k, u in enumerate(units):
            new.samples[u]["GT"] = (None, None) if np.isnan(dos[k]) else GT[int(dos[k])]
        out.write(new)
        n_written += 1
out.close()
print(f"{n_written} germline SNV sites for {U} units", file=sys.stderr)
