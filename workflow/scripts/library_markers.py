"""SNVs that tell a cohort's strain from other mouse strains, for library_check.

A marker is a biallelic SNV of the MGP VCF where the cohort's own strain is
homozygous for one allele and at least one other strain is homozygous for the
other. Transversions only: A>G and C>U editing cannot mimic them. Markers lie
in bases covered in at least `min_animal_share` of the cohort's animals, and at
most `max_markers` per strain are kept (drawn at random).

The VCF is on the anchor assembly. For a cohort on another assembly, covered
bases are placed on the anchor by their flanks, the markers are placed back the
same way, and a marker stays only if the assembly holds the strain's allele.
A strain named like the anchor assembly means the anchor's own base.

Output: chrom, pos0, own allele, other allele, strains with the other allele.
"""
import math
import random
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import pysam

from liftover_by_flank import COMP, lift

BASES = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
TILE = 100


def covered_regions(bed, min_animals, join=200):
    """{chrom: [[start, end]]} of bases covered in >= min_animals animals,
    joined over gaps of up to `join` bp."""
    reg = defaultdict(list)
    with open(bed) as fh:
        for line in fh:
            c, s, e, n = line.rstrip("\n").split("\t")[:4]
            if int(n) < min_animals:
                continue
            s, e = int(s), int(e)
            if reg[c] and s <= reg[c][-1][1] + join:
                reg[c][-1][1] = max(e, reg[c][-1][1])
            else:
                reg[c].append([s, e])
    return dict(reg)


def merge(points, half):
    """{chrom: [[start, end]]} of +/- half bp around (chrom, pos0) points."""
    reg = defaultdict(list)
    for c, p in sorted(points):
        s, e = max(0, p - half), p + half
        if reg[c] and s <= reg[c][-1][1]:
            reg[c][-1][1] = e
        else:
            reg[c].append([s, e])
    return dict(reg)


def hom(rec, strain, anchor):
    """Index of the homozygous allele of a strain, None if het, missing or
    failing the strain's own genotype filter (FI)."""
    if strain == anchor:
        return 0
    s = rec.samples[strain]
    gt = s.get("GT")
    if not gt or None in gt or len(set(gt)) != 1 or ("FI" in rec.format and s.get("FI") == 0):
        return None
    return gt[0]


def scan(task):
    vcf, chrom, regions, own, strains, anchor = task
    vf = pysam.VariantFile(vcf)
    if chrom not in vf.header.contigs:
        return []
    vf.subset_samples([s for s in [own, *strains] if s != anchor])
    out, last = [], -1
    for s, e in regions:
        for r in vf.fetch(chrom, s, e):
            if r.start <= last or len(r.ref) != 1 or not r.alts or len(r.alts) != 1 or r.alts[0] not in BASES:
                continue
            last = r.start
            if r.ref not in BASES or TRANSITION[r.ref] == r.alts[0]:
                continue
            o = hom(r, own, anchor)
            if o is None:
                continue
            has = tuple(t for t in strains if hom(r, t, anchor) == 1 - o)
            if has:
                out.append((chrom, r.start, r.alleles[o], r.alleles[1 - o], has))
    return out


def thin(found, n_max, seed=1):
    """A random subset with at most about n_max markers of each strain."""
    found = sorted(found)
    random.Random(seed).shuffle(found)
    n, keep = Counter(), []
    for m in found:
        if any(n[t] < n_max for t in m[4]):
            keep.append(m)
            n.update(m[4])
    return sorted(keep)


def place_back(marks, got, fa):
    """Markers on the cohort's assembly, those with the strain's allele there."""
    out, seen = [], set()
    for i, (c, p, rev) in sorted(got.items()):
        own, other = (x.translate(COMP) if rev else x for x in marks[i][2:4])
        if (c, p) not in seen and fa.fetch(c, p, p + 1).upper() == own:
            seen.add((c, p))
            out.append((c, p, own, other, marks[i][4]))
    return sorted(out)


def main(sm):
    p = sm.params
    need = {p.own, *p.strains} - {p.anchor}
    missing = need - set(pysam.VariantFile(p.vcf).header.samples)
    if missing:
        raise SystemExit(f"library_checks: strains not in {p.vcf}: {sorted(missing)}")
    strains = [s for s in p.strains if s != p.own]
    reg = covered_regions(sm.input.coverage, max(1, math.ceil(p.n_animals * float(p.min_animal_share))))
    lift_args = (int(p.flank), int(p.min_mapq), sm.threads)
    if not p.is_anchor:
        tiles = [(c, x, None) for c, rs in reg.items() for s, e in rs for x in range(s + min(TILE, e - s) // 2, e, TILE)]
        got = lift(tiles, sm.input.fa, sm.input.anchor_mmi, *lift_args) if tiles else {}
        print(f"{len(got)} of {len(tiles)} covered tiles placed on {p.anchor}", file=sys.stderr)
        reg = merge([(c, x) for c, x, _ in got.values()], TILE // 2)
    with Pool(sm.threads) as pool:
        found = [m for part in pool.imap_unordered(
            scan, [(p.vcf, c, r, p.own, strains, p.anchor) for c, r in sorted(reg.items())]) for m in part]
    marks = thin(found, int(p.max_markers))
    print(f"{len(found)} markers in covered bases, {len(marks)} kept", file=sys.stderr)
    if marks and not p.is_anchor:
        got = lift([(c, x, None) for c, x, *_ in marks], sm.input.anchor_fa, sm.input.mmi, *lift_args)
        marks = place_back(marks, got, pysam.FastaFile(sm.input.fa))
        print(f"{len(marks)} placed back with the allele of {p.own}", file=sys.stderr)
    print("markers per strain:", dict(Counter(t for m in marks for t in m[4])), file=sys.stderr)
    if not marks:
        print("WARNING: no markers; do the VCF and the anchor genome use the same contig names?", file=sys.stderr)
    with open(sm.output[0], "w") as fh:
        for c, x, own, other, has in marks:
            fh.write(f"{c}\t{x}\t{own}\t{other}\t{','.join(has)}\n")


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
