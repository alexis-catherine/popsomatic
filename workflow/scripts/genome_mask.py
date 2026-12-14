"""Per-genome mask of bases where its pseudo-reference cannot be trusted.

Two kinds of interval are written (BED, 0-based, merged), and callable_final
removes them from the genome's samples' callable bases:

  1. no haplotype: breakpoint gaps between neighbouring markers with
     different calls (genotypes.breakpoints: gap), uncertain stretches, and
     contigs that other genomes of the cohort have haplotypes for but this
     one does not. Founder SNVs there are not patched into the
     pseudo-reference, so germline variants would look somatic.
  2. founder indels: the pseudo-reference holds SNVs only. Each indel that a
     founder carried by the genome has (or may have: missing genotype) is
     masked with `pad` bases on either side, where reads misalign and
     Mutect2 sees clustered events.

The second needs genotypes.founder_indel_vcf (MGP REL-2112 indels, GRCm39);
without it only the first is written.
"""
from collections import defaultdict


def read_blocks(path, unit):
    """haplotypes.tsv -> ({chrom: [(start, end, h1, h2)]} for unit, cohort contigs)."""
    mine, contigs = defaultdict(list), set()
    with open(path) as fh:
        fh.readline()
        for line in fh:
            u, c, s, e, h1, h2 = line.rstrip("\n").split("\t")
            contigs.add(c)
            if u == unit:
                mine[c].append((int(s), int(e), h1, h2))
    for c in mine:
        mine[c].sort()
    return mine, contigs


def gaps(blocks, chrom_len):
    """Intervals of [0, chrom_len) not covered by any block."""
    out, pos = [], 0
    for s, e, *_ in blocks:
        if s > pos:
            out.append((pos, s))
        pos = max(pos, e)
    if pos < chrom_len:
        out.append((pos, chrom_len))
    return out


def founders_at(blocks, p0):
    """Founder letters of the block holding 0-based position p0, or None."""
    lo, hi = 0, len(blocks)
    while lo < hi:
        mid = (lo + hi) // 2
        if blocks[mid][1] <= p0:
            lo = mid + 1
        else:
            hi = mid
    if lo < len(blocks) and blocks[lo][0] <= p0 < blocks[lo][1]:
        return blocks[lo][2], blocks[lo][3]
    return None


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def build_mask(blocks, contigs, lens, indels, founders, pad):
    """blocks: this genome's {chrom: blocks}; indels: iterable of
    (chrom, pos1, reflen, {strain: 'alt'|'ref'|'unknown'}); founders:
    {letter: strain} ('' = the reference strain)."""
    iv = defaultdict(list)
    n_gap = n_indel = 0
    for c in contigs:
        if c not in lens:
            continue
        g = gaps(blocks.get(c, []), lens[c])
        iv[c].extend(g)
        n_gap += sum(e - s for s, e in g)
    for c, pos1, reflen, status in indels:
        bl = blocks.get(c)
        if not bl or c not in lens:
            continue
        p0 = pos1 - 1
        hs = founders_at(bl, p0)
        if hs is None:
            continue  # already masked as a gap
        if any(founders.get(h) and status.get(founders[h], "unknown") != "ref" for h in hs):
            iv[c].append((max(0, p0 - pad), min(lens[c], p0 + reflen + pad)))
            n_indel += 1
    return {c: merge(v) for c, v in iv.items()}, n_gap, n_indel


def read_indels(path, strains):
    import pysam
    vcf = pysam.VariantFile(path)
    have = [s for s in strains if s in vcf.header.samples]
    for rec in vcf:
        status = {}
        for s in have:
            gt = rec.samples[s]["GT"]
            if gt is None or None in gt:
                status[s] = "unknown"
            else:
                status[s] = "alt" if any(a and a > 0 for a in gt) else "ref"
        yield rec.chrom, rec.pos, len(rec.ref), status


def main(sm):
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sm.input.fai)}
    blocks, contigs = read_blocks(sm.input.haplotypes, sm.wildcards.gid)
    founders = dict(sm.params.founders)
    indels = []
    if sm.input.get("indels"):
        strains = [s for s in founders.values() if s]
        indels = read_indels(sm.input.indels, strains)
    mask, n_gap, n_indel = build_mask(blocks, contigs, lens, indels, founders, int(sm.params.pad))
    with open(sm.output.bed, "w") as out:
        for c in sorted(mask):
            for s, e in mask[c]:
                out.write(f"{c}\t{s}\t{e}\n")
    total = sum(e - s for v in mask.values() for s, e in v)
    with open(sm.log[0], "w") as log:
        print(f"{sm.wildcards.gid}: {n_gap} bp without a haplotype, {n_indel} founder indels "
              f"(+/- {sm.params.pad} bp); {total} bp masked", file=log)


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
