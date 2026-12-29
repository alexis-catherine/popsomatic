"""Homozygous-alt sites of one genome seen in its own RNA-seq (#20).

The SNV pseudo-reference only holds germline variants known from the founder
catalogue (MGP, GBRS founders). A line or animal also carries hom-alt sites
missing from it: private variants, catalogue gaps, or wrong haplotype calls.
Mutect2 sees them as variants at AF ~1, and they sit next to true somatic
candidates, so the clustered-events filter removes those candidates.

This script pools the cohort pileup (results/cohort/.../counts.tsv.gz) over
the samples of one genome (the mice of a BXD or CC line; the tissues of a DO
animal) and keeps sites where the genome is plainly hom-alt:
  pooled depth >= min_depth, pooled alt fraction >= min_af, and
  every sample with >= min_sample_depth reads has alt fraction >= min_sample_af.
The ALT allele is the most-read non-REF allele. Output: a VCF with one
sample (the genome) at GT 1/1, ready for bcftools consensus onto the genome's
pseudo-reference (REF is the pseudo-reference base, since the pileup was run
against it), and a BED of the same sites for masking them out of callable
territory.
"""

import gzip
import sys
from collections import defaultdict


def _add_row(per, f):
    """Adds one query row (split on tabs) to per: {sample: {allele: depth}}."""
    ref, alt, sample, ad = f[2].upper(), f[3], f[4], f[5]
    alleles = [ref] + alt.split(",")
    depths = [int(x) if x not in (".", "") else 0 for x in ad.split(",")]
    d = per.setdefault(sample, defaultdict(int))
    for a, n in zip(alleles, depths):
        if a in ("<*>", "<NON_REF>", "*"):
            continue
        d[a.upper()] += n
    return ref


def iter_sites(lines, keep):
    """Streams lines of CHROM POS REF ALT SAMPLE AD ...; yields one
    ((chrom, pos), (ref, {sample: {allele: depth}})) per run of consecutive
    rows of the kept samples at the same position.

    The cohort pileup writes one bcftools record per position for all the
    BAMs of one calling reference, and all samples of a genome share that
    reference, so a genome's rows at a site are consecutive. Streaming keeps
    memory at one site instead of the whole genome (a few million sites of
    nested dicts took more than 8 GB on a 225-library cohort)."""
    key, ref, per = None, None, {}
    for line in lines:
        f = line.rstrip("\n").split("\t", 7)
        if len(f) < 6 or f[4] not in keep:
            continue
        k = (f[0], int(f[1]))
        if k != key:
            if key is not None:
                yield key, (ref, per)
            key, ref, per = k, None, {}
        ref = _add_row(per, f)
    if key is not None:
        yield key, (ref, per)


def parse_counts(lines, keep):
    """All sites of the kept samples at once (small inputs and tests):
    {(chrom, pos): (ref, {sample: {allele: depth}})}. Rows of one site need
    not be consecutive here."""
    sites = defaultdict(lambda: [None, {}])
    for line in lines:
        f = line.rstrip("\n").split("\t", 7)
        if len(f) < 6 or f[4] not in keep:
            continue
        rec = sites[(f[0], int(f[1]))]
        rec[0] = _add_row(rec[1], f)
    return sites


def call_sites(sites, min_depth=10, min_af=0.9, min_sample_depth=3, min_sample_af=0.75):
    """sites: a dict from parse_counts or the iter_sites stream. Returns a list
    of (chrom, pos, ref, alt, pooled_depth, pooled_af); also sets
    call_sites.n_sites to the number of sites seen."""
    out = []
    n_sites = 0
    items = sites.items() if isinstance(sites, dict) else sites
    for (chrom, pos), (ref, per) in items:
        n_sites += 1
        if ref is None or len(ref) != 1 or ref not in "ACGT":
            continue
        pooled = defaultdict(int)
        for d in per.values():
            for a, n in d.items():
                pooled[a] += n
        depth = sum(pooled.values())
        if depth < min_depth:
            continue
        alts = [(n, a) for a, n in pooled.items() if a != ref and len(a) == 1 and a in "ACGT"]
        if not alts:
            continue
        n_alt, alt = max(alts)
        if n_alt / depth < min_af:
            continue
        ok = True
        for d in per.values():
            sd = sum(d.values())
            if sd >= min_sample_depth and d.get(alt, 0) / sd < min_sample_af:
                ok = False
                break
        if ok:
            out.append((chrom, pos, ref, alt, depth, n_alt / depth))
    call_sites.n_sites = n_sites
    return out


def sort_key(contig_order):
    return lambda r: (contig_order.get(r[0], len(contig_order)), r[1])


def write_outputs(calls, gid, contigs, vcf_path, bed_path):
    order = {c: i for i, (c, _) in enumerate(contigs)}
    calls = sorted(calls, key=sort_key(order))
    with open(vcf_path, "w") as v:
        v.write("##fileformat=VCFv4.2\n")
        for c, ln in contigs:
            v.write(f"##contig=<ID={c},length={ln}>\n")
        v.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Pooled RNA depth">\n')
        v.write('##INFO=<ID=AF,Number=1,Type=Float,Description="Pooled RNA alt fraction">\n')
        v.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        v.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{gid}\n")
        for chrom, pos, ref, alt, dp, af in calls:
            v.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tDP={dp};AF={af:.3f}\tGT\t1/1\n")
    with open(bed_path, "w") as b:
        for chrom, pos, *_ in calls:
            b.write(f"{chrom}\t{pos - 1}\t{pos}\n")
    return len(calls)


def main(sm):
    keep = set(sm.params.samples)
    contigs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(sm.input.fai)]
    p = sm.params
    with gzip.open(sm.input.counts, "rt") as fh:
        calls = call_sites(iter_sites(fh, keep), p.min_depth, p.min_af,
                           p.min_sample_depth, p.min_sample_af)
    n = write_outputs(calls, sm.wildcards.gid, contigs, sm.output.vcf, sm.output.bed)
    with open(sm.log[0], "w") as log:
        log.write(f"{sm.wildcards.gid}: {len(keep)} samples, {call_sites.n_sites} pileup sites, "
                  f"{n} RNA hom-alt sites added to the calling reference\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
