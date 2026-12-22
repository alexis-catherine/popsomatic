"""Plant known SNVs into one sample's final BAM to measure recall.

Sites are drawn from the sample's final callable BED (the burden
denominator), at least `min_spacing` bp apart, away from the cohort's
candidate sites, with an A/C/G/T reference base and at least `min_depth`
reads passing the workflow's MAPQ and base-quality thresholds. A>G and T>C
changes are never planted, so the editing filters cannot confound recall.
Each site gets a target VAF from `vafs` (cycled). At each site, every
fragment (read name) independently carries the alt allele with probability
VAF, so mates agree. Bases are flipped only where the read shows the
reference base, and base qualities are left as they are (read-end masking
already applied stays applied).

Only reads near the sites are written (`window` bp either side), so the
spiked BAM stays small; callers are then run on those sites only.
This is BAM-level spiking: it measures caller and filter sensitivity at
the sample's real depth, error profile and masking. It does not capture
alignment bias against alt reads (a FASTQ-level spike would).

Outputs: spiked BAM (+ index), truth table, sites BED (for Mutect2 -L) and
sites TSV (chrom, 1-based pos, for bcftools -T).
"""
import random
import sys
import zlib

import pysam

ALT_CHOICES = {"A": "CT", "C": "AGT", "G": "ACT", "T": "AG"}  # never A>G or T>C


def read_bed(path):
    iv = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            c, s, e = line.split("\t")[:3]
            s, e = int(s), int(e)
            if e > s:
                iv.append((c, s, e))
    return iv


def read_sites(path):
    out = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1].isdigit():
                out.setdefault(p[0], []).append(int(p[1]) - 1)
    for c in out:
        out[c].sort()
    return out


def near(sorted_pos, p, d):
    import bisect
    i = bisect.bisect_left(sorted_pos, p - d)
    return i < len(sorted_pos) and sorted_pos[i] <= p + d


def usable(r, min_mapq):
    # Supplementary records are kept: SplitNCigarReads writes every exon block
    # of a spliced read after the first as one, and the callers count them.
    return not (r.is_unmapped or r.is_secondary or r.is_duplicate
                or r.mapping_quality < min_mapq)


def base_at(r, p):
    """Query index of reference position p in read r, or None."""
    for q, rp in r.get_aligned_pairs(matches_only=True):
        if rp == p:
            return q
        if rp > p:
            return None
    return None


def site_depth(bam, c, p, min_mapq, min_bq):
    n = 0
    for r in bam.fetch(c, p, p + 1):
        if not usable(r, min_mapq):
            continue
        q = base_at(r, p)
        if q is not None and r.query_qualities[q] >= min_bq:
            n += 1
    return n


def choose_sites(callable_iv, cand, fa, bam, n_sites, vafs, min_spacing, min_depth,
                 min_mapq, min_bq, rng, log):
    total = sum(e - s for _, s, e in callable_iv)
    if not total:
        return []
    cum, acc = [], 0
    for c, s, e in callable_iv:
        acc += e - s
        cum.append(acc)
    import bisect
    chosen, by_chrom = [], {}
    tries = 0
    while len(chosen) < n_sites and tries < n_sites * 200:
        tries += 1
        x = rng.randrange(total)
        i = bisect.bisect_right(cum, x)
        c, s, e = callable_iv[i]
        p = s + (x - (cum[i - 1] if i else 0))
        if near(by_chrom.get(c, []), p, min_spacing) or near(cand.get(c, []), p, 5):
            continue
        ref = fa.fetch(c, p, p + 1).upper()
        if ref not in ALT_CHOICES:
            continue
        d = site_depth(bam, c, p, min_mapq, min_bq)
        if d < min_depth:
            continue
        alt = rng.choice(ALT_CHOICES[ref])
        vaf = vafs[len(chosen) % len(vafs)]
        chosen.append((c, p, ref, alt, vaf, d))
        bisect.insort(by_chrom.setdefault(c, []), p)
    log.write(f"{len(chosen)} sites chosen of {n_sites} requested ({tries} draws, "
              f"{total} callable bp)\n")
    return chosen


def main(sm):
    log = open(sm.log[0], "w")
    p = sm.params
    seed = int(p.seed) ^ zlib.crc32(sm.wildcards.sample.encode())
    rng = random.Random(seed)
    fa = pysam.FastaFile(sm.input.fa)
    bam = pysam.AlignmentFile(sm.input.bam)
    sites = choose_sites(read_bed(sm.input.callable), read_sites(sm.input.candidates), fa, bam,
                         int(p.n_sites), [float(v) for v in p.vafs], int(p.min_spacing),
                         int(p.min_depth), int(p.min_mapq), int(p.min_bq), rng, log)
    sites.sort()
    edits = {}  # (query_name, is_read1, reference_start) -> list of (qpos, base)
    truth = []
    for c, pos, ref, alt, vaf, d in sites:
        srng = random.Random(seed ^ zlib.crc32(f"{c}:{pos}".encode()))
        frag_alt = {}
        n_alt_reads = 0
        for r in bam.fetch(c, pos, pos + 1):
            if r.is_unmapped or r.is_secondary:
                continue
            q = base_at(r, pos)
            if q is None:
                continue
            if r.query_name not in frag_alt:
                frag_alt[r.query_name] = srng.random() < vaf
            if frag_alt[r.query_name] and r.query_sequence[q].upper() == ref:
                edits.setdefault((r.query_name, r.is_read1, r.reference_start), []).append((q, alt))
                n_alt_reads += 1
        truth.append((sm.wildcards.sample, c, pos + 1, ref, alt, vaf, d,
                      sum(frag_alt.values()), len(frag_alt), n_alt_reads))

    w = int(p.window)
    tmp = sm.output.bam + ".unsorted.bam"
    seen = set()
    with pysam.AlignmentFile(tmp, "wb", template=bam) as out:
        for c, pos, *_ in sites:
            for r in bam.fetch(c, max(0, pos - w), pos + w + 1):
                key = (r.query_name, r.flag, r.reference_start)
                if key in seen:
                    continue
                seen.add(key)
                e = edits.get((r.query_name, r.is_read1, r.reference_start))
                if e:
                    quals = r.query_qualities
                    seq = list(r.query_sequence)
                    for q, b in e:
                        seq[q] = b
                    r.query_sequence = "".join(seq)
                    r.query_qualities = quals
                out.write(r)
    pysam.sort("-o", sm.output.bam, tmp)
    pysam.index(sm.output.bam)
    import os
    os.remove(tmp)

    with open(sm.output.truth, "w") as t:
        t.write("sample\tchrom\tpos\tref\talt\tvaf_target\tdepth\talt_fragments\tfragments\talt_reads\n")
        for row in truth:
            t.write("\t".join(map(str, row)) + "\n")
    with open(sm.output.bed, "w") as b, open(sm.output.sites, "w") as s:
        for c, pos, *_ in sites:
            b.write(f"{c}\t{pos}\t{pos + 1}\n")
            s.write(f"{c}\t{pos + 1}\n")
        if not sites:
            # Mutect2 -L needs a non-empty interval list; this one is never scored
            first = fa.references[0]
            b.write(f"{first}\t0\t1\n")
    log.close()


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
