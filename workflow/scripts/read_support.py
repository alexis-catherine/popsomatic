"""Masked read support for candidate SNVs of one sample.

Candidates are the sample's Mutect2 PASS SNVs plus its beta-binomial calls.
For each site, reads are counted once per fragment (mates de-duplicated),
skipping duplicates, secondary and QC-fail reads, MAPQ < min_mapq and base
quality < min_baseq. Supplementary records are counted: SplitNCigarReads
writes every exon block of a spliced read after the first as a supplementary
record, and samtools depth, bcftools mpileup and Mutect2 all count those. A base is masked when it lies within
end_mask bp of the end of its aligned block. Blocks end at read ends, soft
clips, deletions and (after SplitNCigarReads) splice junctions, so this
masks read ends and junction-adjacent bases in one rule.

Output columns: chrom pos ref alt depth alt_f alt_r ref_f ref_r
                alt_masked_out alt_median_dist alt_tx_plus alt_tx_minus context flank

alt_tx_plus / alt_tx_minus: alt-supporting fragments whose transcript of
origin is on the + / - strand, from the library strandedness (NA when the
library is unstranded). They resolve sites in overlapping antisense genes.

Speed: reads are taken from bam.fetch and placed on the site by one pass over
each CIGAR, not through the htslib pileup engine, which builds every column
from the first overlapping read's start and cost about 4 us per read at deep
sites (about 0.7 us now; counts are identical). Duplicate, secondary,
QC-fail and low-MAPQ reads are dropped on their flags first.
The log reports progress every 5 minutes (sites done / total) and lists the
sites that took 10 s or more, with their counted depth.
"""
import gzip
import statistics
import sys
import time

import pysam


def candidates(mutect_tsv, shearwater_tsv, sample):
    sites = set()
    with open(mutect_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(header, line.rstrip("\n").split("\t")))
            sites.add((d["chrom"], int(d["pos"]), d["ref"], d["alt"]))
    if not shearwater_tsv:  # shearwater.enabled: false
        return sorted(sites)
    with gzip.open(shearwater_tsv, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            d = dict(zip(header, line.rstrip("\n").split("\t")))
            if d.get("sample") == sample and d.get("call") == "TRUE":
                sites.add((d["chrom"], int(d["pos"]), d["ref"], d["alt"]))
    return sorted(sites)


def ref_blocks(aln):
    """Aligned blocks on the reference, [start, end). Consecutive M/=/X ops
    are one block, as in mask_block_ends; I, D, N, S and H end a block."""
    out, rpos, start = [], aln.reference_start, None
    for op, n in aln.cigartuples or []:
        if op in (0, 7, 8):
            if start is None:
                start = rpos
        elif start is not None:
            out.append((start, rpos))
            start = None
        if op in (0, 2, 3, 7, 8):  # consumes reference
            rpos += n
    if start is not None:
        out.append((start, rpos))
    return out


def block_distance(aln, pos0):
    for bs, be in ref_blocks(aln):
        if bs <= pos0 < be:
            return min(pos0 - bs, be - 1 - pos0)
    return -1


def tx_strand(aln, strandedness):
    """Transcript strand a fragment came from, or None if unstranded."""
    if strandedness not in ("forward", "reverse"):
        return None
    r1_plus = (not aln.is_reverse) if not aln.is_read2 else aln.is_reverse
    plus = r1_plus if strandedness == "forward" else not r1_plus
    return "+" if plus else "-"


def locate(aln, pos0):
    """Query position of reference base pos0 in aln and its distance to the
    nearest end of the aligned block holding it (as block_distance), or
    (None, -1) when the read has a deletion or splice gap there or does not
    reach it. One pass over the CIGAR: this replaces the htslib pileup
    engine, which cost about 4 us per read at deep sites."""
    qpos = 0
    rpos = aln.reference_start
    bstart = None   # reference start of the current block
    hit = None      # query position of pos0, once found
    for op, n in aln.cigartuples or []:
        if op in (0, 7, 8):  # M = X
            if bstart is None:
                bstart = rpos
            if hit is None and rpos <= pos0 < rpos + n:
                hit = qpos + pos0 - rpos
            qpos += n
            rpos += n
            continue
        if hit is not None:  # the block holding pos0 ends here
            return hit, min(pos0 - bstart, rpos - 1 - pos0)
        bstart = None
        if op in (1, 4):  # I S
            qpos += n
        elif op in (2, 3):  # D N
            if rpos <= pos0 < rpos + n:
                return None, -1
            rpos += n
    if hit is not None:
        return hit, min(pos0 - bstart, rpos - 1 - pos0)
    return None, -1


# unmapped, secondary, duplicate, QC-fail. Not supplementary (0x800): after
# SplitNCigarReads that flag marks the later exon blocks of spliced reads.
SKIP_FLAGS = 0x4 | 0x100 | 0x400 | 0x200


def site_reads(bam, chrom, pos0, mapq):
    for aln in bam.fetch(chrom, pos0, pos0 + 1):
        if not aln.flag & SKIP_FLAGS and aln.mapping_quality >= mapq:
            yield aln


def count_site(bam, chrom, pos, ref, alt, mapq, bq, end_mask, strandedness="unstranded"):
    """Fragment counts at one site, over every read overlapping it (no depth
    cap: the old pileup stopped at 1,000,000 reads)."""
    pos0 = pos - 1
    seen = set()
    masked_alt = set()  # fragments with the alt only inside the end mask
    c = dict(depth=0, alt_f=0, alt_r=0, ref_f=0, ref_r=0, alt_masked_out=0,
             alt_tx_plus=0, alt_tx_minus=0)
    dists = []
    for aln in site_reads(bam, chrom, pos0, mapq):
        name = aln.query_name
        if name in seen:
            continue  # the other mate of this fragment was already counted
        qpos, d = locate(aln, pos0)
        if qpos is None:
            continue
        base = aln.query_sequence[qpos].upper()
        # The end mask is tested before base quality: mask_block_ends has
        # already lowered BQ there, and masked alt reads are still counted.
        if d < end_mask:
            if base == alt:
                masked_alt.add(name)
            continue  # masked mate: leave the fragment open for its other mate
        if bq > 0:
            quals = aln.query_qualities
            if quals is not None and quals[qpos] < bq:
                continue
        seen.add(name)
        c["depth"] += 1
        strand = "r" if aln.is_reverse else "f"
        if base == alt:
            c["alt_" + strand] += 1
            dists.append(d)
            ts = tx_strand(aln, strandedness)
            if ts:
                c["alt_tx_plus" if ts == "+" else "alt_tx_minus"] += 1
        elif base == ref:
            c["ref_" + strand] += 1
    # fragments whose alt fell in the mask and that were not counted through
    # their other mate (a fragment-level count, like alt_f + alt_r)
    c["alt_masked_out"] = len(masked_alt - seen)
    c["alt_median_dist"] = statistics.median(dists) if dists else "NA"
    if strandedness not in ("forward", "reverse"):
        c["alt_tx_plus"] = c["alt_tx_minus"] = "NA"
    return c


def main(sm):
    bam = pysam.AlignmentFile(sm.input.bam)
    fa = pysam.FastaFile(sm.input.fa)
    sites = candidates(sm.input.mutect, sm.input.shearwater, sm.wildcards.sample)
    with open(sm.input.strandedness) as fh:
        fh.readline()
        strandedness = fh.readline().rstrip("\n").split("\t")[3]
    every = float(sm.params.get("progress_seconds", 300) or 300)
    log = sys.stderr
    n = len(sites)
    print(f"{n} candidate sites; strandedness {strandedness}", file=log, flush=True)
    cols = ["chrom", "pos", "ref", "alt", "depth", "alt_f", "alt_r", "ref_f", "ref_r",
            "alt_masked_out", "alt_median_dist", "alt_tx_plus", "alt_tx_minus", "context", "flank"]
    t0 = last = time.monotonic()
    slow = []
    with open(sm.output[0], "w") as out:
        out.write("\t".join(cols) + "\n")
        for i, (chrom, pos, ref, alt) in enumerate(sites, 1):
            ts = time.monotonic()
            c = count_site(bam, chrom, pos, ref, alt, int(sm.params.mapq), int(sm.params.bq),
                           int(sm.params.end_mask), strandedness)
            dt = time.monotonic() - ts
            if dt >= 10:
                slow.append((dt, chrom, pos, c["depth"]))
            start = max(0, pos - 2)
            ctx = fa.fetch(chrom, start, pos + 1).upper()
            if len(ctx) != 3:
                ctx = "NNN"
            # 21 bp reference window (pos-10..pos+10) for the APOBEC1 mooring check
            fl = fa.fetch(chrom, max(0, pos - 11), pos + 10).upper()
            if len(fl) != 21:
                fl = "N" * 21
            out.write("\t".join(map(str, [chrom, pos, ref, alt, c["depth"], c["alt_f"], c["alt_r"],
                                          c["ref_f"], c["ref_r"], c["alt_masked_out"],
                                          c["alt_median_dist"], c["alt_tx_plus"],
                                          c["alt_tx_minus"], ctx, fl])) + "\n")
            now = time.monotonic()
            if now - last >= every:
                last = now
                print(f"[{now - t0:.0f}s] {i}/{n} sites ({100 * i / n:.1f}%), at {chrom}:{pos}",
                      file=log, flush=True)
    print(f"done: {n} sites in {time.monotonic() - t0:.0f}s", file=log)
    slow.sort(reverse=True)
    print(f"{len(slow)} sites took >= 10 s (seconds, chrom, pos, counted depth):", file=log)
    for dt, chrom, pos, depth in slow[:50]:
        print(f"  slow\t{dt:.1f}\t{chrom}\t{pos}\t{depth}", file=log)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w", buffering=1) as lg:  # line-buffered: progress shows live
        sys.stderr = lg
        main(sm)
