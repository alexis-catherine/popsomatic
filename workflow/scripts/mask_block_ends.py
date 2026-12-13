"""Lower base qualities near the ends of aligned blocks.

Every base within END_MASK bp of the end of an aligned block gets base
quality MASKQ (below every base-quality threshold in the workflow). Blocks
end at read ends, soft clips, insertions, deletions and splice junctions
(after SplitNCigarReads, junctions are clipped read ends). Because the mask
lives in the BAM, callable depth, candidate pileups, the joint count matrix,
Mutect2 and read support all see exactly the same bases, so the numerator
and the denominator of every rate use the same masking.
"""
import sys

import pysam

ALIGNED = {0, 7, 8}  # M, =, X
CONSUMES_QUERY = {0, 1, 4, 7, 8}


def query_blocks(aln):
    """Aligned blocks as query intervals [start, end). Consecutive M/=/X ops
    form one block (a mismatch in an =/X CIGAR is not a block end); any
    other op (I, D, N, S, H) ends the block."""
    out, qpos, start = [], 0, None
    for op, n in aln.cigartuples:
        if op in ALIGNED:
            if start is None:
                start = qpos
        elif start is not None:
            out.append((start, qpos))
            start = None
        if op in CONSUMES_QUERY:
            qpos += n
    if start is not None:
        out.append((start, qpos))
    return out


def mask_read(aln, end_mask, maskq):
    q = aln.query_qualities
    if q is None or aln.cigartuples is None:
        return
    for s, e in query_blocks(aln):
        # only the first and last end_mask bases of each block are touched
        for i in set(range(s, min(e, s + end_mask))) | set(range(max(s, e - end_mask), e)):
            if q[i] > maskq:
                q[i] = maskq
    aln.query_qualities = q


def main(inp, out, end_mask, maskq, threads):
    with pysam.AlignmentFile(inp, threads=threads) as src, \
         pysam.AlignmentFile(out, "wb", template=src, threads=threads) as dst:
        for aln in src:
            if not aln.is_unmapped:
                mask_read(aln, end_mask, maskq)
            dst.write(aln)
    pysam.index(out)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm.input.bam, sm.output.bam, int(sm.params.end_mask), int(sm.params.maskq), sm.threads)
