"""CDS table for dndscv::buildref from a popsomatic reference GTF.

One row per CDS segment of each protein-coding transcript with a complete
CDS (start codon to stop codon, length a multiple of 3), in the column layout
buildref expects: gene.id, gene.name, cds.id, chr, chr.coding.start,
chr.coding.end, cds.start, cds.end, length, strand (1 / -1). The stop codon
is included. buildref keeps the longest CDS per gene.
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(__file__))
from _gtf import read_gtf  # noqa: E402


def cds_rows(gtf, contig_re=None):
    segs = defaultdict(list)
    info = {}
    for chrom, s0, e, strand, feat, a in read_gtf(gtf, {"CDS", "stop_codon"}):
        if contig_re and not contig_re.match(chrom):
            continue
        t = a.get("transcript_id")
        if not t:
            continue
        if a.get("transcript_biotype", a.get("gene_biotype", "protein_coding")) != "protein_coding":
            continue
        segs[t].append((s0 + 1, e))
        info[t] = (a.get("gene_id", ""), a.get("gene_name") or a.get("gene_id", ""), chrom, strand)
    rows = []
    for t, iv in segs.items():
        gene_id, gene_name, chrom, strand = info[t]
        # merge the stop codon into the adjacent CDS segment
        iv = sorted(set(iv))
        merged = []
        for s, e in iv:
            if merged and s <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        length = sum(e - s + 1 for s, e in merged)
        if length % 3 or length < 6:
            continue
        order = merged if strand == "+" else merged[::-1]
        pos = 1
        for s, e in order:
            n = e - s + 1
            rows.append((gene_id, gene_name, t, chrom, s, e, pos, pos + n - 1, length,
                         1 if strand == "+" else -1))
            pos += n
    return rows


if "snakemake" in globals():
    import re
    sm = snakemake  # noqa: F821
    rows = cds_rows(sm.input.gtf, re.compile(sm.params.contigs_regex))
    with open(sm.output[0], "w") as fh:
        fh.write("gene.id\tgene.name\tcds.id\tchr\tchr.coding.start\tchr.coding.end\t"
                 "cds.start\tcds.end\tlength\tstrand\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
