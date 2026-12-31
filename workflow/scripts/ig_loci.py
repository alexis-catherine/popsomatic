"""Antibody (immunoglobulin) loci of one reference, end to end.

exclude.bed (territory.py) holds the IG_* and TR_* genes one by one. B cells
mutate their antibody loci on purpose, and transcription there also runs
through noncoding genes that lie between the IG genes (in GRCm39 Gm56536
between Ighm and Ighj4, Gm30211 over Igkj), so the whole loci are left out.
Strain assemblies need it more: there many IG genes are labelled
protein_coding.

A locus is a run of IG_* genes on one contig with no gap above `max_gap`,
holding at least one IG_C_gene: Igh, Igk and Igl. Lone IG pseudogenes elsewhere
in the genome stay excluded one by one. The loci are found in each
reference's own annotation, so no coordinates are lifted between assemblies.
T-cell receptor loci are not widened: T cells do not hypermutate.
Output BED: chrom, start, end (0-based half-open), sorted.
"""
import re
import sys


def gene_spans(records, keep):
    """{(chrom, gene_id): [start, end, biotype]} of IG_* genes, from any
    feature that names its gene (gffread GTFs have no gene records)."""
    genes = {}
    for chrom, s, e, _, _, a in records:
        bt = a.get("gene_biotype", a.get("gene_type", ""))
        if not bt.startswith("IG_") or not keep.match(chrom):
            continue
        g = genes.setdefault((chrom, a.get("gene_id") or a.get("transcript_id", ".")), [s, e, bt])
        g[0], g[1] = min(g[0], s), max(g[1], e)
    return genes


def find_loci(genes, max_gap):
    """[(chrom, start, end, n_genes)] of the runs that hold a constant gene."""
    runs = []
    for chrom, s, e, bt in sorted((c, s, e, bt) for (c, _), (s, e, bt) in genes.items()):
        if runs and runs[-1][0] == chrom and s - runs[-1][2] <= max_gap:
            r = runs[-1]
            r[2], r[3], r[4] = max(r[2], e), r[3] + 1, r[4] or bt == "IG_C_gene"
        else:
            runs.append([chrom, s, e, 1, bt == "IG_C_gene"])
    return [tuple(r[:4]) for r in runs if r[4]]


def main(sm):
    from _gtf import read_gtf
    genes = gene_spans(read_gtf(sm.input.gtf), re.compile(sm.params.contigs_regex))
    loci = find_loci(genes, sm.params.max_gap)
    with open(sm.output[0], "w") as fh:
        for c, s, e, _ in loci:
            fh.write(f"{c}\t{s}\t{e}\n")
    with open(sm.log[0], "w") as log:
        print(f"{len(genes)} IG genes; {len(loci)} antibody loci", file=log)
        for c, s, e, n in loci:
            print(f"  {c}:{s + 1}-{e}  {(e - s) / 1e6:.2f} Mb, {n} IG genes", file=log)
        if genes and len(loci) != 3:
            print("WARNING: expected 3 loci (Igh, Igk, Igl); check the annotation", file=log)


if "snakemake" in globals():
    sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
    main(snakemake)  # noqa: F821
