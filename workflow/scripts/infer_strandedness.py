"""Infer library strandedness from reads over single-strand genes.

For up to MAX_READS primary, unique, non-duplicate reads in genes that do not
overlap a gene on the other strand, count how often read 1 (or the single
read) maps to the gene's strand. Output one line:
  sample  frac_r1_sense  n_reads  strandedness(forward|reverse|unstranded)  paired_frac
paired_frac = share of those reads that come from read pairs (measured
layout; single-end stranded libraries get no two-strand read test).
forward: read 1 = transcript strand; reverse: read 1 = antisense (dUTP,
KAPA/Illumina stranded mRNA).
"""
import pysam

MAX_READS = 200_000


def main(sm):
    genes = []
    for line in open(sm.input.genes):
        f = line.rstrip("\n").split("\t")
        genes.append((f[0], int(f[1]), int(f[2]), f[5]))
    genes.sort()
    # keep genes with no opposite-strand overlap
    clean = []
    for i, (c, s, e, st) in enumerate(genes):
        bad = False
        for j in (i - 1, i + 1):
            if 0 <= j < len(genes):
                c2, s2, e2, st2 = genes[j]
                if c2 == c and s2 < e and s < e2 and st2 != st:
                    bad = True
        if not bad and st in "+-":
            clean.append((c, s, e, st))
    bam = pysam.AlignmentFile(sm.input.bam)
    sense = n = paired = 0
    for c, s, e, st in clean:
        if c not in bam.references:
            continue
        for aln in bam.fetch(c, s, e):
            if (aln.is_secondary or aln.is_supplementary or aln.is_duplicate
                    or aln.mapping_quality < sm.params.mapq or aln.is_read2):
                continue
            paired += aln.is_paired
            plus = not aln.is_reverse
            sense += (plus == (st == "+"))
            n += 1
            if n >= MAX_READS:
                break
        if n >= MAX_READS:
            break
    frac = sense / n if n else 0.5
    call = "forward" if frac >= 0.8 else "reverse" if frac <= 0.2 else "unstranded"
    forced = sm.params.forced
    if forced in ("forward", "reverse", "unstranded"):
        call = forced
    with open(sm.output[0], "w") as out:
        out.write("sample\tfrac_r1_sense\tn_reads\tstrandedness\tpaired_frac\n")
        out.write(f"{sm.wildcards.sample}\t{frac:.4f}\t{n}\t{call}\t{paired / n if n else 0.0:.4f}\n")


if __name__ == "__main__":
    main(snakemake)  # noqa: F821
