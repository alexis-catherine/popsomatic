"""Generate the tiny deterministic dataset in .test/data (run from repo root).

Two toy assemblies ("B6" and "CAST", the latter with 1% SNPs), a GTF per
assembly, and small paired-end FASTQs. Real enough for a full run: CI runs
the dry run and a full smoke run on it (with tests/shims/gatk standing in for
GATK, so Mutect2 itself is not exercised).
"""
import gzip
import random
from pathlib import Path

rng = random.Random(1)
out = Path(".test/data")
out.mkdir(parents=True, exist_ok=True)
CONTIGS = {"1": 20000, "2": 15000}
B = "ACGT"


def wrap(s, n=60):
    return "\n".join(s[i:i + n] for i in range(0, len(s), n))


b6 = {c: "".join(rng.choice(B) for _ in range(n)) for c, n in CONTIGS.items()}
# soft-mask one 300 bp "repeat" per contig
for c in b6:
    b6[c] = b6[c][:1000] + b6[c][1000:1300].lower() + b6[c][1300:]
cast = {}
for c, s in b6.items():
    s = list(s)
    for i in range(len(s)):
        if rng.random() < 0.01:
            s[i] = rng.choice([x for x in B if x != s[i].upper()])
    cast[c] = "".join(s)

genes = [("1", 2000, 2400, 3000, 3600, "+", "GeneA", "ENSMUST0000001"),
         ("1", 9000, 9500, 11000, 11800, "-", "GeneB", "ENSMUST0000002"),
         ("2", 4000, 4600, 6000, 6500, "+", "GeneC", "ENSMUST0000003")]
# CDS segments (length a multiple of 3), so SnpEff has coding effects to call
cds = {"GeneA": ((2100, 2400), (3000, 3400)),
       "GeneB": ((9200, 9500), (11000, 11700)),
       "GeneC": ((4100, 4600), (6000, 6299))}

for name, genome, strain in (("B6", b6, None), ("CAST", cast, "casteij")):
    with open(out / f"{name}.fa", "w") as fh:
        for c, s in genome.items():
            fh.write(f">{c}\n{wrap(s)}\n")
    with open(out / f"{name}.gtf", "w") as fh:
        for i, (c, s1, e1, s2, e2, st, gn, tid) in enumerate(genes):
            gid = f"G{i}"
            t = tid if strain is None else f"ENSCAST{i}"
            par = "" if strain is None else f' projection_parent_transcript "{tid}.1";'
            common = f'gene_id "{gid}"; gene_name "{gn}"; gene_biotype "protein_coding";'
            fh.write(f"{c}\ttest\tgene\t{s1}\t{e2}\t.\t{st}\t.\t{common}\n")
            fh.write(f'{c}\ttest\ttranscript\t{s1}\t{e2}\t.\t{st}\t.\t{common} transcript_id "{t}";{par}\n')
            for (s, e) in ((s1, e1), (s2, e2)):
                fh.write(f'{c}\ttest\texon\t{s}\t{e}\t.\t{st}\t.\t{common} transcript_id "{t}";{par}\n')
            for (s, e) in cds[gn]:
                fh.write(f'{c}\ttest\tCDS\t{s}\t{e}\t.\t{st}\t.\t{common} transcript_id "{t}";{par}\n')

COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def reads(genome, n, path1, path2, muts=()):
    """muts: (contig, 1-based pos, alt, fraction of fragments carrying it)."""
    with gzip.open(path1, "wt") as f1, gzip.open(path2, "wt") as f2:
        for k in range(n):
            c, s1, e1, s2, e2, *_ = rng.choice(genes)
            gpos = list(range(s1, e1 + 1)) + list(range(s2, e2 + 1))
            tx = genome[c][s1 - 1:e1] + genome[c][s2 - 1:e2]
            start = rng.randrange(0, len(tx) - 250)
            frag = list(tx[start:start + 250].upper())
            for mc, mp, alt, frac in muts:
                if mc == c and mp in gpos[start:start + 250] and rng.random() < frac:
                    frag[gpos.index(mp) - start] = alt
            frag = "".join(frag)
            r1, r2 = frag[:100], frag[-100:].translate(COMP)[::-1]
            q = "I" * 100
            f1.write(f"@r{k}/1\n{r1}\n+\n{q}\n")
            f2.write(f"@r{k}/2\n{r2}\n+\n{q}\n")


samples = [("B6_1", "B6m1", "B6"), ("B6_2", "B6m2", "B6"), ("B6_3", "B6m3", "B6"),
           ("CAST_1", "CASTm1", "CAST"), ("CAST_2", "CASTm2", "CAST"), ("CAST_3", "CASTm3", "CAST")]
with open(".test/config/samples.tsv", "w") as s, open(".test/config/units.tsv", "w") as u:
    s.write("sample\tanimal\tline\tmode\ttissue\tsex\tdiet\tpopulation\tgermline_vcf\n")
    u.write("sample\tunit\tlayout\tsrr\tfq1\tfq2\n")
    for sid, animal, line in samples:
        g = b6 if line == "B6" else cast
        p1, p2 = out / f"{sid}_R1.fastq.gz", out / f"{sid}_R2.fastq.gz"
        # one clonal somatic SNV per sample at a sample-specific exonic site
        # (GeneA exon 2 / GeneC exon 2), at ~25% of fragments
        i = int(sid[-1])
        site = ("1", 3100 + 37 * i) if line == "B6" else ("2", 6100 + 41 * i)
        ref_base = g[site[0]][site[1] - 1].upper()
        alt = "T" if ref_base != "T" else "C"
        reads(g, 2000, p1, p2, muts=[(site[0], site[1], alt, 0.25)])
        diet = "control" if sid.endswith(("1", "3")) else "HFHS"
        s.write(f"{sid}\t{animal}\t{line}\tinbred\tliver\tM\t{diet}\t\t\n")
        u.write(f"{sid}\tL1\tPE\t\tdata/{p1.name}\tdata/{p2.name}\n")
    # DO: three animals x two tissues, on the common reference (B6 toy genome)
    for animal in ("DO1", "DO2", "DO3"):
        for tissue in ("liver", "kidney"):
            sid = f"{animal}_{tissue}"
            p1, p2 = out / f"{sid}_R1.fastq.gz", out / f"{sid}_R2.fastq.gz"
            reads(b6, 2000, p1, p2)
            s.write(f"{sid}\t{animal}\tDO\tdo\t{tissue}\tF\tchow\tDO_test\t\n")
            u.write(f"{sid}\tL1\tPE\t\tdata/{p1.name}\tdata/{p2.name}\n")

# BXD: eight lines, one animal each, mosaics of B6 and "DBA" (the CAST toy
# genome stands in for DBA/2J). Founder SNPs (B6 vs DBA) as an MGP-style
# VCF, line genotypes as a GeneNetwork .geno file every 2 kb.
import subprocess
lines = [f"BXD{i}" for i in range(1, 9)]
MARK = 2000
geno = {}
for ln in lines:
    geno[ln] = {}
    for c, n in CONTIGS.items():
        bp = rng.randrange(MARK, n - MARK)
        first = rng.choice("BD")
        second = "D" if first == "B" else "B"
        geno[ln][c] = [(first if m < bp else second) for m in range(MARK // 2, n, MARK)]
with open(out / "BXD.geno", "w") as fh:
    fh.write("#toy BXD genotypes\n@name:BXD\n@type:riset\n@mat:B\n@pat:D\n@het:H\n@unk:U\n")
    fh.write("Chr\tLocus\tcM\tMb\t" + "\t".join(lines) + "\n")
    for c, n in CONTIGS.items():
        for k, m in enumerate(range(MARK // 2, n, MARK)):
            fh.write(f"{c}\tm{c}_{m}\t{m / 1000:.3f}\t{(m + 1) / 1e6:.6f}\t"
                     + "\t".join(geno[ln][c][k] for ln in lines) + "\n")
with open(out / "founders.vcf", "w") as fh:
    fh.write("##fileformat=VCFv4.2\n")
    for c, n in CONTIGS.items():
        fh.write(f"##contig=<ID={c},length={n}>\n")
    fh.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
    fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDBA_2J\n")
    for c in CONTIGS:
        for i, (a, b) in enumerate(zip(b6[c].upper(), cast[c].upper())):
            if a != b:
                fh.write(f"{c}\t{i + 1}\t.\t{a}\t{b}\t.\tPASS\t.\tGT\t1/1\n")
subprocess.run(["bcftools", "view", "-Oz", "-o", str(out / "founders.vcf.gz"), str(out / "founders.vcf")], check=True)
subprocess.run(["bcftools", "index", "-f", str(out / "founders.vcf.gz")], check=True)
(out / "founders.vcf").unlink()
with open(".test/config/samples.tsv", "a") as s, open(".test/config/units.tsv", "a") as u:
    for k, ln in enumerate(lines):
        mosaic = {}
        for c, n in CONTIGS.items():
            seq = []
            for m0 in range(0, n, MARK):
                src = b6 if geno[ln][c][min(m0 // MARK, len(geno[ln][c]) - 1)] == "B" else cast
                seq.append(src[c][m0:m0 + MARK])
            mosaic[c] = "".join(seq)
        sid = f"{ln}_liver"
        p1, p2 = out / f"{sid}_R1.fastq.gz", out / f"{sid}_R2.fastq.gz"
        # 1-3 planted somatic SNVs per line, so burden varies for the qtl2 test
        sites = [("1", 3240 + 23 * k), ("2", 6120 + 17 * k), ("1", 11200 + 19 * k)][: k % 3 + 1]
        muts = []
        for c, pos in sites:
            ref_base = mosaic[c][pos - 1].upper()
            muts.append((c, pos, "T" if ref_base != "T" else "C", 0.25))
        reads(mosaic, 2000, p1, p2, muts=muts)
        sex = "M" if k % 2 else "F"
        s.write(f"{sid}\t{ln}m1\t{ln}\tbxd\tliver\t{sex}\tchow\tBXD_test\t\n")
        u.write(f"{sid}\tL1\tPE\t\tdata/{p1.name}\tdata/{p2.name}\n")
print("test data written")
