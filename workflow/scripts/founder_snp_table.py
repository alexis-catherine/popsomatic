"""Founder SNP table for qtl2 SNP association: chrom pos ref alt and one 0/1
column per founder letter (1 = homozygous alt; the reference founder, e.g.
B = C57BL/6J, is always 0)."""
import gzip
import subprocess
import sys

sm = snakemake  # noqa: F821
founders = dict(sm.params.founders)
letters = list(founders)
names = [founders[k] for k in letters if founders[k]]
q = subprocess.run(["bcftools", "query", "-s", ",".join(names),
                    "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", sm.input.vcf],
                   check=True, capture_output=True, text=True).stdout
n = 0
with gzip.open(sm.output[0], "wt") as fh:
    fh.write("chrom\tpos\tref\talt\t" + "\t".join(letters) + "\n")
    for line in q.splitlines():
        f = line.split("\t")
        gts = dict(zip(names, f[4:]))
        vals = ["1" if founders[k] and gts.get(founders[k], "0/0").replace("|", "/") == "1/1" else "0"
                for k in letters]
        if "1" in vals:
            fh.write("\t".join(f[:4] + vals) + "\n")
            n += 1
with open(sm.log[0], "w") as lg:
    print(f"{n} founder SNPs", file=lg)
