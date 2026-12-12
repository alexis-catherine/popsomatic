"""BED of soft-masked (lowercase) runs in a FASTA."""
import re

sm = snakemake  # noqa: F821
low = re.compile(r"[acgtn]+")


def flush(out, name, seq):
    if name is None:
        return
    s = "".join(seq)
    for m in low.finditer(s):
        out.write(f"{name}\t{m.start()}\t{m.end()}\n")


with open(sm.input[0]) as fa, open(sm.output[0], "w") as out:
    name, seq = None, []
    for line in fa:
        if line.startswith(">"):
            flush(out, name, seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip())
    flush(out, name, seq)
