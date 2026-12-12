"""Windows of an assembly identical by descent (IBD) with B6.

Aligns the whole query assembly to the B6 reference with minimap2 (asm5,
--cs off, -c for base-level de:f divergence), then for each window of the
query's primary contigs computes the aligned fraction (primary alignments,
MAPQ >= 30) and the alignment-length-weighted divergence. Windows with
aligned_frac >= min_frac and divergence <= max_div are IBD; adjacent IBD
windows are merged. For the B6 reference itself every primary contig is IBD.
"""
import gzip
import re
import subprocess
import sys

sm = snakemake  # noqa: F821
log = open(sm.log[0], "w")
contig_re = re.compile(sm.params.contigs_regex)
lens = {}
for line in open(sm.input.qfai):
    c, n = line.split("\t")[:2]
    if contig_re.match(c):
        lens[c] = int(n)

if sm.params.is_b6:
    with open(sm.output.bed, "w") as out:
        for c, n in lens.items():
            out.write(f"{c}\t0\t{n}\n")
    gzip.open(sm.output.paf, "wt").close()
    print("reference is B6: all primary contigs IBD", file=log)
    sys.exit(0)

W = int(sm.params.window)
aligned = {c: [0] * (n // W + 1) for c, n in lens.items()}
divsum = {c: [0.0] * (n // W + 1) for c, n in lens.items()}

cmd = ["minimap2", "-x", "asm5", "-c", "--secondary=no", "-t", str(sm.threads),
       sm.input.target, sm.input.query]
print(" ".join(cmd), file=log, flush=True)
proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=log, text=True)
with gzip.open(sm.output.paf, "wt") as paf:
    for line in proc.stdout:
        paf.write(line)
        f = line.rstrip("\n").split("\t")
        q, qs, qe, mapq = f[0], int(f[2]), int(f[3]), int(f[11])
        tags = dict(t.split(":", 2)[0::2] for t in f[12:])
        if q not in lens or mapq < 30 or tags.get("tp", "P") != "P":
            continue
        de = float(tags.get("de", "1"))
        for w in range(qs // W, (qe - 1) // W + 1):
            ov = min(qe, (w + 1) * W) - max(qs, w * W)
            if ov > 0:
                aligned[q][w] += ov
                divsum[q][w] += ov * de
if proc.wait() != 0:
    sys.exit("minimap2 failed")

n_ibd = 0
with open(sm.output.bed, "w") as out:
    for c, n in lens.items():
        run = None
        for w in range(len(aligned[c])):
            ws, we = w * W, min(n, (w + 1) * W)
            a = min(aligned[c][w], we - ws)
            ok = (we > ws and a / (we - ws) >= sm.params.min_frac
                  and divsum[c][w] / max(aligned[c][w], 1) <= sm.params.max_div)
            if ok:
                n_ibd += we - ws
                run = [ws, we] if run is None else [run[0], we]
            elif run:
                out.write(f"{c}\t{run[0]}\t{run[1]}\n")
                run = None
        if run:
            out.write(f"{c}\t{run[0]}\t{run[1]}\n")
print(f"IBD bp: {n_ibd} of {sum(lens.values())}", file=log)
