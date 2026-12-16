"""BXD line haplotypes from a GeneNetwork-style .geno file.

Format: '#' comments, '@key:value' metadata (@mat:B @pat:D @het:H @unk:U),
then a header 'Chr Locus cM Mb<...> BXD1 BXD2 ...'. Marker positions in the
column chosen by `pos_column` (default: first column starting with 'Mb') are
in Mb on `build`; when build != the common reference, positions are lifted
with the UCSC chain (CrossMap). Lines in the sample sheet are matched to
.geno columns by name. Lines with a fixed genotype (`fixed_lines`, e.g. the
parents B6 = B and DBA2J = D, F1s = H; GeneNetwork's BXD.geno has no parent
columns) get that genotype at every marker.

Outputs: alleleprobs.tsv.gz (unit marker chrom pos cM B D), haplotypes.tsv.
"""
import gzip
import subprocess
import sys
import tempfile
from collections import defaultdict

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from _haplo import blocks_from_markers

sm = snakemake  # noqa: F821
meta, header, rows = {}, None, []
with open(sm.input.geno) as fh:
    for line in fh:
        if line.startswith("#") or not line.strip():
            continue
        if line.startswith("@"):
            k, _, v = line[1:].strip().partition(":")
            meta[k] = v
            continue
        f = line.rstrip("\n").split("\t")
        if header is None:
            header = f
        else:
            rows.append(f)
mat, pat = meta.get("mat", "B"), meta.get("pat", "D")
het, unk = meta.get("het", "H"), meta.get("unk", "U")
pcol = sm.params.pos_column or next(h for h in header if h.lower().startswith("mb"))
ci, li, mi, pi = header.index("Chr"), header.index("Locus"), header.index("cM"), header.index(pcol)
fixed = {u: g for u, g in (sm.params.fixed or {}).items() if u not in header}
lines = [u for u in sm.params.units if u in header or u in fixed]
missing = sorted(set(sm.params.units) - set(lines))
if missing:
    sys.exit(f"lines not in the .geno file: {missing}")
markers = [(r[ci].replace("chr", ""), int(float(r[pi]) * 1e6), r[li], r[mi], r) for r in rows
           if r[pi] not in ("", "NA")]
if sm.params.lift:
    with tempfile.TemporaryDirectory() as td:
        bed = f"{td}/m.bed"
        with open(bed, "w") as out:
            for c, p, name, *_ in markers:
                out.write(f"chr{c}\t{p - 1}\t{p}\t{name}\n")
        subprocess.run(["CrossMap", "bed", sm.input.chain, bed, f"{td}/l.bed"], check=True)
        lifted = {}
        for l in open(f"{td}/l.bed"):
            f = l.split("\t")
            lifted[f[3].strip()] = (f[0].replace("chr", ""), int(f[2]))
    markers = [(lifted[n][0], lifted[n][1], n, cm, r) for c, p, n, cm, r in markers if n in lifted]
lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sm.input.fai)}
code = {mat: (1.0, 0.0), pat: (0.0, 1.0), het: (0.5, 0.5)}
call = {mat: (0, 0), pat: (1, 1), het: (0, 1)}
FOUND = [mat, pat]
with gzip.open(sm.output.alleleprobs, "wt") as ap, open(sm.output.haplotypes, "w") as hp:
    ap.write(f"unit\tmarker\tchrom\tpos\tcM\t{mat}\t{pat}\n")
    hp.write("unit\tchrom\tstart\tend\thap1\thap2\n")
    for u in lines:
        j = header.index(u) if u in header else None
        per = defaultdict(list)
        for c, p, name, cm, r in markers:
            g = r[j] if j is not None else fixed[u]
            if g in code:
                a, b = code[g]
                ap.write(f"{u}\t{name}\t{c}\t{p}\t{cm}\t{a}\t{b}\n")
            per[c].append((p, call.get(g)))
        for c, ms in per.items():
            ms.sort()
            for s, e, (x, y) in blocks_from_markers(ms, lens.get(c, ms[-1][0] + 1), gap=sm.params.breakpoint_gap):
                hp.write(f"{u}\t{c}\t{s}\t{e}\t{FOUND[x]}\t{FOUND[y]}\n")
