"""Exon territory, gene strand table, exclusions, shared territory and chunks.

Outputs (all BED, 0-based half-open, sorted, merged where noted):
  territory.bed         merged exons on primary contigs
  genes.bed             chrom start end gene_id gene_name strand biotype
  exclude.bed           IG_*/TR_* genes plus the user exclude BED (merged)
  utr3.bed              3' UTRs (BED6 with strand): exon parts past the last CDS base of each
                        coding transcript (works for Ensembl, GENCODE and
                        gffread GTFs, which name UTR features differently)
  shared_territory.bed  merged exons of transcripts whose GRCm39 parent is
                        annotated in every reference
  ibd_b6_territory.bed  shared territory inside IBD-with-B6 windows (the
                        "ibd" sensitivity set; empty when the check is off)
With an empty GTF (annotation method none) the territory is every primary
contig end to end.
  chunks/NNNN.bed       territory split into balanced chunks for scattering
"""
import re
import sys

sys.path.insert(0, snakemake.scriptdir)  # noqa: F821
from _gtf import read_gtf, parent_id

sm = snakemake  # noqa: F821
contig_re = re.compile(sm.params.contigs_regex)
order = [l.split("\t")[0] for l in open(sm.input.fai)]
rank = {c: i for i, c in enumerate(order)}
keep = [c for c in order if contig_re.match(c)]
keep_set = set(keep)
shared_ids = {l.strip() for l in open(sm.input.shared) if l.strip()}
log = open(sm.log[0], "w")


def merge(iv):
    iv = sorted(iv, key=lambda x: (rank.get(x[0], 1e9), x[1], x[2]))
    out = []
    for c, s, e in iv:
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return out


def write_bed(path, rows):
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


exons, shared, genes, excl = [], [], [], []
tx_exons, tx_cds = {}, {}  # transcript_id -> exons / [cds_min, cds_max], for 3' UTRs
tx_genes = {}  # gene_id -> [chrom, start, end, name, strand, biotype], from transcripts
for chrom, s, e, strand, feat, a in read_gtf(sm.input.gtf, {"exon", "gene", "transcript", "CDS", "stop_codon"}):
    if chrom not in keep_set:
        continue
    bt = a.get("gene_biotype", a.get("gene_type", "")) or "."
    if feat == "gene":
        genes.append((chrom, s, e, a.get("gene_id", "."), a.get("gene_name", "."), strand, bt))
        continue
    if feat == "transcript":
        # gffread -T (Liftoff path) writes no gene lines: rebuild genes from transcripts.
        gid = a.get("gene_id") or a.get("transcript_id", ".")
        g = tx_genes.setdefault(gid, [chrom, s, e, a.get("gene_name", gid), strand, bt])
        g[1], g[2] = min(g[1], s), max(g[2], e)
        continue
    tid = a.get("transcript_id")
    if feat in ("CDS", "stop_codon"):  # Ensembl/GENCODE CDS excludes the stop codon
        if tid:
            cd = tx_cds.setdefault(tid, [s, e])
            cd[0], cd[1] = min(cd[0], s), max(cd[1], e)
        continue
    if tid:
        tx_exons.setdefault(tid, []).append((chrom, s, e, strand))
    exons.append((chrom, s, e))
    if not shared_ids or parent_id(a) in shared_ids:
        shared.append((chrom, s, e))
if not genes and tx_genes:
    print(f"no gene records: built {len(tx_genes)} genes from transcript records", file=log)
    genes = [(c, s, e, gid, n, st, bt) for gid, (c, s, e, n, st, bt) in tx_genes.items()]
if not genes:
    print("WARNING: no gene or transcript records; strand-aware classes fall back to '.'", file=log)
for c, s, e, gid, n, st, bt in genes:
    if bt.startswith("IG_") or bt.startswith("TR_"):
        excl.append((c, s, e))

utr3 = []
for tid, (cmin, cmax) in tx_cds.items():
    for c, s, e, st in tx_exons.get(tid, []):
        if st == "+" and e > cmax:
            utr3.append((c, max(s, cmax), e, "+"))
        elif st == "-" and s < cmin:
            utr3.append((c, s, min(e, cmin), "-"))

if sm.params.user_exclude:
    for l in open(sm.params.user_exclude):
        f = l.split("\t")
        if len(f) >= 3 and not l.startswith(("#", "track")) and f[0] in keep_set:
            excl.append((f[0], int(f[1]), int(f[2])))

if not exons and not genes:
    print("no annotation: territory = whole primary contigs", file=log)
    lens = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(sm.input.fai)}
    exons = [(c, 0, lens[c]) for c in keep]
    shared = list(exons)
terr = merge(exons)
write_bed(sm.output.exons, terr)
shared_m = merge(shared)
write_bed(sm.output.shared, shared_m)


def intersect(a, b):
    """Intersection of two merged, sorted interval lists (two-pointer sweep)."""
    out, i, j = [], 0, 0
    key = lambda iv: (rank.get(iv[0], 1e9), iv[1])
    while i < len(a) and j < len(b):
        (ca, sa, ea), (cb, sb, eb) = a[i], b[j]
        if ca != cb:
            if key(a[i]) < key(b[j]):
                i += 1
            else:
                j += 1
            continue
        s0, e0 = max(sa, sb), min(ea, eb)
        if s0 < e0:
            out.append([ca, s0, e0])
        if ea < eb:
            i += 1
        else:
            j += 1
    return out


ibd_paths = sm.input.ibd if isinstance(sm.input.ibd, list) else [sm.input.ibd]
ibd = []
for path in ibd_paths:
    for l in open(path):
        f = l.split("\t")
        if len(f) >= 3 and f[0] in keep_set:
            ibd.append((f[0], int(f[1]), int(f[2])))
write_bed(sm.output.ibd_set, intersect(shared_m, merge(ibd)) if ibd else [])
# 3' UTRs keep their strand (BED6, merged per strand) so an antisense gene's
# UTR does not flag a site whose transcript strand is known.
utr3_rows = []
for st in ("+", "-"):
    utr3_rows += [(c, s, e, "utr3", 0, st) for c, s, e in merge([u[:3] for u in utr3 if u[3] == st])]
utr3_rows.sort(key=lambda x: (rank.get(x[0], 1e9), x[1], x[2]))
write_bed(sm.output.utr3, utr3_rows)
write_bed(sm.output.exclude, merge(excl))
genes.sort(key=lambda x: (rank[x[0]], x[1], x[2]))
write_bed(sm.output.genes, genes)
print(f"contigs kept: {len(keep)}; territory intervals {len(terr)}, "
      f"bp {sum(e - s for _, s, e in terr)}; genes {len(genes)}; excluded {len(excl)}", file=log)

# Balanced chunks by bp. Large intervals are split until there are at least
# as many pieces as chunks, so that no chunk is empty (Mutect2 needs >= 1
# interval). Splitting affects only the chunk files, not territory.bed.
n = len(sm.output.chunks)
pieces = [list(iv) for iv in terr]
while 0 < len(pieces) < n:
    k = max(range(len(pieces)), key=lambda j: pieces[j][2] - pieces[j][1])
    c, s0, e0 = pieces[k]
    if e0 - s0 < 2:
        break
    mid = (s0 + e0) // 2
    pieces[k:k + 1] = [[c, s0, mid], [c, mid, e0]]
total = sum(e - s for _, s, e in pieces) or 1
target = total / n
chunks = [[] for _ in range(n)]
i, acc = 0, 0
for k, iv in enumerate(pieces):
    left = len(pieces) - k
    if chunks[i] and i < n - 1 and (acc >= target * (i + 1) or left <= n - 1 - i):
        i += 1
    chunks[i].append(iv)
    acc += iv[2] - iv[1]
if any(not ch for ch in chunks):
    print("WARNING: some scatter chunks are empty; lower scatter_count", file=log)
for path, rows in zip(sm.output.chunks, chunks):
    write_bed(path, rows)
