"""Coverage of always-expressed genes, for the rate of early embryonic mosaics.

Read-only companion to a finished inbred run. Muyas et al. 2020 (Genome Med
12:49) count mosaics in genes expressed in >= 75% of samples and divide by
the gene length. This collects what that needs, on callable bases instead of
gene length:

  OUT/genes.tsv.gz     line, gene, exon bp, share of libraries with TPM >= 5
                       and >= 10 and mean depth >= 20 and >= 30
  OUT/shared.tsv       per animal and gene set: bases of the set, bases
                       callable in >= 2 tissues of that animal
  OUT/mosaics.tsv      the run's mosaics with the gene sets that hold them
  OUT/depths.tsv.gz    per animal, random shared callable bases with the depth
                       in each tissue (to simulate how many mosaics are missed)
  OUT/spikein.<line>.sites.tsv.gz   the run's planted mutations (copied)

Depth is counted as in rule callable_raw (samtools depth -s, same MAPQ and base
quality, duplicates left out). TPM here is depth-based: mean depth of a gene
over the sum of mean depths x 1e6; reads are not split between overlapping
genes. A gene set is per line and covers all its libraries except --exclude.
"""
import argparse
import csv
import glob
import gzip
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

SETS = ["TPM5", "TPM10", "COV20", "COV30"]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_bed(path):
    out = {}
    with open(path) as fh:
        for l in fh:
            f = l.split("\t", 3)
            if len(f) >= 3:
                out.setdefault(f[0], []).append((int(f[1]), int(f[2])))
    return {c: np.array(v, dtype=np.int64) for c, v in out.items()}


class Territory:
    """The territory BED's bases, numbered 0..n-1 in file order."""

    def __init__(self, path):
        self.chrom, self.n = {}, 0
        cur = None
        with open(path) as fh:
            rows = [l.split("\t")[:3] for l in fh if l.strip()]
        by = {}
        for c, s, e in rows:
            if c != cur and c in by:
                sys.exit(f"{path}: {c} is not in one block")
            cur = c
            by.setdefault(c, []).append((int(s), int(e)))
        for c, v in by.items():
            a = np.array(v, dtype=np.int64)
            if (a[1:, 0] < a[:-1, 1]).any():
                sys.exit(f"{path}: {c} is unsorted or overlapping")
            ln = a[:, 1] - a[:, 0]
            off = self.n + np.concatenate([[0], np.cumsum(ln)[:-1]])
            self.chrom[c] = (a[:, 0], a[:, 1], off)
            self.n += int(ln.sum())

    def rank(self, c, pos):
        """Number of territory bases before position pos (0-based) of c."""
        s, e, off = self.chrom[c]
        i = np.searchsorted(s, pos, side="right") - 1
        j = np.maximum(i, 0)
        r = off[j] + np.clip(pos - s[j], 0, e[j] - s[j])
        return np.where(i < 0, off[0], r)

    def spans(self, bed):
        """BED intervals -> (start, end) in territory numbering."""
        out = [np.stack([self.rank(c, v[:, 0]), self.rank(c, v[:, 1])], 1)
               for c, v in bed.items() if c in self.chrom]
        return np.concatenate(out) if out else np.zeros((0, 2), dtype=np.int64)

    def mask(self, spans):
        d = np.zeros(self.n + 1, dtype=np.int32)
        np.add.at(d, spans[:, 0], 1)
        np.add.at(d, spans[:, 1], -1)
        return np.cumsum(d[:-1]) > 0


def gene_exons(gtf):
    """gene_id -> (name, {chrom: merged exon array})"""
    ex, name = {}, {}
    gid, gnm = re.compile(r'gene_id "([^"]+)"'), re.compile(r'gene_name "([^"]+)"')
    op = gzip.open if gtf.endswith(".gz") else open
    with op(gtf, "rt") as fh:
        for l in fh:
            f = l.split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            g = gid.search(f[8])
            if not g:
                continue
            g = g.group(1)
            n = gnm.search(f[8])
            if n:
                name[g] = n.group(1)
            ex.setdefault(g, {}).setdefault(f[0], []).append((int(f[3]) - 1, int(f[4])))
    for g in ex:
        for c, v in ex[g].items():
            m = []
            for s, e in sorted(v):
                if m and s <= m[-1][1]:
                    m[-1][1] = max(m[-1][1], e)
                else:
                    m.append([s, e])
            ex[g][c] = np.array(m, dtype=np.int64)
    return ex, name


def depth_vector(bam, bed, n, mapq, bq):
    cmd = f"set -o pipefail; samtools depth -aa -s -Q {mapq} -q {bq} -b '{bed}' '{bam}' | cut -f3"
    r = subprocess.run(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if r.returncode:
        raise RuntimeError(f"{bam}: {r.stderr.decode()[-400:]}")
    v = np.fromstring(r.stdout, dtype=np.int32, sep="\n")
    if len(v) != n:
        raise RuntimeError(f"{bam}: {len(v)} bases from samtools depth, {n} in the territory")
    return v


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run", required=True)
    p.add_argument("--exclude", required=True, help="TSV with a sample column")
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--mapq", type=int, default=60)
    p.add_argument("--baseq", type=int, default=20)
    p.add_argument("--share", type=float, default=0.75)
    p.add_argument("--sites", type=int, default=3000)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = os.path.join(a.run, "results")
    drop = {r["sample"] for r in read_tsv(a.exclude)}
    sheet = [r for r in read_tsv(f"{R}/samples.resolved.tsv") if r["sample"] not in drop]
    need = [f"{R}/bam/{r['refs']}/{r['sample']}.bam" for r in sheet]
    need += [f"{R}/callable/{r['refs']}/{r['sample']}.bed" for r in sheet]
    miss = [f for f in need if not os.path.exists(f)]
    if miss:
        sys.exit(f"{len(miss)} files missing, e.g. {miss[:3]}")
    print(f"{len(sheet)} libraries ({len(drop)} on the exclusion list)", flush=True)
    rng = np.random.default_rng(1)
    gout = gzip.open(f"{a.out}/genes.tsv.gz", "wt")
    gout.write("line\tgene_id\tgene_name\texon_bp\tlibraries\t" + "\t".join("share_" + s for s in SETS) + "\n")
    dout = gzip.open(f"{a.out}/depths.tsv.gz", "wt")
    dout.write("animal\tline\tsite\ttissue\tsample\tdepth\tcallable\t" + "\t".join(SETS) + "\n")
    sout = open(f"{a.out}/shared.tsv", "w")
    sout.write("animal\tline\tn_tissues\tgene_set\tgenes\tset_bp\tshared_callable_bp\n")
    mout = open(f"{a.out}/mosaics.tsv", "w")
    mout.write("line\tanimal\tchrom\tpos\tref\talt\tprimary_eligible\tin_territory\t" + "\t".join(SETS) + "\n")
    for ref, line, cohort in sorted({(r["refs"], r["line"], r["cohort"]) for r in sheet}):
        sm = [r for r in sheet if r["line"] == line and r["refs"] == ref]
        bed = f"{R}/refs/{ref}/territory.bed"
        T = Territory(bed)
        ex, name = gene_exons(f"{R}/refs/{ref}/annotation.gtf")
        sp, own = [], []
        genes = []
        for g, e in ex.items():
            s = T.spans(e)
            s = s[s[:, 1] > s[:, 0]]
            if len(s):
                sp.append(s)
                own.append(np.full(len(s), len(genes)))
                genes.append(g)
        sp, own = np.concatenate(sp), np.concatenate(own)
        glen = np.bincount(own, weights=sp[:, 1] - sp[:, 0], minlength=len(genes))
        print(f"{line}: {len(sm)} libraries, {T.n:,} exon bases, {len(genes):,} genes", flush=True)

        # random bases that are callable in >= 2 tissues, chosen before the
        # depths are read so that each depth vector can be dropped at once
        animals = {}
        for r in sm:
            animals.setdefault(r["animal"], []).append(r)
        shared, pick, called = {}, {}, {}
        for an, rs in sorted(animals.items()):
            if len({r["tissue"] for r in rs}) < 2:
                continue
            k = np.zeros(T.n, dtype=np.uint8)
            cm = {}
            for r in rs:
                cm[r["sample"]] = T.mask(T.spans(read_bed(f"{R}/callable/{ref}/{r['sample']}.bed")))
                k += cm[r["sample"]]
            shared[an] = np.packbits(k >= 2)
            idx = np.flatnonzero(k >= 2)
            pick[an] = np.sort(rng.choice(idx, min(a.sites, len(idx)), replace=False)) if len(idx) else idx
            for s, m in cm.items():
                called[s] = m[pick[an]]

        def one(r):
            v = depth_vector(f"{R}/bam/{ref}/{r['sample']}.bam", bed, T.n, a.mapq, a.baseq)
            cs = np.concatenate([[0], np.cumsum(v, dtype=np.int64)])
            m = np.bincount(own, weights=cs[sp[:, 1]] - cs[sp[:, 0]], minlength=len(genes)) / glen
            tpm = m / max(m.sum(), 1e-9) * 1e6
            at = v[pick[r["animal"]]] if r["animal"] in pick else None
            return r, np.stack([tpm >= 5, tpm >= 10, m >= 20, m >= 30]), at

        tot, at, done = np.zeros((4, len(genes))), {}, 0
        with ThreadPoolExecutor(a.threads) as pool:
            for f in as_completed([pool.submit(one, r) for r in sm]):
                r, ok, d = f.result()
                tot += ok
                at[r["sample"]] = d
                done += 1
                if done % 10 == 0 or done == len(sm):
                    print(f"  {line}: depth read for {done} of {len(sm)} libraries", flush=True)
        frac = tot / len(sm)
        for i, g in enumerate(genes):
            gout.write(f"{line}\t{g}\t{name.get(g, '')}\t{int(glen[i])}\t{len(sm)}\t"
                       + "\t".join(f"{x:.3f}" for x in frac[:, i]) + "\n")
        masks = {"all": np.ones(T.n, dtype=bool)}
        ngen = {"all": len(genes)}
        for j, s in enumerate(SETS):
            keep = frac[j] >= a.share
            masks[s], ngen[s] = T.mask(sp[keep[own]]), int(keep.sum())
            print(f"  {line} {s}: {ngen[s]:,} genes, {int(masks[s].sum()):,} bases", flush=True)
        for an, pb in shared.items():
            b = np.unpackbits(pb, count=T.n).astype(bool)
            for s, m in masks.items():
                sout.write(f"{an}\t{line}\t{len({r['tissue'] for r in animals[an]})}\t{s}\t{ngen[s]}\t"
                           f"{int(m.sum())}\t{int((m & b).sum())}\n")
            inset = np.stack([masks[s][pick[an]] for s in SETS]).astype(int)
            for r in animals[an]:
                for i in range(len(pick[an])):
                    dout.write(f"{an}\t{line}\t{i}\t{r['tissue']}\t{r['sample']}\t{at[r['sample']][i]}\t"
                               f"{int(called[r['sample']][i])}\t" + "\t".join(map(str, inset[:, i])) + "\n")
        for r in read_tsv(f"{R}/mosaic/{ref}/{cohort}.mosaic.tsv"):
            c, pos = r["chrom"], int(r["pos"]) - 1
            hit, flags = False, [0] * 4
            if c in T.chrom:
                x, y = int(T.rank(c, np.array(pos))), int(T.rank(c, np.array(pos + 1)))
                hit = y > x
                if hit:
                    flags = [int(masks[s][x]) for s in SETS]
            mout.write("\t".join([line, r["animal"], c, r["pos"], r["ref"], r["alt"], r["primary_eligible"],
                                  str(int(hit))] + [str(f) for f in flags]) + "\n")
        src = f"{R}/spikein/{ref}/{cohort}.sites.tsv.gz"
        if os.path.exists(src):
            shutil.copyfile(src, f"{a.out}/spikein.{line}.sites.tsv.gz")
        else:
            print(f"  no {src}", flush=True)
    for f in (gout, dout, sout, mout):
        f.close()
    print("finished", flush=True)


if __name__ == "__main__":
    main()
