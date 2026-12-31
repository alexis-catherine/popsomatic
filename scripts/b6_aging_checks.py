#!/usr/bin/env python3
"""Checks for the B6 aging pilot that its result tables cannot answer.

Read-only on the run: opens BAMs, the genome and the cohort count matrix under
--results and writes only to --out. No Snakemake. Needs pysam and numpy, and
contamination_check.py in the same directory (its counting code is reused).

libraries.tsv, one row per library:
  1. Contamination by another mouse strain. At transversions where C57BL/6NJ
     has the reference base and an MGP strain T is homozygous for another one,
     the depth-capped share of reads with T's base ({T}_frac). `noise` is the
     share of the one other transversion at the same sites (sequencing error).
     Laboratory strains share alleles, so read the highest strain, not each.
     Mixing between two B6 mice of the same sex cannot be seen.
  2. RNA damage: oxo_excess = rate(sense G>T) - rate(sense C>A).
  3. Sex from the reads: Xist and four Y genes, reads per million.
recurrence.tsv: does the panel of normals (alt reads in >= 2 animals) remove
  more from old mice? Site-alleles by class and by number of old and young
  carriers. `candidate` = in at least one library the allele looks like a call
  (>= 3 alt reads, both strands, VAF 0.07-0.35, depth >= 10).
blocked_candidates.tsv.gz: the candidates with 2 to 4 carriers, for lookup.
"""
import argparse
import csv
import gzip
import itertools
import os
import random
import subprocess
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np
import pysam

import contamination_check as cc

STRAINS = ["129S1_SvImJ", "DBA_2J", "A_J", "BALB_cJ", "FVB_NJ", "NOD_ShiLtJ", "NZO_HlLtJ", "CAST_EiJ", "PWK_PhJ", "WSB_EiJ"]
OWN = "C57BL_6NJ"
XIST = [("X", 102503971, 102537573)]
YGENES = [("Y", 897568, 956786), ("Y", 1008408, 1047462), ("Y", 1096854, 1245759), ("Y", 1260714, 1286663)]
MAX_CARRIERS = 6


def scan(task):
    vcf, chrom, regions, strains = task
    vf = pysam.VariantFile(vcf)
    vf.subset_samples(strains + [OWN])
    out = []
    if chrom not in vf.header.contigs:
        return out
    for s, e in regions:
        for r in vf.fetch(chrom, s, e):
            if r.start < s or len(r.ref) != 1 or not r.alts or len(r.alts) != 1 or r.alts[0] not in cc.B:
                continue
            if cc.TRANSITION.get(r.ref, r.alts[0]) == r.alts[0] or r.samples[OWN].get("GT") != (0, 0):
                continue
            has = tuple(t for t in strains if r.samples[t].get("GT") == (1, 1) and
                        (r.samples[t].get("FI") if "FI" in r.format else 1) != 0)
            if has:
                out.append((chrom, r.start, r.ref, r.alts[0], has))
    return out


def markers(a, strains):
    reg = cc.covered_regions(f"{a.results}/cohort/{a.ref}/inbred-B6/animal_coverage.bed", a.min_animals)
    # a sample of the covered regions is enough: --max-markers per strain are kept
    with Pool(min(a.threads, 6)) as pool:
        found = [m for part in pool.imap_unordered(scan, [(a.vcf, c, r, strains) for c, r in sorted(reg.items())])
                 for m in part]
    found.sort()
    random.Random(1).shuffle(found)
    n, keep = Counter(), []
    for m in found:
        if any(n[t] < a.max_markers for t in m[4]):
            keep.append(m)
            n.update(m[4])
    cc.log(f"{len(found)} markers in covered bases, {len(keep)} kept: {dict(n)}")
    return sorted(keep)


def sex_reads(bam):
    with pysam.AlignmentFile(bam) as b:
        total = max(b.mapped, 1)
        ok = lambda r: not r.flag & 0x704 and r.mapping_quality >= 60
        return [1e6 * sum(b.count(c, s, e, read_callback=ok) for c, s, e in g if c in b.references) / total
                for g in (XIST, YGENES)]


def one_library(task):
    return cc.score_library(task[:7]), sex_reads(task[2])


def libraries(a, meta):
    strains = [t for t in STRAINS if t in set(pysam.VariantFile(a.vcf).header.samples)]
    marks = markers(a, strains)
    if not marks:
        sys.exit("no markers: do the VCF and the genome use the same chromosome names?")
    has = {(c, p): h for c, p, _, _, h in marks}
    mk = [(c, p, "ALT", {"B6": r, "ALT": x}) for c, p, r, x, _ in marks]
    jobs = [(s, "B6", f"{a.results}/bam/{a.ref}/{s}.bam", f"{a.results}/refs/{a.ref}/genome.fa", mk, a.mapq, a.bq)
            for s in meta]
    jobs = [j for j in jobs if os.path.exists(j[2]) or cc.log(f"WARNING: no BAM for {j[0]}")]
    done = []
    with Pool(a.threads) as pool:
        for r in pool.imap_unordered(one_library, jobs):
            done.append(r)
            if len(done) % 20 == 0 or len(done) == len(jobs):
                cc.log(f"scored {len(done)} of {len(jobs)} libraries")
    bad = cc.bad_sites([d[0] for d in done])
    cc.log(f"{len(bad)} marker sites dropped (allele common in these B6 mice)")
    recs = []
    for (s, line, sites, mism, cov), (xist, y) in done:
        m = meta[s]
        r = {"sample": s, "tissue": m["tissue"], "age": m["age"], "sex": m["sex"], "xist_rpm": f"{xist:.3f}", "y_rpm": f"{y:.3f}"}
        st = [x for x in sites if (x[3], x[4]) not in cc.DAMAGE and (line, x[1], x[2]) not in bad]
        r["sites"], best = len(st), (-1.0, "")
        r["noise"] = f"{cc.weighted(st)[1]:.6f}" if st else ""
        for t in strains:
            z = [x for x in st if t in has[x[1], x[2]]]
            f = cc.weighted(z)[0] if z else None
            r[f"{t}_frac"] = "" if f is None else f"{f:.6f}"
            best = max(best, (f if f is not None else -1.0, t))
        r["top_source"], r["top_frac"] = best[1], f"{best[0]:.6f}"
        rate = lambda x, y: mism[cc.B.index(x), cc.B.index(y)] / max(cov[cc.B.index(x)], 1)
        # score_library assumes read 1 antisense; these libraries are the other way round
        sign = -1 if m["strandedness"] == "forward" else 1
        r["oxo_excess"] = f"{sign * (rate('G', 'T') - rate('C', 'A')):.3e}"
        recs.append(r)
    recs.sort(key=lambda r: -float(r["top_frac"]))
    cc.write(f"{a.out}/libraries.tsv", recs)


AWK = r'''BEGIN{FS=OFS="\t"} {n=split($6,d,","); for(i=2;i<=n;i++) if(d[i]>=2){print; next}}'''


def recurrence(a, meta):
    path = f"{a.results}/cohort/{a.ref}/inbred-B6/counts.tsv.gz"
    age = {s: m["age"] for s, m in meta.items()}
    animal = {s: m["animal"] for s, m in meta.items()}
    zc = subprocess.Popen(["gzip", "-dc", path], stdout=subprocess.PIPE)
    aw = subprocess.Popen(["awk", AWK], stdin=zc.stdout, stdout=subprocess.PIPE, text=True)
    zc.stdout.close()
    tally, seen = Counter(), 0
    out = gzip.open(f"{a.out}/blocked_candidates.tsv.gz", "wt")
    out.write("chrom\tpos\tref\talt\tn_old\tn_young\tlibraries\n")
    rows = (l.rstrip("\n").split("\t") for l in aw.stdout)
    for (chrom, pos, ref), grp in itertools.groupby(rows, key=lambda f: (f[0], f[1], f[2])):
        seen += 1
        if seen % 2000000 == 0:
            cc.log(f"{seen} sites read, at {chrom}:{pos}")
        al = defaultdict(list)
        for f in grp:
            if f[4] not in animal:
                sys.exit(f"library {f[4]} of the count matrix is not in the sample sheet")
            ad, fw, rv = ([int(x) if x != "." else 0 for x in f[i].split(",")] for i in (5, 6, 7))
            dp = sum(ad)
            for i, x in enumerate(f[3].split(","), 1):
                if x in cc.B and i < len(ad) and ad[i] >= 2:
                    al[x].append((f[4], ad[i], dp, ad[i] >= 3 and fw[i] >= 1 and rv[i] >= 1 and dp >= 10 and 0.07 <= ad[i] / dp <= 0.35))
        for x, z in al.items():
            who = {animal[s]: age[s] for s, *_ in z}
            if len(who) > MAX_CARRIERS or ref.upper() not in cc.B:
                continue
            old = sum(v == "27" for v in who.values())
            cand = any(k[3] for k in z)
            r = ref.upper()
            cl = f"{r}>{x}" if r in "CT" else f"{r}>{x}".translate(cc.COMP)
            tally[cl, old, len(who) - old, cand] += 1
            if cand and 2 <= len(who) <= 4:
                out.write(f"{chrom}\t{pos}\t{r}\t{x}\t{old}\t{len(who) - old}\t" + ",".join(f"{s}:{n}/{d}" for s, n, d, _ in z) + "\n")
    out.close()
    if aw.wait() or zc.wait():
        sys.exit("reading the count matrix failed")
    cc.write(f"{a.out}/recurrence.tsv", [{"class6": c, "n_old": o, "n_young": y, "candidate": k, "site_alleles": n}
                                         for (c, o, y, k), n in sorted(tally.items())],
             ["class6", "n_old", "n_young", "candidate", "site_alleles"])
    cc.log(f"recurrence done: {seen} sites with alt reads")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", default="results")
    p.add_argument("--samples", required=True, help="sample sheet with sample, animal, tissue, sex, age")
    p.add_argument("--vcf", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--ref", default="GRCm39")
    p.add_argument("--part", choices=["libraries", "recurrence"], required=True)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--min-animals", type=int, default=20)
    p.add_argument("--max-markers", type=int, default=6000, help="per strain")
    p.add_argument("--mapq", type=int, default=60)
    p.add_argument("--bq", type=int, default=20)
    a = p.parse_args()
    if (os.path.realpath(a.out) + os.sep).startswith(os.path.realpath(a.results) + os.sep):
        sys.exit("--out must be outside --results")
    os.makedirs(a.out, exist_ok=True)
    with open(a.samples) as fh:
        meta = {r["sample"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for s, m in meta.items():
        f = f"{a.results}/qc/{a.ref}/{s}.strandedness.tsv"
        m["strandedness"] = next((r["strandedness"] for r in cc.rows(f)), "forward") if os.path.exists(f) else "forward"
    (libraries if a.part == "libraries" else recurrence)(a, meta)


if __name__ == "__main__":
    main()
