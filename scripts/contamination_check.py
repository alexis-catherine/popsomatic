#!/usr/bin/env python3
"""Score cross-strain contamination and RNA damage in every inbred library.

Read-only on the run: it opens BAMs, references and cohort tables under
--results and writes only to --out. It does not use Snakemake, so it can run
while a driver is active in the same clone. Run it with the environment of
workflow/envs/python.yaml (pysam, numpy, minimap2); scripts/chpc/
contamination_check.sh finds that environment.

1. Markers. From the MGP VCF (GRCm39), biallelic SNVs homozygous in all three
   strains where exactly one strain differs from the other two (its private
   allele), in bases covered in >= --min-animals animals of the anchor
   cohort. Transversions only: A>G editing and C>U editing cannot mimic them.
   Markers are placed on the other assemblies by aligning their flanks, and
   kept only when each assembly holds the allele its strain should have.
2. Contamination (libraries.tsv). For a library of strain S and each other
   strain T: the share of reads carrying T's private allele at T's markers,
   depth-capped so that a few very abundant genes do not decide the score.
   Marker changes that look like oxidative damage (G>T, C>A) are left out.
   `frac` is the estimated share of T RNA; `lo`/`hi` a jackknife 95%
   interval over chromosomes; `noise` the share of the one other
   transversion at the same sites, i.e. what sequencing error gives.
   Mixing between two mice of the SAME strain cannot be seen.
3. Damage (same table). Mismatch rates per RNA-sense class in the 101 bp
   around the markers, sites with a common alternative allele left out.
   `oxo_excess` = rate(sense G>T) - rate(sense C>A): zero for DNA mutations
   and for contamination, positive for oxidised RNA. Assumes dUTP libraries
   (read 1 antisense), checked against results/qc.
4. Panels of normals (pon.tsv). The share of bases each panel blocks, and
   the site-alleles that reach the 2-animal rule only because of animals with
   a suspect library. Suspect = >= 40 primary calls, not mostly sense G>T.
5. Earlier run (--pilot results dir): for its primary calls, the number of
   animals with the alt allele in this run's cohort.

No animal IDs are written.
"""
import argparse
import csv
import glob
import gzip
import os
import random
import re
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from multiprocessing import Pool

import numpy as np
import pysam

COMP = str.maketrans("ACGT", "TGCA")
B = "ACGT"
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
DAMAGE = {("G", "T"), ("C", "A")}
PAD = 50
MGP = {"B6": None, "CAST": "CAST_EiJ", "NZO": "NZO_HlLtJ"}  # None = the reference strain
MAX_READS = 20000


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def write(path, recs, cols=None):
    cols = cols or (list(recs[0]) if recs else [])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(recs)


# ------------------------------------------------------------------ markers
def private_strain(alleles):
    """The strain whose allele differs from the two others, or None."""
    c = Counter(alleles.values())
    if len(c) != 2:
        return None
    return next(s for s, a in alleles.items() if c[a] == 1)


def scan_chrom(task):
    vcf, chrom, regions, mgp = task
    out, vf = [], pysam.VariantFile(vcf)
    vf.subset_samples([n for n in mgp.values() if n])
    if chrom not in vf.header.contigs:
        return out
    for s, e in regions:
        for r in vf.fetch(chrom, s, e):
            if len(r.ref) != 1 or not r.alts or r.start < s:
                continue
            al = {}
            for strain, name in mgp.items():
                if name is None:
                    al[strain] = r.ref
                    continue
                g = r.samples[name].get("GT")
                fi = r.samples[name].get("FI") if "FI" in r.format else 1
                if not g or None in g or len(set(g)) != 1 or fi == 0:
                    break
                al[strain] = r.alleles[g[0]]
            if len(al) != len(mgp) or any(a not in B for a in al.values()):
                continue
            p = private_strain(al)
            if p is None:
                continue
            x, y = sorted(set(al.values()))
            if TRANSITION[x] != y:
                out.append((chrom, r.start, p, al))
    return out


def covered_regions(bed, min_animals):
    reg = defaultdict(list)
    for line in open(bed):
        c, s, e, n = line.split("\t")[:4]
        if int(n) >= min_animals:
            s, e = int(s), int(e)
            if reg[c] and s <= reg[c][-1][1] + 200:
                reg[c][-1][1] = max(e, reg[c][-1][1])
            else:
                reg[c].append([s, e])
    return reg


def lift(marks, src_fa, dst_dir, threads):
    """{marker index: (chrom, pos0, reverse)} on another assembly."""
    fa = pysam.FastaFile(src_fa)
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as q:
        for i, (c, p, _, _) in enumerate(marks):
            s = max(0, p - PAD)
            q.write(f">{i}_{p - s}\n{fa.fetch(c, s, p + PAD + 1)}\n")
    target = next(f for f in (f"{dst_dir}/genome.mmi", f"{dst_dir}/genome.fa") if os.path.exists(f))
    cmd = ["minimap2", "-a", "-x", "sr", "--secondary=no", "-t", str(threads), target, q.name]
    proc, out = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL), {}
    with pysam.AlignmentFile(proc.stdout, "r") as sam:
        for a in sam:
            if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 30:
                continue
            i, off = map(int, a.query_name.split("_"))
            want = a.infer_read_length() - 1 - off if a.is_reverse else off
            for qp, rp in a.get_aligned_pairs(matches_only=True):
                if qp == want:
                    out[i] = (a.reference_name, rp, a.is_reverse)
                    break
    if proc.wait():
        sys.exit("minimap2 failed")
    os.unlink(q.name)
    return out


def make_markers(a, line_ref):
    anchor = line_ref["B6"]
    bed = f"{a.results}/cohort/{anchor}/inbred-B6/animal_coverage.bed"
    reg = covered_regions(bed, a.min_animals)
    log(f"scanning {sum(map(len, reg.values()))} covered regions of {len(reg)} chromosomes for markers")
    tasks = [(a.vcf, c, r, MGP) for c, r in reg.items()]
    with Pool(min(a.threads, 6)) as pool:
        found = [m for part in pool.imap_unordered(scan_chrom, tasks) for m in part]
    rng, by = random.Random(1), defaultdict(list)
    for m in sorted(found, key=lambda m: m[:3]):
        by[m[2]].append(m)
    marks = []
    for s, ms in sorted(by.items()):
        log(f"{s}-private transversions: {len(ms)}")
        marks += rng.sample(ms, min(len(ms), a.max_markers))
    marks.sort(key=lambda m: m[:2])
    placed = {}
    for strain, ref in line_ref.items():
        fa = pysam.FastaFile(f"{a.results}/refs/{ref}/genome.fa")
        pos = ({i: (m[0], m[1], False) for i, m in enumerate(marks)} if ref == anchor else
               lift(marks, f"{a.results}/refs/{anchor}/genome.fa", f"{a.results}/refs/{ref}", a.threads))
        keep, seen = [], set()
        for i, (c, p, rev) in sorted(pos.items()):
            al = {s: x.translate(COMP) if rev else x for s, x in marks[i][3].items()}
            if (c, p) in seen or fa.fetch(c, p, p + 1).upper() != al[strain]:
                continue
            seen.add((c, p))
            keep.append((c, p, marks[i][2], al))
        n = Counter(k[2] for k in keep)
        log(f"{ref}: {len(pos)} of {len(marks)} markers placed, {len(keep)} with the {strain} allele {dict(n)}")
        placed[strain] = sorted(keep, key=lambda k: k[:2])
    return placed


# ---------------------------------------------------------------- libraries
def windows(marks):
    out = []
    for m in marks:
        s, e = max(0, m[1] - PAD), m[1] + PAD + 1
        if out and out[-1][0] == m[0] and s <= out[-1][2]:
            out[-1][2] = max(e, out[-1][2])
            out[-1][3].append(m)
        else:
            out.append([m[0], s, e, [m]])
    return out


def count(bam, c, s, e, sense_plus, mapq, bq):
    n = [0]

    def ok(r):
        if r.flag & 0x704 or r.mapping_quality < mapq or n[0] >= MAX_READS:
            return False
        # dUTP: read 2 lies on the RNA strand, read 1 opposite to it
        if ((r.is_read2 and not r.is_reverse) or (not r.is_read2 and r.is_reverse)) != sense_plus:
            return False
        n[0] += 1
        return True

    return np.array(bam.count_coverage(c, s, e, quality_threshold=bq, read_callback=ok), dtype=np.int64)


def score_library(task):
    sample, strain, bampath, fapath, marks, mapq, bq = task
    bam, fa = pysam.AlignmentFile(bampath), pysam.FastaFile(fapath)
    lens = dict(zip(bam.references, bam.lengths))
    sites, mism, cov = [], np.zeros((4, 4)), np.zeros(4)
    for c, s, e, ms in windows(marks):
        if c not in lens:
            continue
        e = min(e, lens[c])
        plus, minus = (count(bam, c, s, e, x, mapq, bq) for x in (True, False))
        tot = plus + minus
        depth = tot.sum(0)
        if not depth.any():
            continue
        ref = np.array([B.find(b) for b in fa.fetch(c, s, e).upper()])
        use = (ref >= 0) & (depth > 0)
        for c0, p, priv, al in ms:
            i = p - s
            d = int(depth[i])
            use[i] = False
            if d >= 5 and priv != strain:
                own, foreign = al[strain], al[priv]
                other = next(x for x in B if x not in (own, foreign, TRANSITION[own]))
                sites.append((priv, c0, p, own, foreign, d, int(tot[B.index(foreign), i]), int(tot[B.index(other), i])))
        idx = np.arange(e - s)
        alt = depth - np.where(use, tot[ref, idx], 0)
        use &= ~((alt >= 3) & (alt > 0.05 * depth))   # germline or common variant
        for k, base in enumerate(B):
            for counts, r, m in ((plus, k, range(4)), (minus, B.index(base.translate(COMP)), [3, 2, 1, 0])):
                w = use & (ref == r)
                sub = counts[:, w].sum(1)
                mism[k] += [sub[j] for j in m]   # as RNA-sense bases
                cov[k] += sub.sum()
    return sample, strain, sites, mism, cov


def weighted(sites, cap=50):
    d = np.array([x[5] for x in sites], float)
    w = np.minimum(d, cap) / d
    return (w * [x[6] for x in sites]).sum() / (w * d).sum(), (w * [x[7] for x in sites]).sum() / (w * d).sum()


def bad_sites(results):
    """Sites where the 'foreign' allele is really present in the strain (or is
    an artefact): it is seen at > 2% in over half of the libraries covered."""
    seen = defaultdict(lambda: [0, 0])
    for _, strain, sites, _, _ in results:
        for x in sites:
            if x[5] >= 20:
                k = seen[strain, x[1], x[2]]
                k[0] += 1
                k[1] += x[6] > 0.02 * x[5]
    return {k for k, (n, h) in seen.items() if n >= 3 and h > n / 2}


def summarise(results, meta, strains):
    bad, recs = bad_sites(results), []
    log(f"{len(bad)} strain-site pairs dropped (alternative allele common in the strain itself)")
    for sample, strain, sites, mism, cov in results:
        r = {"sample": sample, "line": strain, "tissue": meta[sample]["tissue"]}
        best = (-1.0, "")
        for t in strains:
            if t == strain:
                r.update({f"{t}_{k}": "" for k in ("sites", "frac", "lo", "hi", "noise")})
                continue
            st = [x for x in sites if x[0] == t and (x[3], x[4]) not in DAMAGE and (strain, x[1], x[2]) not in bad]
            chroms = sorted({x[1] for x in st})
            if len(chroms) < 2:
                r.update({f"{t}_sites": len(st), **{f"{t}_{k}": "" for k in ("frac", "lo", "hi", "noise")}})
                continue
            f, noise = weighted(st)
            jk = np.array([weighted([x for x in st if x[1] != c])[0] for c in chroms])
            se = np.sqrt((len(jk) - 1) / len(jk) * ((jk - jk.mean()) ** 2).sum())
            r.update({f"{t}_sites": len(st), f"{t}_frac": f"{f:.6f}", f"{t}_lo": f"{max(0, f - 1.96 * se):.6f}",
                      f"{t}_hi": f"{f + 1.96 * se:.6f}", f"{t}_noise": f"{noise:.6f}"})
            best = max(best, (f, t))
        r["top_source"], r["top_frac"] = best[1], f"{best[0]:.6f}" if best[1] else ""
        rate = lambda x, y: mism[B.index(x), B.index(y)] / max(cov[B.index(x)], 1)
        for x in B:
            for y in B:
                if x != y:
                    r[f"{x}>{y}"] = f"{rate(x, y):.3e}"
        r["oxo_excess"] = f"{rate('G', 'T') - rate('C', 'A'):.3e}"
        r["sense_bases"] = int(cov.sum())
        r["n_primary"] = meta[sample].get("n_primary", "")
        recs.append(r)
    return recs


# --------------------------------------------------------- panel of normals
def suspects(results_dir, meta):
    gt = Counter()
    for f in glob.glob(f"{results_dir}/calls/*/inbred-*.pass.tsv"):
        for r in rows(f):
            if r["primary"] == "TRUE" and r["class_tx"] == "G>T":
                gt[r["sample"]] += 1
    out = set()
    for s, m in meta.items():
        n = int(m.get("n_primary") or 0)
        if n >= 40 and gt[s] <= 0.4 * n:
            out.add(s)
    return out


def pon_task(task):
    a, strain, ref, bad_animals, pilot = task
    d = f"{a.results}/cohort/{ref}/inbred-{strain}"
    regs, bp = defaultdict(list), 0
    for line in open(f"{d}/animal_coverage.bed"):
        c, s, e, n = line.split("\t")[:4]
        if int(n) >= 6:
            regs[c].append((int(s), int(e)))
            bp += int(e) - int(s)
    regs = {c: (np.array([x[0] for x in v]), np.array([x[1] for x in v])) for c, v in regs.items()}
    n_pon = n_dep = 0
    pos_pon, pos_dep, hits = set(), set(), {}
    for r in rows(f"{d}/recurrence.tsv.gz"):
        key = (r["chrom"], r["pos"], r["ref"], r["alt"])
        an = set(r["animals_alt"].split(",")) - {""}
        if key in pilot:
            hits[key] = (len(an), len(an - bad_animals))
        if int(r["n_animals_alt"]) < 2:
            continue
        n_pon += 1
        dep = len(an - bad_animals) < 2
        n_dep += dep
        if r["chrom"] in regs:
            s, e = regs[r["chrom"]]
            p = int(r["pos"]) - 1
            i = np.searchsorted(s, p, "right") - 1
            if i >= 0 and p < e[i]:
                pos_pon.add(key[:2])
                if dep:
                    pos_dep.add(key[:2])
    pos_dep -= {k for k in pos_dep if k not in pos_pon}
    rec = {"cohort": f"inbred-{strain}", "suspect_animals": len(bad_animals), "covered_bp": bp,
           "pon_site_alleles": n_pon, "pon_needs_suspects": n_dep, "pon_positions_covered": len(pos_pon),
           "frac_bases_blocked": f"{len(pos_pon) / max(bp, 1):.6f}",
           "frac_blocked_by_suspects_max": f"{len(pos_dep) / max(bp, 1):.6f}"}
    pil = [{"line": strain, "class_tx": cl, "animals_with_alt": hits.get(k, (0, 0))[0],
            "without_suspects": hits.get(k, (0, 0))[1], "sample": smp} for k, (smp, cl) in pilot.items()]
    return rec, pil


def pilot_calls(path, strain):
    out = {}
    for f in glob.glob(f"{path}/calls/*/inbred-{strain}.calls.tsv.gz") if path else []:
        for r in rows(f):
            if r.get("primary") == "TRUE" and r["class_tx"] != "C>T":
                out[r["chrom"], r["pos"], r["ref"], r["alt"]] = (r["sample"], r["class_tx"])
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--results", default="results")
    p.add_argument("--vcf", required=True, help="MGP SNP VCF on GRCm39, bgzipped and indexed")
    p.add_argument("--out", required=True, help="new directory, outside --results")
    p.add_argument("--pilot", default="", help="results directory of an earlier run (optional)")
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--min-animals", type=int, default=10)
    p.add_argument("--max-markers", type=int, default=15000, help="per strain")
    p.add_argument("--mapq", type=int, default=60)
    p.add_argument("--bq", type=int, default=20)
    a = p.parse_args()
    if os.path.realpath(a.out).startswith(os.path.realpath(a.results) + os.sep) or os.path.realpath(a.out) == os.path.realpath(a.results):
        sys.exit("--out must be outside --results")
    os.makedirs(a.out, exist_ok=True)
    meta = {r["sample"]: r for r in rows(f"{a.results}/samples.resolved.tsv") if r["line"] in MGP and r["mode"] == "inbred"}
    line_ref = {}
    for f in glob.glob(f"{a.results}/calls/*/inbred-*.burden.tsv"):
        line = re.sub(r"^inbred-|\.burden\.tsv$", "", os.path.basename(f))
        if line in MGP:
            line_ref[line] = os.path.basename(os.path.dirname(f))
            for r in rows(f):
                if r["sample"] in meta:
                    meta[r["sample"]]["n_primary"] = r["n_primary"]
    strains = sorted(line_ref)
    if set(strains) != set(MGP):
        sys.exit(f"need the burden tables of B6, CAST and NZO, found {strains}")
    unstranded = [r["sample"] for s, m in meta.items() for f in [f"{a.results}/qc/{line_ref[m['line']]}/{s}.strandedness.tsv"]
                  if os.path.exists(f) for r in rows(f) if r["strandedness"] != "reverse"]
    if unstranded:
        log(f"WARNING: not reverse-stranded, damage score invalid: {unstranded}")

    sus = suspects(a.results, meta)
    log(f"{len(meta)} libraries; {len(sus)} suspect by their calls")
    tasks = [(a, s, line_ref[s], {meta[x]["animal"] for x in sus if meta[x]["line"] == s}, pilot_calls(a.pilot, s))
             for s in strains]
    with Pool(min(3, a.threads)) as pool:
        res = pool.map(pon_task, tasks, chunksize=1)
    write(f"{a.out}/pon.tsv", [r for r, _ in res])
    write(f"{a.out}/pilot_calls_in_panel.tsv", [x for _, y in res for x in y],
          ["line", "sample", "class_tx", "animals_with_alt", "without_suspects"])
    log("panel check done")

    marks = make_markers(a, line_ref)
    jobs, missing = [], []
    for s, m in meta.items():
        ref = line_ref[m["line"]]
        bam = f"{a.results}/bam/{ref}/{s}.bam"
        if os.path.exists(bam):
            jobs.append((s, m["line"], bam, f"{a.results}/refs/{ref}/genome.fa", marks[m["line"]], a.mapq, a.bq))
        else:
            missing.append(s)
    done = []
    with Pool(a.threads) as pool:
        for r in pool.imap_unordered(score_library, jobs):
            done.append(r)
            if len(done) % 25 == 0 or len(done) == len(jobs):
                log(f"scored {len(done)} of {len(jobs)} libraries")
    recs = sorted(summarise(done, meta, strains), key=lambda r: -float(r["top_frac"] or 0))
    write(f"{a.out}/libraries.tsv", recs)
    if missing:
        log(f"WARNING: no BAM for {missing}")
    print(f"{len(recs)} libraries scored. Highest contamination:")
    for r in recs[:25]:
        print(f"  {r['sample']}  {r['line']:5}{r['tissue']:13} {100 * float(r['top_frac'] or 0):6.2f}% {r['top_source']}"
              f"   oxo_excess {r['oxo_excess']}   primary calls {r['n_primary']}")
    print("Panels of normals:")
    for r, _ in res:
        print("  " + "  ".join(f"{k}={v}" for k, v in r.items()))


if __name__ == "__main__":
    main()
