"""Candidate calls whose alt allele is germline in another strain.

RNA from another animal looks like low-VAF mutations at the sites where the
two genomes differ. Two sources say what another genome carries, each
switched on separately (config `foreign_alleles`):

  founder_snp            the alt is an allele of any strain of the founder SNP
                         catalogue (MGP), or the base of the anchor reference
                         (GRCm39, the B6 allele). The strain list is the same
                         for every cohort.
  other_strain_germline  inbred cohorts: the alt is what another inbred line of
                         the run carries at that base: the base of its own
                         assembly, or an allele that is near-homozygous in at
                         least min_animals of its animals in this RNA-seq.

Alleles are compared exactly, not only positions. Calls are placed on another
assembly by aligning their flanks (liftover_by_flank.lift); a call that cannot
be placed is not tested there, so it is kept.

A blocked allele can no longer be called, so it must leave the denominator
too. The share of blocked alleles is measured on callable bases drawn at
random (weight = animals covered) and put through the same steps, so bases
that can't be placed count as unblocked in both places.

Outputs
  hits:        chrom, pos, ref, alt, founder_snp, other_strain_germline
               (names of the strains or lines; one row per matching call)
  opportunity: ref, alt, cpg, n (sampled base-alleles), n_founder_snp,
               n_other_strain_germline, n_any
"""
import csv
import gzip
import random
import sys
from collections import Counter, defaultdict

import pysam

from liftover_by_flank import COMP, lift

BASES = "ACGT"


def read_candidates(paths):
    """{(chrom, pos, ref): {alts}} over the SNVs of the read-support tables."""
    out = defaultdict(set)
    for p in paths:
        with open(p, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if len(r["ref"]) == 1 and len(r["alt"]) == 1:
                    out[(r["chrom"], int(r["pos"]), r["ref"].upper())].add(r["alt"].upper())
    return out


def sample_positions(coverage, min_animals, n, seed=1):
    """n (chrom, pos) drawn with replacement from the bases of animal_coverage.bed
    covered in >= min_animals animals, weighted by that number of animals."""
    def rows():
        with open(coverage) as fh:
            for line in fh:
                f = line.split("\t", 4)
                if int(f[3]) >= min_animals:
                    yield f[0], int(f[1]), int(f[2]), int(f[3])

    total = sum((e - s) * k for _, s, e, k in rows())
    if not total:
        return []
    rng = random.Random(seed)
    picks = sorted(rng.randrange(total) for _ in range(n))
    out, i, done = [], 0, 0
    for c, s, e, k in rows():
        w = (e - s) * k
        while i < len(picks) and picks[i] < done + w:
            out.append((c, s + (picks[i] - done) // k + 1))
            i += 1
        done += w
    return out


def place(sites, src_fa, target, flank, min_mapq, threads):
    """{index: (chrom, pos, reverse)} of the sites on target; target None = the
    same assembly."""
    if target is None:
        return {i: (s[0], s[1], False) for i, s in enumerate(sites)}
    got = lift([(s[0], s[1] - 1, None) for s in sites], src_fa, target, flank, min_mapq, threads)
    return {i: (c, p0 + 1, rev) for i, (c, p0, rev) in got.items()}


def catalogue_alleles(vcf, strains, chrom, pos):
    """{alt allele: [strains carrying it]} of the SNP records at a 1-based site."""
    out = defaultdict(list)
    for rec in vcf.fetch(chrom, pos - 1, pos):
        if rec.pos != pos or len(rec.ref) != 1:
            continue
        for s in strains:
            for g in {g for g in rec.samples[s].get("GT") or () if g}:
                a = rec.alleles[g].upper()
                if a in BASES and s not in out[a]:
                    out[a].append(s)
    return out


def founder_hits(placed, anchor, anchor_name, vcf, strains):
    """{index: {allele on the cohort's strand: [names]}}"""
    contigs, out = set(vcf.header.contigs), {}
    for i, (c, p, rev) in sorted(placed.items(), key=lambda x: x[1][:2]):
        al = catalogue_alleles(vcf, strains, c, p) if c in contigs else defaultdict(list)
        al[anchor.fetch(c, p - 1, p).upper()].insert(0, anchor_name)
        out[i] = {(a.translate(COMP) if rev else a): n for a, n in al.items()}
    return out


def near_hom_alleles(counts, wanted, animal_of, min_animals, min_vaf, min_depth):
    """{(chrom, pos): {alleles}} near-homozygous (reads pooled over an animal's
    samples: depth >= min_depth, allele fraction >= min_vaf) in >= min_animals
    animals, at the wanted positions of a cohort count matrix."""
    per = defaultdict(lambda: defaultdict(Counter))
    with gzip.open(counts, "rt") as fh:
        for line in fh:
            c, p, rest = line.split("\t", 2)
            if (c, int(p)) not in wanted:
                continue
            ref, alt, sample, ad = rest.rstrip("\n").split("\t")[:4]
            if sample not in animal_of:
                continue
            for a, n in zip([ref] + alt.split(","), ad.split(",")):
                if n.isdigit():
                    per[(c, int(p))][animal_of[sample]][a.upper()] += int(n)
    out = {}
    for site, animals in per.items():
        n = Counter()
        for d in animals.values():
            depth = sum(d.values())
            if depth >= min_depth:
                n.update(a for a, k in d.items() if a in BASES and len(a) == 1 and k >= min_vaf * depth)
        hit = {a for a, k in n.items() if k >= min_animals}
        if hit:
            out[site] = hit
    return out


def other_line_hits(placed, fa, line, near_hom):
    """{index: {allele on the cohort's strand: [line]}}"""
    out = {}
    for i, (c, p, rev) in placed.items():
        al = {fa.fetch(c, p - 1, p).upper()} | near_hom.get((c, p), set())
        out[i] = {(a.translate(COMP) if rev else a): [line] for a in al}
    return out


def is_cpg(seq):
    """seq: the base with its two neighbours."""
    return seq[1:3] == "CG" or seq[0:2] == "CG"


def main(sm):
    p = sm.params
    cand = read_candidates(sm.input.support)
    src = pysam.FastaFile(sm.input.src_fa)
    drawn = sample_positions(sm.input.coverage, int(p.min_covered) + 1, int(p.n_sample))
    sites = sorted(cand)
    n_cand = len(sites)
    sites += [(c, x, src.fetch(c, x - 1, x).upper()) for c, x in drawn]
    lift_args = dict(flank=int(p.flank), min_mapq=int(p.min_mapq), threads=sm.threads)
    founder, other = {}, defaultdict(lambda: defaultdict(list))

    def note(what, placed):
        k = sum(i < n_cand for i in placed)
        print(f"{what}: placed {k} of {n_cand} candidate sites, "
              f"{len(placed) - k} of {len(drawn)} sampled bases", file=sys.stderr)

    if p.catalogue:
        placed = place(sites, sm.input.src_fa, None if p.is_anchor else sm.input.anchor_mmi, **lift_args)
        note(p.anchor, placed)
        vcf = pysam.VariantFile(p.vcf)
        missing = set(p.strains) - set(vcf.header.samples)
        if missing:
            raise SystemExit(f"foreign_alleles.catalogue.strains: not in {p.vcf}: {sorted(missing)}")
        vcf.subset_samples(sorted(p.strains))
        founder = founder_hits(placed, pysam.FastaFile(sm.input.anchor_fa), p.anchor, vcf, sorted(p.strains))
    if p.others:
        for o in p.others:
            placed = place(sites, sm.input.src_fa, o["mmi"], **lift_args)
            note(o["line"], placed)
            near = near_hom_alleles(o["counts"], {(c, x) for c, x, _ in placed.values()}, o["animals"],
                                    int(p.min_animals), float(p.min_vaf), int(p.min_depth))
            for i, al in other_line_hits(placed, pysam.FastaFile(o["fa"]), o["line"], near).items():
                for a, n in al.items():
                    other[i][a] += n

    n_hit = Counter()
    with open(sm.output.hits, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["chrom", "pos", "ref", "alt", "founder_snp", "other_strain_germline"])
        for i, s in enumerate(sites[:n_cand]):
            for alt in sorted(cand[s]):
                f, o = founder.get(i, {}).get(alt, []), other.get(i, {}).get(alt, [])
                if f or o:
                    w.writerow([*s, alt, ",".join(f), ",".join(o)])
                    n_hit.update(["founder_snp"] * bool(f) + ["other_strain_germline"] * bool(o))
    opp = Counter()
    for i in range(n_cand, len(sites)):
        c, x, ref = sites[i]
        if ref not in BASES:
            continue
        cpg = is_cpg(src.fetch(c, max(0, x - 2), x + 1).upper()) if x > 1 else False
        for alt in BASES.replace(ref, ""):
            f, o = alt in founder.get(i, {}), alt in other.get(i, {})
            for k, hit in enumerate((True, f, o, f or o)):
                opp[(ref, alt, cpg, k)] += hit
    with open(sm.output.opportunity, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["ref", "alt", "cpg", "n", "n_founder_snp", "n_other_strain_germline", "n_any"])
        for ref, alt, cpg in sorted({k[:3] for k in opp}):
            w.writerow([ref, alt, str(cpg).upper(), *(opp[(ref, alt, cpg, k)] for k in range(4))])
    tot = [sum(v for q, v in opp.items() if q[3] == k) for k in range(4)]
    print(f"{sum(map(len, cand.values()))} candidate SNVs; founder_snp {n_hit['founder_snp']}, "
          f"other_strain_germline {n_hit['other_strain_germline']}", file=sys.stderr)
    if tot[0]:
        print(f"share of callable base-alleles blocked: {tot[3] / tot[0]:.4%}", file=sys.stderr)


if __name__ == "__main__":
    sm = snakemake  # noqa: F821
    with open(sm.log[0], "w") as lg:
        sys.stderr = lg
        main(sm)
