"""Functional annotation of a cohort's calls with SnpEff.

Every distinct site in calls.tsv.gz is annotated against the SnpEff database
built from the reference the calls are in (the sample's own assembly in
inbred mode, GRCm39 for bxd/cc/do). The most severe annotation (SnpEff lists
it first) is added to each call, with the GRCm39 parent transcript and gene:
the projection parent for Ensembl strain gene builds, the transcript itself
on GRCm39, or the source transcript for Liftoff annotations.

Outputs
  annotated : calls.tsv.gz plus ann_* and parent_* columns
  impact    : per sample and caller set, PASS calls outside the editing
              class counted by SnpEff impact and by main effect class
"""
import csv
import gzip
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(__file__))
from _gtf import read_gtf  # noqa: E402

ANN_COLS = ["ann_effect", "ann_impact", "ann_gene_id", "ann_gene_name", "ann_transcript",
            "ann_biotype", "ann_hgvs_c", "ann_hgvs_p", "ann_n_genes",
            "parent_transcript", "parent_gene_id", "parent_gene_name"]
IMPACTS = ["HIGH", "MODERATE", "LOW", "MODIFIER"]
EFFECT_CLASSES = {
    "missense": ("missense_variant",),
    "synonymous": ("synonymous_variant",),
    "nonsense": ("stop_gained",),
    "stop_lost": ("stop_lost",),
    "start_lost": ("start_lost",),
    "splice": ("splice_acceptor_variant", "splice_donor_variant", "splice_region_variant"),
    "utr": ("3_prime_UTR_variant", "5_prime_UTR_variant"),
    "noncoding_exon": ("non_coding_transcript_exon_variant",),
    "intron": ("intron_variant",),
    "intergenic": ("intergenic_region", "upstream_gene_variant", "downstream_gene_variant"),
}


def base_id(x):
    """Transcript or gene ID without version (.N) or Liftoff copy suffix (_N)."""
    x = x.split(".")[0]
    return re.sub(r"_\d+$", "", x)


def transcript_table(gtf):
    """transcript (base id) -> gene_id, gene_name, parent transcript (base id)."""
    tx = {}
    if not gtf or not os.path.exists(gtf) or os.path.getsize(gtf) == 0:
        return tx
    for _c, _s, _e, _st, _f, a in read_gtf(gtf, {"transcript", "exon", "CDS"}):
        t = a.get("transcript_id")
        if not t:
            continue
        k = base_id(t)
        if k in tx:
            continue
        parent = a.get("projection_parent_transcript") or t
        tx[k] = (a.get("gene_id", ""), a.get("gene_name", ""), base_id(parent))
    return tx


def effect_class(effect):
    for name, terms in EFFECT_CLASSES.items():
        if any(t in effect.split("&") for t in terms):
            return name
    return "other"


def count_call(r, sets, counts):
    """Adds one annotated call row to the per-sample impact/effect counts."""
    if r.get("pass") != "TRUE" or r.get("editing_class") == "TRUE":
        return
    for s, keep in sets.items():
        if keep(r):
            c = counts[(r["sample"], s)]
            c["n_pass"] += 1
            c["impact_" + (r["ann_impact"] or "NA")] += 1
            c["effect_" + (effect_class(r["ann_effect"]) if r["ann_effect"] else "NA")] += 1


def main(sm):
    calls_path = sm.input.calls
    db = sm.input.db
    ref = sm.params.ref
    # The calls table is read twice (sites now, rows when writing) rather than
    # held in memory: a cohort with ~10^5-10^6 candidate rows took gigabytes
    # as dicts, on top of the SnpEff JVM.
    with gzip.open(calls_path, "rt") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        header = rd.fieldnames or []
        sites = sorted({(r["chrom"], int(r["pos"]), r["ref"], r["alt"]) for r in rd})
    ann = {}
    have_db = not os.path.exists(os.path.join(db, "NO_ANNOTATION"))
    if sites and have_db:
        tmp = sm.resources.tmpdir if hasattr(sm.resources, "tmpdir") else "/tmp"
        os.makedirs(tmp, exist_ok=True)
        vin = os.path.join(tmp, f"snpeff_{ref}_{sm.wildcards.cohort}.in.vcf")
        with open(vin, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for c, p, r, a in sites:
                fh.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t.\n")
        # leave room beside the JVM heap for its own overhead and for Python
        heap = max(2000, int(sm.resources.mem_mb) - 4000)
        cmd = ["snpEff", f"-Xmx{heap}m", "ann",
               "-c", os.path.join(db, "snpEff.config"), "-noStats", "-noLog",
               "-ud", str(sm.params.ud), ref, vin]
        vout = vin[: -len(".in.vcf")] + ".out.vcf"
        with open(sm.log[0], "w") as log, open(vout, "w") as out:
            subprocess.run(cmd, stdout=out, stderr=log, text=True, check=True)
        os.remove(vin)
        for line in open(vout):
            line = line.rstrip("\n")
            if line.startswith("#"):
                continue
            f = line.split("\t")
            m = re.search(r"(?:^|;)ANN=([^;]+)", f[7])
            if not m:
                continue
            entries = [e.split("|") for e in m.group(1).split(",")]
            entries = [e for e in entries if len(e) >= 11 and e[0] == f[4]]
            if not entries:
                continue
            e = entries[0]
            genes = {x[4] for x in entries if x[4]}
            ann[(f[0], int(f[1]), f[3], f[4])] = {
                "ann_effect": e[1], "ann_impact": e[2], "ann_gene_name": e[3],
                "ann_gene_id": e[4], "ann_transcript": e[6] if e[5] == "transcript" else "",
                "ann_biotype": e[7], "ann_hgvs_c": e[9], "ann_hgvs_p": e[10],
                "ann_n_genes": str(len(genes)),
            }
    elif not have_db:
        with open(sm.log[0], "w") as log:
            log.write("no SnpEff database for this reference (no CDS in its annotation)\n")
    else:
        open(sm.log[0], "w").close()

    own = transcript_table(sm.input.gtf)
    parent = transcript_table(sm.input.parent_gtf) if sm.input.parent_gtf else own
    for k, a in ann.items():
        t = own.get(base_id(a["ann_transcript"])) if a["ann_transcript"] else None
        if t:
            gene_id, gene_name, ptx = t
            if not a["ann_gene_name"] or a["ann_gene_name"] == a["ann_gene_id"]:
                a["ann_gene_name"] = gene_name or a["ann_gene_name"]
            p = parent.get(ptx)
            a["parent_transcript"] = ptx
            a["parent_gene_id"] = p[0] if p else ""
            a["parent_gene_name"] = p[1] if p else ""
        else:
            a["parent_transcript"] = a["parent_gene_id"] = a["parent_gene_name"] = ""

    if sites and have_db:
        os.remove(vout)

    out_cols = header + [c for c in ANN_COLS if c not in header]
    empty = {c: "" for c in ANN_COLS}
    # Per-sample counts on PASS calls outside the editing class, by call set,
    # matching the burden table: primary (n_primary) and the caller sets.
    sets = {
        "primary": lambda r: r.get("primary") == "TRUE",
        "both": lambda r: r["caller"] == "both",
        "mutect2": lambda r: r["caller"] in ("both", "mutect2"),
        "shearwater": lambda r: r["caller"] in ("both", "shearwater"),
    }
    counts = defaultdict(Counter)
    seen = set()
    with gzip.open(calls_path, "rt") as fin, gzip.open(sm.output.annotated, "wt") as fh:
        w = csv.DictWriter(fh, out_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in csv.DictReader(fin, delimiter="\t"):
            r.update(ann.get((r["chrom"], int(r["pos"]), r["ref"], r["alt"]), empty))
            w.writerow(r)
            seen.add(r["sample"])
            count_call(r, sets, counts)
    samples = sorted(set(sm.params.samples) | seen)
    cols = (["n_pass"] + [f"impact_{i}" for i in IMPACTS + ["NA"]]
            + [f"effect_{e}" for e in list(EFFECT_CLASSES) + ["other", "NA"]])
    with open(sm.output.impact, "w") as fh:
        fh.write("sample\tcaller_set\t" + "\t".join(cols) + "\n")
        for smp in samples:
            for s in sets:
                c = counts[(smp, s)]
                fh.write(f"{smp}\t{s}\t" + "\t".join(str(c[k]) for k in cols) + "\n")


if "snakemake" in globals():
    main(snakemake)  # noqa: F821
