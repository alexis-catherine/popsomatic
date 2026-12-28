#!/usr/bin/env python3
"""Bundle small per-library QC tables from a finished run, without mouse IDs.

Usage (from the run folder; standard library only, reads results/, writes one file):
  python3 export_qc_tables.py [results] [qc_tables.tar.gz]

Every cohort in results/samples.resolved.tsv is exported on its own reference
(the directory of results/calls that holds its burden table). Contents:
  samples.tsv                library, line, tissue, sex, diet, cohort
  {cohort}.burden.tsv ...    burden, spectrum, impact, editing, het_fit, sbs96
  {cohort}.apobec1.tsv, .recall.tsv, .burden_corrected.tsv
  {cohort}.filter_counts.tsv Mutect2 PASS calls per library x filter combination
  {cohort}.territory.tsv.gz  Mutect2 PASS calls inside the callable territory
  {cohort}.recall_alt4.tsv   spike-in recall at >= 3 / 4 / 5 alt fragments
  {cohort}.mosaic*.tsv       mosaic tables, one row per animal but unlabelled
  star.tsv, markdup.tsv, strandedness.tsv   alignment QC per library

Columns that name an animal, or link a library to its other tissues, are
dropped, and the script stops if an animal ID is still found in any table.
"""
import csv
import glob
import gzip
import io
import os
import re
import sys
import tarfile
from collections import Counter

DROP = {"animal", "animals_alt", "tissues_alt", "tissue_vafs", "library", "age", "cage"}
OUTSIDE = ("f_no_pileup", "f_not_callable", "f_pon_uncovered", "f_excluded_region", "f_known_germline")
CALL_COLS = """sample chrom pos ref alt class_tx class6 sbs96 pass primary primary_eligible filters
  editing_class c2u_class apobec1_like known_c2u homopolymer_run alt_run in_utr3 in_repeat strand_source vaf depth alt_n sup_depth
  alt_f alt_r alt_median_dist n_animals_alt n_other_animals_covered other_tissues_alt shearwater mosaic_class
  mosaic_pass ann_effect ann_gene_name parent_gene_name""".split()
STAR = {"input_reads": "Number of input reads", "unique_pct": "Uniquely mapped reads %",
        "multi_pct": "% of reads mapped to multiple loci", "mismatch_pct": "Mismatch rate per base, %",
        "read_len": "Average input read length"}


def rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def main(res="results", out="qc_tables.tar.gz"):
    samples = list(rows(f"{res}/samples.resolved.tsv"))
    animals = {r["animal"] for r in samples}
    tables, missing = {}, []

    def add(name, recs, cols=None):
        recs = list(recs)
        cols = [c for c in (cols or (list(recs[0]) if recs else [])) if c not in DROP]
        for r in recs:
            for c in cols:
                hit = animals.intersection(re.split(r"[,;|]", str(r.get(c, ""))))
                if hit:
                    sys.exit(f"{name}: column {c} holds an animal ID; nothing written")
        buf = io.StringIO()
        w = csv.DictWriter(buf, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(recs)
        data = buf.getvalue().encode()
        tables[name] = gzip.compress(data) if name.endswith(".gz") else data
        return len(recs)

    def copy(name, path):
        if os.path.exists(path):
            add(name, rows(path))
        else:
            missing.append(path)

    add("samples.tsv", samples, ["sample", "line", "tissue", "sex", "diet", "cohort"])
    star, dup, strand = [], [], []
    for cohort in sorted({r["cohort"] for r in samples}):
        mine = [r["sample"] for r in samples if r["cohort"] == cohort]
        found = glob.glob(f"{res}/calls/*/{glob.escape(cohort)}.burden.tsv")
        if not found:
            missing.append(f"{res}/calls/*/{cohort}.burden.tsv")
            continue
        for path in found:
            ref = os.path.basename(os.path.dirname(path))
            tag = cohort if len(found) == 1 else f"{ref}.{cohort}"
            for k in ("burden", "spectrum", "impact", "editing", "het_fit", "sbs96"):
                copy(f"{tag}.{k}.tsv", f"{res}/calls/{ref}/{cohort}.{k}.tsv")
            copy(f"{tag}.apobec1.tsv", f"{res}/editing/{ref}/{cohort}.apobec1.tsv")
            for k in ("recall", "burden_corrected"):
                copy(f"{tag}.{k}.tsv", f"{res}/spikein/{ref}/{cohort}.{k}.tsv")
            for k in ("mosaic", "burden", "spectrum", "sharing"):
                copy(f"{tag}.mosaic{'' if k == 'mosaic' else '_' + k}.tsv", f"{res}/mosaic/{ref}/{cohort}.{k}.tsv")

            calls, combos = [], Counter()
            path = f"{res}/calls/{ref}/{cohort}.annotated.tsv.gz"
            if not os.path.exists(path):
                path = f"{res}/calls/{ref}/{cohort}.calls.tsv.gz"
            for r in rows(path):
                if r["mutect"] != "TRUE":
                    continue
                combos[r["sample"], r["filters"], r["primary_eligible"], r["class_tx"]] += 1
                if not any(r[f] == "TRUE" for f in OUTSIDE):
                    calls.append(r)
            add(f"{tag}.filter_counts.tsv",
                [dict(zip(("sample", "filters", "primary_eligible", "class_tx", "n"), (*k, n)))
                 for k, n in sorted(combos.items())])
            n = add(f"{tag}.territory.tsv.gz", calls, CALL_COLS)
            print(f"{tag}: {len(mine)} libraries, {sum(combos.values())} Mutect2 PASS calls, "
                  f"{n} in callable territory")

            path = f"{res}/spikein/{ref}/{cohort}.sites.tsv.gz"
            if os.path.exists(path):
                rec = {}
                for r in rows(path):
                    c = rec.setdefault((r["sample"], r["vaf_target"]), [0, 0, 0, 0])
                    c[0] += 1
                    if r["primary"] == "TRUE":
                        alt = float(r["obs_alt_f"]) + float(r["obs_alt_r"])
                        for i, k in enumerate((3, 4, 5), 1):
                            c[i] += alt >= k
                add(f"{tag}.recall_alt4.tsv",
                    [dict(zip(("sample", "vaf_target", "n_sites", "alt3", "alt4", "alt5"), (*k, *c)))
                     for k, c in sorted(rec.items())])
            else:
                missing.append(path)

            for s in mine:
                for log in sorted(glob.glob(f"{res}/star/{ref}/{s}/*.Log.final.out")):
                    txt = dict(tuple(x.strip() for x in ln.split("|", 1)) for ln in open(log) if "|" in ln)
                    star.append({"sample": s, "ref": ref,
                                 **{k: txt.get(v, "").rstrip("%") for k, v in STAR.items()}})
                p = f"{res}/qc/{ref}/{s}.markdup_metrics.txt"
                if os.path.exists(p):
                    ln = [x.rstrip("\n").split("\t") for x in open(p)]
                    for i, x in enumerate(ln[:-1]):
                        if x[0] == "LIBRARY":
                            m = dict(zip(x, ln[i + 1]))
                            dup.append({"sample": s, "ref": ref, "dup_frac": m.get("PERCENT_DUPLICATION", ""),
                                        "read_pairs": m.get("READ_PAIRS_EXAMINED", "")})
                            break
                p = f"{res}/qc/{ref}/{s}.strandedness.tsv"
                if os.path.exists(p):
                    strand += [{**r, "ref": ref} for r in rows(p)]
    add("star.tsv", star)
    add("markdup.tsv", dup)
    add("strandedness.tsv", strand)

    with tarfile.open(out, "w:gz") as tar:
        for name, data in sorted(tables.items()):
            ti = tarfile.TarInfo(f"qc_tables/{name}")
            ti.size = len(data)
            tar.addfile(ti, io.BytesIO(data))
    print(f"{len(star)} STAR logs, {len(dup)} duplicate metrics, {len(strand)} strandedness files")
    for p in missing:
        print(f"not found (skipped): {p}")
    print(f"wrote {out}: {len(tables)} tables, {os.path.getsize(out) / 1e6:.1f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:3])
