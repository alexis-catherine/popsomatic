#!/usr/bin/env python3
"""Sample and unit sheets for every GxDiet library (all tissues, B6/NZO/CAST).

Inputs (both made from public NCBI records; see docs/chpc_quickstart.md):
  gsm.tsv   one row per GEO sample of SuperSeries GSE235498 (columns gsm, srx,
            orsam, tissue, strain, diet, sex, series, title), from
            https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235498&targ=gsm&form=text&view=brief
  runs.tsv  SRA runs (columns srr, srx, gsm, ...), from eutils efetch rettype=runinfo
Optional:
  animals     the JAX sample metadata CSV (ThreeBears_metadata1.csv; not
              public, keep it out of git) or a TSV with columns orsam, mouse,
              age_weeks: the mouse each library came from, and its age.
               GEO has no mouse ID (the ORSAM barcode is per library), so without
               this file each library is its own "animal": cross-tissue filters
               and mosaic calling then see one tissue per animal and do nothing.

Usage: gxdiet_all_sheet.py gsm.tsv runs.tsv samples.tsv units.tsv [animals [--anonymise]]
  --anonymise  replace mouse IDs by M01, M02, ... (sorted by the original ID)

One sample per library (ORSAM). The 45 islet libraries appear in both islet
series (GSE234956, GSE235481) with separate runs; their runs become units of
one sample, named by the lower GSM. Sample IDs are GSMs, as in the liver sheet,
so downloads already made for the liver pilot are reused.
"""
import csv
import sys
from datetime import datetime
from collections import defaultdict

STRAIN = {"C57BL/6J": "B6", "CAST/EiJ": "CAST", "NZO/HlLtJ": "NZO"}
DIET = {"10% fat + fiber": "control", "44% fat + fiber": "HFHS"}
SEX = {"Female": "F", "Male": "M"}
TISSUE = {
    "liver": "liver", "metanephros": "kidney", "gastrocnemius muscle": "muscle",
    "gonadal fat pad": "adipose", "heart": "heart", "islets of Langerhans": "islets",
    "hypothalamus": "hypothalamus", "ovary": "ovary", "testis": "testis",
    "solitary tract nucleus and dorsal motor nucleus of vagus nerve": "dvc",
}


def _date(s):
    return datetime.strptime(s, "%m/%d/%y" if len(s.split("/")[-1]) == 2 else "%m/%d/%Y")


def read_animals(path):
    """ORSAM -> mouse ID and age in weeks, from either the JAX sample metadata
    CSV (columns Organism.Sample.Barcode, From.Organism, Date.of.Birth,
    Date.of.Death..mm.dd.yyyy.) or a TSV with columns orsam, mouse, age_weeks."""
    head = open(path).readline()
    animal_of, age_of = {}, {}
    if "From.Organism" in head:
        for r in csv.DictReader(open(path)):
            o = r["Organism.Sample.Barcode"]
            animal_of[o] = r["From.Organism"]
            try:
                days = (_date(r["Date.of.Death..mm.dd.yyyy."]) - _date(r["Date.of.Birth"])).days
                age_of[o] = f"{days / 7:.1f}"
            except (KeyError, ValueError):
                pass
    else:
        for r in csv.DictReader(open(path), delimiter="\t"):
            animal_of[r["orsam"]] = r["mouse"]
            if r.get("age_weeks"):
                age_of[r["orsam"]] = r["age_weeks"]
    return animal_of, age_of


def main(gsm_path, runs_path, samples_out, units_out, animals_path=None, anonymise=False):
    gsms = list(csv.DictReader(open(gsm_path), delimiter="\t"))
    runs = defaultdict(list)
    for r in csv.DictReader(open(runs_path), delimiter="\t"):
        runs[r["gsm"]].append(r["srr"])
    animal_of, age_of = read_animals(animals_path) if animals_path else ({}, {})
    if animals_path:
        if anonymise:
            ids = {m: f"M{i + 1:02d}" for i, m in enumerate(sorted(set(animal_of.values())))}
            animal_of = {o: ids[m] for o, m in animal_of.items()}
    by_lib = defaultdict(list)
    for g in gsms:
        by_lib[g["orsam"]].append(g)
    n_units = 0
    missing = []
    with open(samples_out, "w") as s, open(units_out, "w") as u:
        s.write("sample\tanimal\tline\tmode\ttissue\tsex\tdiet\tage\tlibrary\n")
        u.write("sample\tunit\tlayout\tsrr\n")
        rows = []
        for orsam, gs in by_lib.items():
            gs.sort(key=lambda g: g["gsm"])
            g = gs[0]
            meta = {(x["tissue"], x["strain"], x["diet"], x["sex"]) for x in gs}
            if len(meta) != 1:
                sys.exit(f"{orsam}: GEO samples disagree on metadata: {meta}")
            srrs = sorted({srr for x in gs for srr in runs.get(x["gsm"], [])})
            if not srrs:
                missing.append(g["gsm"])
                continue
            rows.append((TISSUE[g["tissue"]], STRAIN[g["strain"]], g["gsm"], orsam,
                         DIET[g["diet"]], SEX[g["sex"]], srrs))
        for tissue, line, gsm, orsam, diet, sex, srrs in sorted(rows):
            animal = animal_of.get(orsam, orsam)
            s.write(f"{gsm}\t{animal}\t{line}\tinbred\t{tissue}\t{sex}\t{diet}\t{age_of.get(orsam, '')}\t{orsam}\n")
            for srr in srrs:
                # SRA labels some paired runs SINGLE; fetch_sra splits by content
                u.write(f"{gsm}\t{srr}\tPE\t{srr}\n")
                n_units += 1
    if missing:
        sys.exit(f"no SRA runs for {len(missing)} GEO samples, e.g. {missing[:3]}")
    print(f"{len(rows)} libraries, {n_units} runs -> {samples_out}, {units_out}; "
          f"{len(animal_of)} libraries mapped to animals")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if a != "--anonymise"]
    main(*args, anonymise="--anonymise" in sys.argv)
