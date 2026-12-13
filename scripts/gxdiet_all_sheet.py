#!/usr/bin/env python3
"""Sample and unit sheets for every GxDiet library (all tissues, B6/NZO/CAST).

Inputs (both made from public NCBI records; see docs/chpc_quickstart.md):
  gsm.tsv   one row per GEO sample of SuperSeries GSE235498 (columns gsm, srx,
            orsam, tissue, strain, diet, sex, series, title), from
            https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235498&targ=gsm&form=text&view=brief
  runs.tsv  SRA runs (columns srr, srx, gsm, ...), from eutils efetch rettype=runinfo
Optional:
  animals.tsv  two columns, orsam and animal: the mouse each library came from.
               GEO has no mouse ID (the ORSAM barcode is per library), so without
               this file each library is its own "animal": cross-tissue filters
               and mosaic calling then see one tissue per animal and do nothing.

Usage: gxdiet_all_sheet.py gsm.tsv runs.tsv samples.tsv units.tsv [animals.tsv]

One sample per library (ORSAM). The 45 islet libraries appear in both islet
series (GSE234956, GSE235481) with separate runs; their runs become units of
one sample, named by the lower GSM. Sample IDs are GSMs, as in the liver sheet,
so downloads already made for the liver pilot are reused.
"""
import csv
import sys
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


def main(gsm_path, runs_path, samples_out, units_out, animals_path=None):
    gsms = list(csv.DictReader(open(gsm_path), delimiter="\t"))
    runs = defaultdict(list)
    for r in csv.DictReader(open(runs_path), delimiter="\t"):
        runs[r["gsm"]].append(r["srr"])
    animal_of = {}
    if animals_path:
        for r in csv.reader(open(animals_path), delimiter="\t"):
            if r and r[0].startswith("ORSAM"):
                animal_of[r[0]] = r[1]
    by_lib = defaultdict(list)
    for g in gsms:
        by_lib[g["orsam"]].append(g)
    n_units = 0
    missing = []
    with open(samples_out, "w") as s, open(units_out, "w") as u:
        s.write("sample\tanimal\tline\tmode\ttissue\tsex\tdiet\tlibrary\n")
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
            s.write(f"{gsm}\t{animal}\t{line}\tinbred\t{tissue}\t{sex}\t{diet}\t{orsam}\n")
            for srr in srrs:
                # SRA labels some paired runs SINGLE; fetch_sra splits by content
                u.write(f"{gsm}\t{srr}\tPE\t{srr}\n")
                n_units += 1
    if missing:
        sys.exit(f"no SRA runs for {len(missing)} GEO samples, e.g. {missing[:3]}")
    print(f"{len(rows)} libraries, {n_units} runs -> {samples_out}, {units_out}; "
          f"{len(animal_of)} libraries mapped to animals")


if __name__ == "__main__":
    main(*sys.argv[1:])
