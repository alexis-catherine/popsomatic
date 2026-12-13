#!/usr/bin/env python3
"""Build popsomatic sample and unit sheets from an ENA run table of a GxDiet
GEO series (e.g. liver GSE235054 = BioProject PRJNA984267).

Get the run table with:
  curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA984267&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout&format=tsv" > filereport.tsv

Usage: gxdiet_sheet.py filereport.tsv samples.tsv units.tsv

sample_title looks like "liver-44% fat+fiber-CAST/EiJ-M (ORSAM8962)". The
ORSAM barcode is used as the animal ID; 10% fat+fiber = control, 44% = HFHS.
"""
import csv
import re
import sys

STRAIN = {"C57BL/6J": "B6", "CAST/EiJ": "CAST", "NZO/HlLtJ": "NZO"}
DIET = {"10% fat+fiber": "control", "44% fat+fiber": "HFHS"}
TITLE = re.compile(r"(\w+)-(.+?)-(.+)-([MF]) \((ORSAM\d+)\)")

table, samples_out, units_out = sys.argv[1:4]
rows = list(csv.DictReader(open(table), delimiter="\t"))
with open(samples_out, "w") as s, open(units_out, "w") as u:
    s.write("sample\tanimal\tline\tmode\ttissue\tsex\tdiet\n")
    u.write("sample\tunit\tlayout\tsrr\n")
    for r in sorted(rows, key=lambda r: r["sample_title"]):
        m = TITLE.match(r["sample_title"])
        if not m:
            sys.exit(f"unrecognised sample_title: {r['sample_title']}")
        tissue, diet, strain, sex, animal = m.groups()
        layout = "PE" if r.get("library_layout", "PAIRED") == "PAIRED" else "SE"
        s.write(f"{r['sample_alias']}\t{animal}\t{STRAIN[strain]}\tinbred\t{tissue}\t{sex}\t{DIET[diet]}\n")
        u.write(f"{r['sample_alias']}\t{r['run_accession']}\t{layout}\t{r['run_accession']}\n")
print(f"{len(rows)} libraries -> {samples_out}, {units_out}")
