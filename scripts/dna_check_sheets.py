#!/usr/bin/env python3
"""Sheets for checking RNA calls against DNA from the same tissue sample.

    python scripts/dna_check_sheets.py SDRF ENA_REPORT [ENA_REPORT ...]

Study (Aitken et al. 2026, Nature, doi 10.1038/s41586-026-10821-z): mouse
livers and liver tumours with whole-genome DNA (PRJEB15138, PRJEB37808) and
stranded total RNA (E-MTAB-16391) extracted from the same sample. The RNA
reads are 2x75, although the ArrayExpress record says 150 bp (read from the
first record of six runs, Jan 2027); the DNA is 2x150.

Takes the study's RNA sheet (E-MTAB-16391.sdrf.txt) and ENA read_run file
reports with run_accession, sample_accession and sample_title. Keeps the C57BL/6J livers without tumour (RNA and DNA
labels both "normal") and one dysplastic nodule from each of six of the same
mice, and writes to config/:

  samples_b6_dna_check.tsv, units_b6_dna_check.tsv   popsomatic sheets (RNA)
  dna_b6_dna_check.tsv         DNA: sample, animal, tissue, specimen, run, fq1, fq2
  downloads_b6_dna_check.tsv   every run: kind, sample, run, fq1, fq2, url, bytes, etag

The DNA `sample` is the RNA library name, so the two pair up by name. Mice are
renamed B6D01..B6D12. Reads come from the public copy of SRA on Amazon, not
from EBI, whose server cut off and refused downloads (Jan 2027); its sizes and
checksums are looked up when the sheets are made.
"""
import csv
import re
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

N_TUMOURS = 6
SRA = "https://sra-pub-run-odp.s3.amazonaws.com/sra/{0}/{0}"


def sra_object(run):
    """[url, bytes, etag] of a run's .sra file on Amazon."""
    url = SRA.format(run)
    with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as r:
        return [url, r.headers["Content-Length"], r.headers["ETag"].strip('"')]


def rna_libraries(path):
    """{library: {specimen, strain, disease, treatment, sex, age, runs: {ERR}}}"""
    rows = list(csv.reader(open(path), delimiter="\t"))
    head = rows[0]
    col = {name: head.index(name) for name in (
        "Source Name", "Characteristics[individual]", "Characteristics[strain]", "Characteristics[disease]",
        "Factor Value[stimulus]", "Characteristics[sex]", "Characteristics[age]", "Comment[ENA_RUN]")}
    out = {}
    for r in rows[1:]:
        v = {k: r[i] for k, i in col.items()}
        lib = out.setdefault(v["Source Name"], dict(
            specimen=v["Characteristics[individual]"], strain=v["Characteristics[strain]"],
            disease=v["Characteristics[disease]"], treatment=v["Factor Value[stimulus]"],
            sex=v["Characteristics[sex]"], age=v["Characteristics[age]"], runs=set()))
        lib["runs"].add(v["Comment[ENA_RUN]"])
    return out


def dna_specimens(paths):
    """{specimen: {mouse, disease, runs: {ERR}}}"""
    out = {}
    for path in paths:
        for x in csv.DictReader(open(path), delimiter="\t"):
            m = re.search(r"individual (.+)$", x["sample_title"])
            if not m:
                continue
            t = x["sample_title"]
            disease = "normal" if " normal " in t else "HCC" if "HCC" in t else "dysplastic nodule"
            s = out.setdefault(x["sample_accession"], dict(mouse=m.group(1), disease=disease, runs=set()))
            s["runs"].add(x["run_accession"])
    return out


def choose(rna, dna):
    """[(library, tissue)]: the non-tumour livers, then one nodule per mouse."""
    ok = [(dna[r["specimen"]]["mouse"], r["specimen"], k) for k, r in rna.items()
          if r["strain"] == "C57BL/6J" and r["treatment"] == "DEN" and r["specimen"] in dna
          and dna[r["specimen"]]["disease"] == r["disease"]]
    livers = sorted(x for x in ok if rna[x[2]]["disease"] == "normal")
    mice = [x[0] for x in livers]
    if len(set(mice)) != len(mice):
        sys.exit("a mouse has two non-tumour livers")
    tumours = {}
    for m, spec, k in sorted(x for x in ok if rna[x[2]]["disease"] == "dysplastic nodule"):
        if m in mice and (m in tumours or len(tumours) < N_TUMOURS):
            tumours.setdefault(m, k)
    return [(k, "liver") for _, _, k in livers] + [(k, "tumour") for k in tumours.values()]


def write(path, cols, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")


def main(sdrf, reports, outdir="config"):
    rna, dna = rna_libraries(sdrf), dna_specimens(reports)
    chosen = choose(rna, dna)
    name = {}
    for k, _ in chosen:
        name.setdefault(dna[rna[k]["specimen"]]["mouse"], f"B6D{len(name) + 1:02d}")
    samples, units, dna_rows, files = [], [], [], []
    for k, tissue in chosen:
        r = rna[k]
        d = dna[r["specimen"]]
        a = name[d["mouse"]]
        samples.append([k, a, "B6", "inbred", tissue, {"male": "M", "female": "F"}[r["sex"]], "", "B6_DNA_CHECK", r["age"]])
        for run in sorted(r["runs"]):
            fq = [f"fastq/rna/{k}/{run}_{i}.fastq.gz" for i in (1, 2)]
            units.append([k, run, "PE", *fq])
            files.append(["rna", k, run, *fq])
        for run in sorted(d["runs"]):
            fq = [f"fastq/dna/{k}/{run}_{i}.fastq.gz" for i in (1, 2)]
            dna_rows.append([k, a, tissue, r["specimen"], run, *fq])
            files.append(["dna", k, run, *fq])
    with ThreadPoolExecutor(12) as pool:
        files = [f + o for f, o in zip(files, pool.map(sra_object, [f[2] for f in files]))]
    write(f"{outdir}/samples_b6_dna_check.tsv",
          ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "age"], samples)
    write(f"{outdir}/units_b6_dna_check.tsv", ["sample", "unit", "layout", "fq1", "fq2"], units)
    write(f"{outdir}/dna_b6_dna_check.tsv", ["sample", "animal", "tissue", "specimen", "run", "fq1", "fq2"], dna_rows)
    write(f"{outdir}/downloads_b6_dna_check.tsv", ["kind", "sample", "run", "fq1", "fq2", "url", "bytes", "etag"], files)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
