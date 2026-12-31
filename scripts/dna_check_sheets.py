#!/usr/bin/env python3
"""Sheets for checking RNA calls against DNA from the same tissue sample.

    python scripts/dna_check_sheets.py SDRF ENA_REPORT [ENA_REPORT ...]

Study (Aitken et al. 2026, Nature, doi 10.1038/s41586-026-10821-z): mouse
livers and liver tumours with whole-genome DNA (PRJEB15138, PRJEB37808) and
stranded total RNA (E-MTAB-16391, 2x150) extracted from the same sample.

Takes the study's RNA sheet (E-MTAB-16391.sdrf.txt) and ENA read_run file
reports with run_accession, sample_accession, sample_title, submitted_bytes
and submitted_ftp. Keeps the C57BL/6J livers without tumour (RNA and DNA
labels both "normal") and one dysplastic nodule from each of six of the same
mice, and writes to config/:

  samples_b6_dna_check.tsv, units_b6_dna_check.tsv   popsomatic sheets (RNA)
  dna_b6_dna_check.tsv         DNA: sample, animal, tissue, specimen, run, fq1, fq2
  downloads_b6_dna_check.tsv   every file: kind, sample, path, url, bytes

The DNA `sample` is the RNA library name, so the two pair up by name. Mice are
renamed B6D01..B6D12. RNA file sizes are not in the sheet and are left empty.
"""
import csv
import re
import sys

N_TUMOURS = 6


def https(url):
    return "https://" + re.sub(r"^\w+://", "", url)


def rna_libraries(path):
    """{library: {specimen, strain, disease, treatment, sex, age, runs: {ERR: {1: url, 2: url}}}}"""
    rows = list(csv.reader(open(path), delimiter="\t"))
    head = rows[0]
    col = {name: head.index(name) for name in (
        "Source Name", "Characteristics[individual]", "Characteristics[strain]", "Characteristics[disease]",
        "Factor Value[stimulus]", "Characteristics[sex]", "Characteristics[age]", "Comment[ENA_RUN]",
        "Comment[FASTQ_URI]")}
    out = {}
    for r in rows[1:]:
        v = {k: r[i] for k, i in col.items()}
        lib = out.setdefault(v["Source Name"], dict(
            specimen=v["Characteristics[individual]"], strain=v["Characteristics[strain]"],
            disease=v["Characteristics[disease]"], treatment=v["Factor Value[stimulus]"],
            sex=v["Characteristics[sex]"], age=v["Characteristics[age]"], runs={}))
        url = v["Comment[FASTQ_URI]"]
        mate = int(re.search(r"_([12])\.fastq\.gz$", url).group(1))
        lib["runs"].setdefault(v["Comment[ENA_RUN]"], {})[mate] = url
    return out


def dna_specimens(paths):
    """{specimen: {mouse, disease, runs: [(ERR, [url1, url2], [bytes1, bytes2])]}}"""
    out = {}
    for path in paths:
        for x in csv.DictReader(open(path), delimiter="\t"):
            m = re.search(r"individual (.+)$", x["sample_title"])
            if not m:
                continue
            t = x["sample_title"]
            disease = "normal" if " normal " in t else "HCC" if "HCC" in t else "dysplastic nodule"
            s = out.setdefault(x["sample_accession"], dict(mouse=m.group(1), disease=disease, runs=[]))
            s["runs"].append((x["run_accession"], x["submitted_ftp"].split(";"), x["submitted_bytes"].split(";")))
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
        for run, mates in sorted(r["runs"].items()):
            fq = [f"fastq/rna/{k}/{run}_{i}.fastq.gz" for i in (1, 2)]
            units.append([k, run, "PE", *fq])
            files += [["rna", k, fq[i - 1], https(mates[i]), ""] for i in (1, 2)]
        for run, urls, sizes in sorted(d["runs"]):
            if len(urls) != 2 or len(sizes) != 2:
                sys.exit(f"{run}: expected two files")
            fq = [f"fastq/dna/{k}/{run}_{i}.fastq.gz" for i in (1, 2)]
            dna_rows.append([k, a, tissue, r["specimen"], run, *fq])
            files += [["dna", k, fq[i], https(urls[i]), sizes[i]] for i in (0, 1)]
    write(f"{outdir}/samples_b6_dna_check.tsv",
          ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "age"], samples)
    write(f"{outdir}/units_b6_dna_check.tsv", ["sample", "unit", "layout", "fq1", "fq2"], units)
    write(f"{outdir}/dna_b6_dna_check.tsv", ["sample", "animal", "tissue", "specimen", "run", "fq1", "fq2"], dna_rows)
    write(f"{outdir}/downloads_b6_dna_check.tsv", ["kind", "sample", "path", "url", "bytes"], files)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
