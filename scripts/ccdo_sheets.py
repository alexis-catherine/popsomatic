#!/usr/bin/env python3
"""Sample and unit sheets for the first CC and DO RNA-seq sets, from GEO and ENA.

    python scripts/ccdo_sheets.py do config/samples_do.tsv config/units_do.tsv
    python scripts/ccdo_sheets.py cc config/samples_cc.tsv config/units_cc.tsv

The two studies get separate sheets (and overlays config/do_jac.yaml,
config/cc_unc.yaml) so they can be run one after the other: the aging DO
set first, since older mice should carry more somatic mutations.

Studies (one `population` each, so each gets its own panel of normals and
spike-ins):

  CC_UNC   GSE199702 / PRJNA821207  58 CC lines x 1 male + 1 female, liver,
                                    kidney and heart of the same mice (348
                                    libraries, NovaSeq SE ~100 bp). No age or
                                    diet in GEO.
  DO_JAC   GSE121330 / PRJNA497073  DO kidney, JAC aging colony, 6/12/18 months,
                                    generations G8-G12, HiSeq SE100 (188 mice,
                                    often several runs per library)
           PRJNA510989              DO heart of the same mice (no GEO series;
                                    mouse number in the BioSample alias,
                                    e.g. Heart-1182-GES15-06300 = DO-1182)

DO mode needs two tissues per animal (the other tissue is the matched
normal), so only mice with both kidney and heart are kept: all 188 kidney
mice have a heart library; the heart-only mice are dropped and listed on
stderr. Sex, age (months) and generation of a heart come from the kidney
record of the same mouse.

Needs network access to NCBI (GEO FTP over HTTPS) and the ENA portal API.
"""
import argparse
import collections
import csv
import gzip
import io
import re
import sys
import time
import urllib.request

ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=run_accession,sample_alias,library_layout&format=tsv")


def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:  # rate limits / transient errors
            if i == tries - 1:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(5 * (i + 1))


def geo_samples(gse):
    """GSM -> {title, characteristics...} from the GEO SOFT family file."""
    url = (f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/soft/"
           f"{gse}_family.soft.gz")
    out, cur = {}, None
    for line in gzip.decompress(get(url)).decode().splitlines():
        if line.startswith("^SAMPLE"):
            cur = out.setdefault(line.split("=", 1)[1].strip(), {})
        elif cur is not None and line.startswith("!Sample_title"):
            cur["title"] = line.split("=", 1)[1].strip()
        elif cur is not None and line.startswith("!Sample_characteristics_ch1"):
            key, _, val = line.split("=", 1)[1].strip().partition(":")
            cur[key.strip().lower()] = val.strip()
    return out


def runs(project):
    rows = list(csv.DictReader(io.StringIO(get(ENA.format(project)).decode()), delimiter="\t"))
    by = collections.defaultdict(list)
    for r in rows:
        by[r["sample_alias"]].append(r)
    return by


def layout(r):
    return "PE" if r["library_layout"] == "PAIRED" else "SE"


def sex_code(s):
    s = s.strip().lower()
    return "M" if s.startswith("m") else "F" if s.startswith("f") else ""


def do_id(n):
    return f"DO-{int(n):04d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("study", choices=["do", "cc"])
    ap.add_argument("samples_out")
    ap.add_argument("units_out")
    a = ap.parse_args()
    samples, units = [], []

    def add_units(sample, rs):
        for r in sorted(rs, key=lambda r: r["run_accession"]):
            units.append(dict(sample=sample, unit=r["run_accession"], layout=layout(r), srr=r["run_accession"]))

    if a.study == "cc":
        cc_sheet(samples, add_units)
    else:
        do_sheet(samples, add_units)
    write(a, samples, units)


def cc_sheet(samples, add_units):
    # CC: GSE199702 / PRJNA821207
    geo, ena = geo_samples("GSE199702"), runs("PRJNA821207")
    for gsm, g in sorted(geo.items()):
        line = g["strain"].split("/")[0]                      # CC001/Unc -> CC001
        sex = sex_code(g["sex"])
        if not re.fullmatch(r"CC\d{3}", line) or not sex or gsm not in ena:
            sys.exit(f"CC: cannot parse {gsm} {g}")
        samples.append(dict(sample=gsm, animal=f"{line}_{sex}", line=line, mode="cc",
                            tissue=g["tissue"].lower(), sex=sex, diet="", population="CC_UNC",
                            age="", generation=""))
        add_units(gsm, ena[gsm])
    if len(geo) != len(ena):
        sys.exit(f"CC: {len(geo)} GEO samples vs {len(ena)} ENA samples")



def do_sheet(samples, add_units):
    # DO kidney: GSE121330 / PRJNA497073
    geo, ena = geo_samples("GSE121330"), runs("PRJNA497073")
    kidney = {}
    for gsm, g in sorted(geo.items()):
        mouse = do_id(g["title"].split("-")[1])
        gen = g["generation"].lstrip("Gg")
        kidney[mouse] = dict(sex=sex_code(g["sex"]), age=g["age"], generation=gen)
        samples.append(dict(sample=gsm, animal=mouse, line="DO", mode="do", tissue="kidney",
                            population="DO_JAC", diet="", **kidney[mouse]))
        add_units(gsm, ena[gsm])

    # DO heart: PRJNA510989 (BioSample aliases only)
    dropped = []
    for alias, rs in sorted(runs("PRJNA510989").items()):
        m = re.fullmatch(r"Heart-(\d+)-.*", alias)
        if not m:
            sys.exit(f"DO heart: cannot parse {alias}")
        mouse = do_id(m.group(1))
        if mouse not in kidney:
            dropped.append(alias)
            continue
        samples.append(dict(sample=alias, animal=mouse, line="DO", mode="do", tissue="heart",
                            population="DO_JAC", diet="", **kidney[mouse]))
        add_units(alias, rs)
    print(f"DO heart without a kidney library (dropped): {', '.join(dropped) or 'none'}", file=sys.stderr)


def write(a, samples, units):

    cols = ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "age", "generation"]
    with open(a.samples_out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in samples:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    with open(a.units_out, "w") as fh:
        fh.write("sample\tunit\tlayout\tsrr\n")
        for u in units:
            fh.write(f"{u['sample']}\t{u['unit']}\t{u['layout']}\t{u['srr']}\n")
    c = collections.Counter((s["population"], s["tissue"]) for s in samples)
    print(f"{len(samples)} samples, {len(units)} units: {dict(c)}", file=sys.stderr)


if __name__ == "__main__":
    main()
