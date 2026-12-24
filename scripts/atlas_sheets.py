#!/usr/bin/env python3
"""Sample and unit sheets for the B6 aging atlas, from GEO, BioSample and ENA.

    python scripts/atlas_sheets.py config/samples_b6_aging_pilot.tsv \\
        config/units_b6_aging_pilot.tsv [--ages 6 27] \\
        [--tissues liver kidney "left ventricle" colon] [--mouse-map FILE]

Study (Shavlakadze et al. 2026, Sci Adv, doi 10.1126/sciadv.ady8401):

  GSE314817 / PRJNA1250527  C57BL/6J from JAX, both sexes, 6/12/18/21/24/27
                            months, 24 tissues of the same 104 mice (2,432
                            libraries), rRNA-depleted stranded total RNA,
                            NovaSeq 2x76, about 125M pairs per library.

The defaults are the pilot: 4 tissues at the youngest and oldest age. One
kidney and one liver library are not in GEO, so it has 142 libraries of
36 mice, not 144. `--ages all --tissues all` gives the whole atlas.

GEO gives tissue, sex and age. The mouse is only in the BioSample record
(animal_ID), and the sheets do not carry it: mice are renamed B6A001...B6A104
in the order of the original IDs, over the whole atlas, so that a mouse keeps
its name when tissues or ages are added. --mouse-map writes the lookup table;
keep it out of git.

Needs network access to NCBI (GEO FTP over HTTPS, eutils) and the ENA portal API.
"""
import argparse
import collections
import csv
import gzip
import io
import re
import sys
import time
import urllib.parse
import urllib.request

GSE, PROJECT = "GSE314817", "PRJNA1250527"
SOFT = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{GSE[:-3]}nnn/{GSE}/soft/{GSE}_family.soft.gz"
ENA = (f"https://www.ebi.ac.uk/ena/portal/api/filereport?accession={PROJECT}&result=read_run"
       "&fields=run_accession,sample_accession,library_layout&format=tsv")
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
PILOT_AGES = ["6", "27"]
PILOT_TISSUES = ["liver", "kidney", "left ventricle", "colon"]
COLS = ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "age"]


def get(url, data=None, tries=6):
    if data is not None:
        data = urllib.parse.urlencode(data).encode()
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, data=data, timeout=120) as r:
                return r.read()
        except Exception as e:  # rate limits / transient errors
            if i == tries - 1:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(3 * (i + 1))


def geo_samples():
    """One dict per library: gsm, biosample, tissue, sex, age (months)."""
    out = []
    for line in gzip.decompress(get(SOFT)).decode().splitlines():
        if line.startswith("^SAMPLE"):
            out.append({"gsm": line.split("=", 1)[1].strip()})
        elif line.startswith("!Sample_characteristics_ch1"):
            key, _, val = line.split("=", 1)[1].strip().partition(":")
            out[-1][key.strip().lower()] = val.strip()
        elif line.startswith("!Sample_relation") and "BioSample:" in line:
            out[-1]["biosample"] = line.rsplit("/", 1)[1].strip()
    for s in out:
        age = re.fullmatch(r"(\d+) months", s.get("age", ""))
        sex = {"male": "M", "female": "F"}.get(s.get("sex", "").lower())
        if not age or not sex or s.get("strain") != "C57BL/6J" or not s.get("biosample"):
            sys.exit(f"cannot parse {s}")
        s.update(age=age.group(1), sex=sex, tissue=s["tissue"].lower())
    return out


def animal_ids(biosamples, batch=200):
    """BioSample accession -> submitted animal_ID."""
    out = {}
    for i in range(0, len(biosamples), batch):
        text = get(EFETCH, dict(db="biosample", rettype="full", retmode="text",
                                id=",".join(b[len("SAMN"):] for b in biosamples[i:i + batch]))).decode()
        for rec in re.split(r"\n\n+(?=\d+: )", text):
            acc = re.search(r"Accession: (SAMN\d+)", rec)
            ani = re.search(r'/animal[_ ]ID="([^"]+)"', rec, re.I)
            if acc and ani:
                out[acc.group(1)] = ani.group(1)
        time.sleep(0.5)
    missing = set(biosamples) - set(out)
    if missing:
        sys.exit(f"no animal_ID for {len(missing)} BioSamples, e.g. {sorted(missing)[:3]}")
    return out


def name_mice(samples):
    """Add `mouse` (submitted ID) -> `animal` (B6A001, ...) over all samples,
    after checking that every mouse has one sex, one age and one library per
    tissue."""
    per = collections.defaultdict(list)
    for s in samples:
        per[s["mouse"]].append(s)
    for mouse, ss in per.items():
        if len({(s["sex"], s["age"]) for s in ss}) != 1:
            sys.exit(f"mouse {mouse} has more than one sex or age")
        if len({s["tissue"] for s in ss}) != len(ss):
            sys.exit(f"mouse {mouse} has two libraries of one tissue")
    order = sorted(per, key=lambda m: [int(x) if x.isdigit() else x for x in re.split(r"(\d+)", m)])
    names = {m: f"B6A{i:03d}" for i, m in enumerate(order, 1)}
    for s in samples:
        s["animal"] = names[s["mouse"]]
    return names


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples_out")
    ap.add_argument("units_out")
    ap.add_argument("--ages", nargs="+", default=PILOT_AGES, help="months, or all")
    ap.add_argument("--tissues", nargs="+", default=PILOT_TISSUES, help="GEO tissue names, or all")
    ap.add_argument("--mouse-map", help="write animal, submitted animal_ID here (not for git)")
    a = ap.parse_args()

    samples = geo_samples()
    ids = animal_ids([s["biosample"] for s in samples])
    for s in samples:
        s["mouse"] = ids[s["biosample"]]
    names = name_mice(samples)

    for opt, key in ((a.ages, "age"), (a.tissues, "tissue")):
        if opt == ["all"]:
            continue
        unknown = set(opt) - {s[key] for s in samples}
        if unknown:
            sys.exit(f"no such {key}: {sorted(unknown)}; have {sorted({s[key] for s in samples})}")
        samples = [s for s in samples if s[key] in opt]
    samples.sort(key=lambda s: s["gsm"])

    runs = collections.defaultdict(list)
    for r in csv.DictReader(io.StringIO(get(ENA).decode()), delimiter="\t"):
        runs[r["sample_accession"]].append(r)

    with open(a.samples_out, "w") as sh, open(a.units_out, "w") as uh:
        sh.write("\t".join(COLS) + "\n")
        uh.write("sample\tunit\tlayout\tsrr\n")
        n_units = 0
        for s in samples:
            row = dict(sample=s["gsm"], animal=s["animal"], line="B6", mode="inbred",
                       tissue=s["tissue"].replace(" ", "_"), sex=s["sex"], diet="",
                       population="B6_AGING", age=s["age"])
            sh.write("\t".join(row[c] for c in COLS) + "\n")
            if not runs[s["biosample"]]:
                sys.exit(f"no run for {s['gsm']} ({s['biosample']})")
            for r in sorted(runs[s["biosample"]], key=lambda r: r["run_accession"]):
                layout = "PE" if r["library_layout"] == "PAIRED" else "SE"
                uh.write(f"{s['gsm']}\t{r['run_accession']}\t{layout}\t{r['run_accession']}\n")
                n_units += 1
    if a.mouse_map:
        with open(a.mouse_map, "w") as fh:
            fh.write("animal\tanimal_ID\n")
            fh.writelines(f"{n}\t{m}\n" for m, n in names.items())
    n = collections.Counter((s["tissue"], s["age"], s["sex"]) for s in samples)
    print(f"{len(samples)} samples, {n_units} units, {len({s['animal'] for s in samples})} mice", file=sys.stderr)
    for k, v in sorted(n.items()):
        print(*k, v, sep="\t", file=sys.stderr)


if __name__ == "__main__":
    main()
