#!/usr/bin/env python3
"""Sample and unit sheets for the three BXD RNA-seq studies, from GEO and SRA.

    python scripts/bxd_sheets.py config/samples_bxd.tsv config/units_bxd.tsv [--geno BXD.geno]

Studies (one `population` each, so each is called with its own panel of
normals and spike-ins, as in the BXD analysis plan):

  BXD_liver  GSE310411 / PRJNA1365900   aging liver, NIA colony, PE150, CD vs HF
  BXD_heart  GSE348752 / PRJNA1536330   ventricle, HFD + L-NAME, males, PE150
             GSE347831 / PRJNA1531475   companion set; only its B6, DBA/2J and
                                        BXD mice are kept (the rest are other
                                        inbred strains)
  BXD_cecum  PRJNA953833                host cecum RNA-seq only (the project also
                                        holds metagenomes and metatranscriptomes),
                                        SE75; same NIA colony as the liver

Lines are named as in GeneNetwork's BXD.geno (BXD89/RwwJ -> BXD89); the
parents are B6 and DBA2J and the F1s B6D2F1 / D2B6F1 (genotypes.bxd.fixed_lines
gives them a genotype, since BXD.geno has no parent columns). `animal` is the
NIA CaseID for liver and cecum (leading zeros dropped), so the 19 mice with
both tissues share an ID; heart mice are their GSM. `age` is in days (blank
for heart: one age, 7-14 weeks). With --geno, lines missing from the .geno
file (and not fixed) are reported.

Needs network access to NCBI (GEO FTP over HTTPS and E-utilities).
"""
import argparse
import csv
import io
import re
import sys
import tarfile
import time
import urllib.request
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
NS = "{http://www.ncbi.nlm.nih.gov/geo/info/MINiML}"
FIXED = {"B6", "DBA2J", "B6D2F1", "D2B6F1"}


def get(url, tries=5):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:  # NCBI rate limits / transient errors
            if i == tries - 1:
                raise
            print(f"retry {url}: {e}", file=sys.stderr)
            time.sleep(5 * (i + 1))


def miniml(gse):
    url = (f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/miniml/"
           f"{gse}_family.xml.tgz")
    tf = tarfile.open(fileobj=io.BytesIO(get(url)))
    xml = next(m for m in tf.getmembers() if m.name.endswith(".xml"))
    root = ET.parse(tf.extractfile(xml)).getroot()
    out = {}
    for s in root.findall(NS + "Sample"):
        ch = {c.get("tag"): (c.text or "").strip() for c in s.iter(NS + "Characteristics")}
        srx = [r.get("target").rsplit("=", 1)[-1] for r in s.findall(NS + "Relation")
               if r.get("type") == "SRA"]
        out[s.get("iid")] = dict(title=s.findtext(NS + "Title"), ch=ch, srx=srx)
    return out


def runinfo(bioproject):
    s = get(f"{EUTILS}/esearch.fcgi?db=sra&term={bioproject}&usehistory=y&retmax=0").decode()
    we = re.search(r"<WebEnv>([^<]+)", s).group(1)
    qk = re.search(r"<QueryKey>([^<]+)", s).group(1)
    time.sleep(0.4)
    t = get(f"{EUTILS}/efetch.fcgi?db=sra&rettype=runinfo&retmode=text&query_key={qk}&WebEnv={we}")
    return [r for r in csv.DictReader(io.StringIO(t.decode())) if r.get("Run", "").startswith(("SRR", "ERR", "DRR"))]


def biosample_attrs(accs):
    out = {}
    for i in range(0, len(accs), 100):
        x = get(f"{EUTILS}/efetch.fcgi?db=biosample&id={','.join(accs[i:i + 100])}&retmode=xml")
        for b in ET.fromstring(x).findall("BioSample"):
            out[b.get("accession")] = {a.get("attribute_name"): (a.text or "").strip()
                                       for a in b.iter("Attribute")}
        time.sleep(0.4)
    return out


def line_name(strain):
    s = strain.strip()
    if s in ("C57BL/6J",):
        return "B6"
    if s in ("DBA/2J", "DBA2/2J"):
        return "DBA2J"
    if s in ("B6D2F1", "D2B6F1"):
        return s
    m = re.match(r"^(BXD\d+[a-z]?)(/|$)", s)
    return m.group(1) if m else None


def animal_case(caseid):
    return "NIA" + caseid.strip().lstrip("0")


def sex_code(s):
    s = s.strip().lower()
    return {"f": "F", "female": "F", "m": "M", "male": "M"}.get(s, s)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples_out")
    ap.add_argument("units_out")
    ap.add_argument("--geno", help="GeneNetwork BXD.geno, to check line names")
    a = ap.parse_args()

    samples, units = [], []

    def add_units(sample, runs):
        for r in sorted(runs, key=lambda r: r["Run"]):
            units.append(dict(sample=sample, unit=r["Run"],
                              layout="PE" if r["LibraryLayout"] == "PAIRED" else "SE", srr=r["Run"]))

    # --- liver -------------------------------------------------------------
    by_srx = {}
    for r in runinfo("PRJNA1365900"):
        by_srx.setdefault(r["Experiment"], []).append(r)
    for gsm, s in sorted(miniml("GSE310411").items()):
        ch = s["ch"]
        line = line_name(ch["strain"])
        runs = [r for x in s["srx"] for r in by_srx.get(x, [])]
        if line is None or not runs:
            print(f"liver: skip {gsm} {ch.get('strain')} runs={len(runs)}", file=sys.stderr)
            continue
        samples.append(dict(sample=gsm, animal=animal_case(ch["caseid"]), line=line, mode="bxd",
                            tissue="liver", sex=sex_code(ch["Sex"]), diet=ch["treatment"],
                            population="BXD_liver", age=ch["age"]))
        add_units(gsm, runs)

    # --- heart (two GEO series) -------------------------------------------
    for gse, bp, key in [("GSE348752", "PRJNA1536330", "genotype"), ("GSE347831", "PRJNA1531475", "strain")]:
        by_srx = {}
        for r in runinfo(bp):
            by_srx.setdefault(r["Experiment"], []).append(r)
        time.sleep(0.4)
        for gsm, s in sorted(miniml(gse).items()):
            line = line_name(s["ch"][key])
            runs = [r for x in s["srx"] for r in by_srx.get(x, [])]
            if line is None:
                continue  # other inbred strains in GSE347831
            if not runs:
                print(f"heart: skip {gsm} (no SRA runs)", file=sys.stderr)
                continue
            samples.append(dict(sample=gsm, animal=gsm, line=line, mode="bxd", tissue="heart",
                                sex="M", diet="HFD_LNAME", population="BXD_heart", age=""))
            add_units(gsm, runs)

    # --- cecum (host transcriptome runs only) ------------------------------
    runs = [r for r in runinfo("PRJNA953833")
            if r["LibraryStrategy"] == "RNA-Seq" and r["LibrarySource"] == "TRANSCRIPTOMIC"]
    attrs = biosample_attrs(sorted({r["BioSample"] for r in runs}))
    by_bs = {}
    for r in runs:
        by_bs.setdefault(r["BioSample"], []).append(r)
    for bs, rs in sorted(by_bs.items()):
        at = attrs[bs]
        line = line_name(at["strain"])
        if line is None:
            print(f"cecum: skip {bs} {at.get('strain')}", file=sys.stderr)
            continue
        samples.append(dict(sample=bs, animal=animal_case(at["CaseID"]), line=line, mode="bxd",
                            tissue="cecum", sex=sex_code(at["sex"]), diet=at["diet"],
                            population="BXD_cecum", age=at["age"]))
        add_units(bs, rs)

    # same animal must not appear twice in one tissue
    seen = {}
    for s in samples:
        k = (s["animal"], s["tissue"])
        if k in seen:
            sys.exit(f"animal {s['animal']} has two {s['tissue']} samples: {seen[k]} {s['sample']}")
        seen[k] = s["sample"]

    cols = ["sample", "animal", "line", "mode", "tissue", "sex", "diet", "population", "age"]
    with open(a.samples_out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in samples:
            fh.write("\t".join(str(s[c]) for c in cols) + "\n")
    with open(a.units_out, "w") as fh:
        fh.write("sample\tunit\tlayout\tsrr\n")
        for u in units:
            fh.write(f"{u['sample']}\t{u['unit']}\t{u['layout']}\t{u['srr']}\n")

    by_pop = {}
    for s in samples:
        by_pop.setdefault(s["population"], set()).add(s["line"])
    for p, ls in sorted(by_pop.items()):
        n = sum(s["population"] == p for s in samples)
        print(f"{p}: {n} samples, {len(ls)} lines", file=sys.stderr)
    print(f"{len(units)} SRA runs", file=sys.stderr)

    if a.geno:
        header = next(l.rstrip("\n").split("\t") for l in open(a.geno) if not l.startswith(("#", "@")) and l.strip())
        missing = sorted({s["line"] for s in samples} - set(header) - FIXED)
        if missing:
            sys.exit(f"lines not in {a.geno}: {missing}")
        print(f"all lines found in {a.geno} (or fixed: {sorted(FIXED)})", file=sys.stderr)


if __name__ == "__main__":
    main()
