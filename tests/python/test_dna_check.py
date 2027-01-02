"""Tests for scripts/dna_check_sheets.py and scripts/dna_check_compare.py."""
import csv
import gzip
import sys
from pathlib import Path

import pysam
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import dna_check_compare as cmp  # noqa: E402
import dna_check_sheets as sheets  # noqa: E402

SEQ = "ACGT" * 100                       # position p (1-based) has base "ACGT"[(p - 1) % 4]


def bam(path, alts, depth=70, fmt="wc", fa=None):
    """`depth` 100 bp reads over 1-101; alts = {pos: (base, n reads)}."""
    head = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 400}]}
    with pysam.AlignmentFile(path, fmt, header=head, reference_filename=fa) as f:
        for i in range(depth):
            seq = list(SEQ[:100])
            for pos, (b, n) in alts.items():
                if i < n:
                    seq[pos - 1] = b
            r = pysam.AlignedSegment(f.header)
            r.query_name, r.flag, r.reference_id, r.reference_start = f"r{i}", 0, 0, 0
            r.mapping_quality, r.cigarstring, r.query_sequence = 60, "100M", "".join(seq)
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            f.write(r)
    pysam.index(str(path))


def table(path, rows):
    op = gzip.open if str(path).endswith(".gz") else open
    path.parent.mkdir(parents=True, exist_ok=True)
    with op(path, "wt") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def call(sample, pos, alt, vaf, primary="TRUE", passed="TRUE", filters="PASS", **k):
    return dict(dict(sample=sample, chrom="1", pos=pos, ref=SEQ[pos - 1], alt=alt, vaf=vaf, depth=100, filters=filters,
                     primary=primary, primary_eligible="TRUE", editing_class="FALSE", c2u_class="FALSE",
                     homopolymer_run="FALSE", class_tx="x"), **{"pass": passed}, **k)


def test_compare_end_to_end(tmp_path, monkeypatch):
    fa = tmp_path / "results/refs/GRCm39/genome.fa"
    fa.parent.mkdir(parents=True)
    fa.write_text(f">1\n{SEQ}\n")
    pysam.faidx(str(fa))
    (tmp_path / "dna/calls").mkdir(parents=True)
    (tmp_path / "results/bam/GRCm39").mkdir(parents=True)
    table(tmp_path / "config/samples_b6_dna_check.tsv",
          [dict(sample=s, animal=a, tissue=t) for s, a, t in
           (("L1", "m1", "liver"), ("T1", "m1", "tumour"), ("L2", "m2", "liver"), ("T2", "m2", "tumour"))])
    dna = {"L1": {10: ("G", 8), 40: ("A", 1), 50: ("A", 35)},
           "T1": {20: ("C", 30), 50: ("A", 35), 60: ("A", 14)},
           "L2": {70: ("T", 35)},
           "T2": {20: ("C", 30)}}         # recurrent tumour mutation: not inherited
    for s, alts in dna.items():
        bam(tmp_path / f"dna/{s}.cram", alts, fa=str(fa))
        bam(tmp_path / f"results/bam/GRCm39/{s}.bam", {20: ("C", 30), 60: ("A", 1)}, fmt="wb")
        (tmp_path / f"results/callable/GRCm39").mkdir(parents=True, exist_ok=True)
        (tmp_path / f"results/callable/GRCm39/{s}.bed").write_text("1\t0\t65\n")
    table(tmp_path / "results/calls/GRCm39/inbred-B6.burden.tsv",
          [dict(sample=s, callable_bp=2e6) for s in dna])
    table(tmp_path / "results/calls/GRCm39/inbred-B6.calls.tsv.gz", [
        call("L1", 10, "G", 0.1),                                                   # confirmed
        call("L1", 30, "A", 0.1),                                                   # absent
        call("L1", 40, "A", 0.1),                                                   # one read
        call("L1", 31, "A", 0.02),                                                  # too shallow for this VAF
        call("L1", 50, "G" if SEQ[49] == "A" else "A", 0.3),                        # in the mouse's other DNA
        call("L1", 70, "T", 0.3),                                                   # in another mouse's liver
        call("L1", 33, "T", 0.1, primary="FALSE", homopolymer_run="TRUE"),
        call("T1", 20, "C", 0.45, primary="FALSE", passed="FALSE", filters="high_vaf"),
        call("T1", 21, "C", 0.45, primary="FALSE", passed="FALSE", filters="high_vaf;strand"),   # not used
        call("T1", 22, "A", 0.45, primary="FALSE", passed="FALSE", filters="high_vaf", primary_eligible="FALSE"),
    ])
    (tmp_path / "dna/calls/T1.tsv").write_text("1\t20\tT\tC\t0.43\n1\t60\tT\tA\t0.2\n1\t90\tC\tA\t0.4\n")
    monkeypatch.setattr(sys, "argv", ["x", "--root", str(tmp_path), "--out", str(tmp_path / "out")])
    cmp.main()
    got = {(r["sample"], int(r["pos"])): (r["set"], r["status"]) for r in cmp.read_tsv(str(tmp_path / "out/calls.tsv"))}
    assert got == {("L1", 10): ("primary", "confirmed"), ("L1", 30): ("primary", "absent"),
                   ("L1", 40): ("primary", "one_read"), ("L1", 31): ("primary", "too_shallow"),
                   ("L1", 50): ("primary", "inherited"), ("L1", 70): ("primary", "inherited"),
                   ("L1", 33): ("homopolymer_run", "absent"), ("T1", 20): ("high_vaf", "confirmed")}
    s = {(r["tissue"], r["set"]): r for r in cmp.read_tsv(str(tmp_path / "out/summary.tsv")) if r["class_tx"] == "all"}
    p = s["liver", "primary"]
    assert (p["n"], p["share_confirmed"], p["callable_mb"], p["absent_per_mb"]) == ("6", "0.500", "4.0", "0.25")
    rec = {r["dna_vaf_from"]: r for r in cmp.read_tsv(str(tmp_path / "out/recall.tsv"))}
    assert [rec["0.4"][k] for k in ("dna_mutations", "rna_any_alt", "rna_alt3", "called")] == ["1", "1", "1", "1"]
    assert [rec["0.2"][k] for k in ("dna_mutations", "rna_any_alt", "rna_alt3", "called")] == ["1", "1", "0", "0"]


def test_exact_ci():
    assert cmp.exact_ci(4, 4) == pytest.approx((0.3976, 1.0), abs=1e-3)
    assert cmp.exact_ci(0, 10) == pytest.approx((0.0, 0.3085), abs=1e-3)
    assert cmp.exact_ci(5, 10) == pytest.approx((0.1871, 0.8129), abs=1e-3)


def test_committed_sheets_agree():
    rd = lambda n: list(csv.DictReader(open(ROOT / "config" / n), delimiter="\t"))  # noqa: E731
    s, u, d, f = (rd(f"{n}_b6_dna_check.tsv") for n in ("samples", "units", "dna", "downloads"))
    assert [x["tissue"] for x in s] == ["liver"] * 12 + ["tumour"] * 6
    livers = {x["animal"] for x in s[:12]}
    assert len(livers) == 12 and len({x["animal"] for x in s[12:]} & livers) == 6
    names = {x["sample"] for x in s}
    assert {x["sample"] for x in u} == {x["sample"] for x in d} == names
    assert {(x["kind"], x["sample"], x["fq1"], x["fq2"]) for x in f} == {
        (kind, x["sample"], x["fq1"], x["fq2"]) for kind, t in (("rna", u), ("dna", d)) for x in t}
    assert len(f) == len({x["run"] for x in f}) == len(u) + len(d)
    for x in f:
        assert x["url"] == sheets.SRA.format(x["run"])
        assert int(x["etag"].split("-")[1]) == -(-int(x["bytes"]) // (8 << 20))    # 8 MiB parts, as the download script assumes
