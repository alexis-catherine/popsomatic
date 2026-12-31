"""Unit tests for rna_homalt.py (genome hom-alt sites from the cohort pileup)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import rna_homalt  # noqa: E402

ROWS = [
    # hom-alt in both mice of the line -> kept
    "1\t100\tC\tT,<*>\tm1\t0,8,0\t0,4,0\t0,4,0",
    "1\t100\tC\tT,<*>\tm2\t1,9,0\t1,4,0\t0,5,0",
    # pooled AF high but one mouse clearly not hom-alt -> dropped
    "1\t200\tA\tG,<*>\tm1\t0,20,0\t0,10,0\t0,10,0",
    "1\t200\tA\tG,<*>\tm2\t3,3,0\t2,1,0\t1,2,0",
    # too shallow -> dropped
    "1\t300\tG\tA,<*>\tm1\t0,4,0\t0,2,0\t0,2,0",
    "1\t300\tG\tA,<*>\tm2\t0,4,0\t0,2,0\t0,2,0",
    # other genome's sample only -> ignored
    "1\t400\tT\tC,<*>\tother\t0,30,0\t0,15,0\t0,15,0",
    # reference site
    "2\t50\tA\t<*>\tm1\t12,0\t6,0\t6,0",
    # per-sample ALT lists differ; pooled by allele
    "2\t60\tG\tC,<*>\tm1\t0,6,0\t0,3,0\t0,3,0",
    "2\t60\tG\tC,T,<*>\tm2\t0,6,1,0\t0,3,0,0\t0,3,1,0",
]


def test_call_sites():
    sites = rna_homalt.parse_counts(ROWS, {"m1", "m2"})
    calls = rna_homalt.call_sites(sites)
    got = sorted((c, p, r, a) for c, p, r, a, _, _ in calls)
    assert got == [("1", 100, "C", "T"), ("2", 60, "G", "C")]


def test_write_outputs(tmp_path):
    calls = [("2", 60, "G", "C", 13, 0.92), ("1", 100, "C", "T", 18, 0.94)]
    vcf, bed = tmp_path / "x.vcf", tmp_path / "x.bed"
    n = rna_homalt.write_outputs(calls, "BXD1", [("1", 1000), ("2", 500)], vcf, bed)
    assert n == 2
    body = [l for l in vcf.read_text().splitlines() if not l.startswith("#")]
    assert [l.split("\t")[:2] for l in body] == [["1", "100"], ["2", "60"]]
    assert body[0].endswith("GT\t1/1")
    assert bed.read_text() == "1\t99\t100\n2\t59\t60\n"


def test_stream_matches_whole_table():
    whole = rna_homalt.call_sites(rna_homalt.parse_counts(ROWS, {"m1", "m2"}))
    streamed = rna_homalt.call_sites(rna_homalt.iter_sites(ROWS, {"m1", "m2"}))
    assert sorted(whole) == sorted(streamed)
    assert rna_homalt.call_sites.n_sites == 5  # 1:400 belongs to another genome
