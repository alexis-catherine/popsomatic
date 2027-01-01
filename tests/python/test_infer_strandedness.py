"""Unit tests for workflow/scripts/infer_strandedness.py (run: python -m pytest tests/python)."""
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import infer_strandedness  # noqa: E402

REF = "ACGT" * 250  # 1 kb


def run(tmp_path, flags):
    bam = str(tmp_path / "t.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": len(REF)}]}
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for i, flag in enumerate(flags):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start = f"r{i}", 0, 100 + i
            a.query_sequence, a.cigarstring, a.flag, a.mapping_quality = REF[100 + i:150 + i], "50M", flag, 60
            a.query_qualities = pysam.qualitystring_to_array("I" * 50)
            out.write(a)
    pysam.index(bam)
    genes = tmp_path / "genes.bed"
    genes.write_text("1\t50\t900\tg1\tA\t+\n")
    sm = SimpleNamespace(input=SimpleNamespace(bam=bam, genes=str(genes)), output=[str(tmp_path / "o.tsv")],
                         params=SimpleNamespace(mapq=10, forced="auto"), wildcards=SimpleNamespace(sample="s"))
    infer_strandedness.main(sm)
    rows = [line.rstrip("\n").split("\t") for line in open(sm.output[0])]
    return dict(zip(rows[0], rows[1]))


def test_single_end_reverse(tmp_path):
    r = run(tmp_path, [16] * 20)  # single-end reads, all antisense
    assert r["strandedness"] == "reverse" and float(r["paired_frac"]) == 0.0


def test_paired_end_reverse(tmp_path):
    # read 1 of pairs (flag 1 + 64), antisense (16); read 2 is not counted
    r = run(tmp_path, [1 + 64 + 16] * 20 + [1 + 128] * 20)
    assert r["strandedness"] == "reverse" and float(r["paired_frac"]) == 1.0
