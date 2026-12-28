"""Unit tests for homopolymer_opportunity.py."""
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
from homopolymer_opportunity import blocked, run_length  # noqa: E402


def test_run_length():
    assert run_length("CCTCG", "AAAAAT", "A") == 5
    assert run_length("GTTTT", "TTACC", "T") == 4  # the longer side, not the sum
    assert run_length("CAAAAC", "GAAAAA", "A") == 0  # the run must touch the site
    assert run_length("", "", "A") == 0


def test_blocked_only_the_allele_that_continues_the_run(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">1\nCTCGAAAAACTGN\n")
    pysam.faidx(str(fa))
    # 4 = G before the run, 10 = C after it, 3 = one base away, 13 = N
    got = blocked(pysam.FastaFile(str(fa)), [("1", 4), ("1", 10), ("1", 3), ("1", 13)], 5)
    assert got[("G", "A")] == [1, 1]
    assert got[("C", "A")] == [2, 1]
    assert sum(n for n, _ in got.values()) == 9
    assert sum(k for _, k in got.values()) == 2
    assert sum(k for _, k in blocked(pysam.FastaFile(str(fa)), [("1", 4)], 6).values()) == 0
