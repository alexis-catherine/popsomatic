"""Unit tests for workflow/scripts/strand_opportunity.py."""
import sys
from pathlib import Path
from types import SimpleNamespace

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import strand_opportunity as so  # noqa: E402


def test_subtract_and_merge():
    assert so.merge([(5, 10), (0, 3), (8, 12)]) == [(0, 3), (5, 12)]
    assert so.subtract([(0, 10), (20, 30)], [(3, 5), (8, 22), (29, 40)]) == [(0, 3), (5, 8), (22, 29)]
    assert so.subtract([(0, 10)], []) == [(0, 10)]


def test_sense_contexts(tmp_path):
    #          0         1         2
    #          0123456789012345678901234567
    seq = "AACGTACGGATCCATGCAAGTCCGTTAG"
    fa = tmp_path / "g.fa"
    fa.write_text(f">1\n{seq}\n")
    pysam.faidx(str(fa))
    genes = tmp_path / "genes.bed"
    # + gene 2-10, - gene 8-16 (overlap 8-10 has no strand), - gene 20-26
    genes.write_text("1\t2\t10\tg1\tA\t+\tpc\n1\t8\t16\tg2\tB\t-\tpc\n1\t20\t26\tg3\tC\t-\tpc\n")
    bed = tmp_path / "c.bed"
    bed.write_text("1\t0\t12\n1\t18\t24\n")
    out = tmp_path / "o.tsv"
    sm = SimpleNamespace(input=SimpleNamespace(fa=str(fa), bed=str(bed), genes=str(genes)),
                         output=[str(out)], wildcards=SimpleNamespace(sample="s"))
    so.main(sm)
    rows = [line.split("\t") for line in out.read_text().splitlines()[1:]]
    got = {r[1]: int(r[2]) for r in rows}
    assert len(rows) == 65 and all(r[0] == "s" for r in rows)
    comp = str.maketrans("ACGT", "TGCA")
    want = {}
    for k in range(2, 8):       # + only, callable
        t = seq[k - 1:k + 2]
        want[t] = want.get(t, 0) + 1
    for k in list(range(10, 12)) + list(range(20, 24)):   # - only, callable
        t = seq[k - 1:k + 2].translate(comp)[::-1]
        want[t] = want.get(t, 0) + 1
    assert {k: v for k, v in got.items() if v and k != "unknown"} == want
    assert got["unknown"] == 18 - sum(want.values())
