"""Unit tests for haplotype blocks (_haplo.py) and genome_mask.py."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
from _haplo import blocks_from_markers, call_haplotypes  # noqa: E402
import genome_mask  # noqa: E402

B, D = (0, 0), (1, 1)
MARKERS = [(1000, B), (3000, B), (5000, D), (7000, None), (9000, D), (11000, B)]


def test_gap_leaves_breakpoint_interval_without_haplotype():
    bl = blocks_from_markers(MARKERS, 20000)
    # 0-based half-open; marker positions are 1-based and stay in their block
    assert bl == [(0, 3000, B), (4999, 9000, D), (10999, 20000, B)]


def test_midpoint_is_the_old_behaviour():
    bl = blocks_from_markers(MARKERS, 20000, gap=False)
    assert bl == [(0, 4000, B), (4000, 10000, D), (10000, 20000, B)]


def test_het_call_is_unordered():
    assert call_haplotypes([0.45, 0.0, 0.55]) == call_haplotypes([0.55, 0.0, 0.45]) == (0, 2)


def test_mask_gaps_and_carried_indels():
    blocks = {"1": [(0, 3000, "B", "B"), (4999, 9000, "D", "D"), (10999, 20000, "B", "B")]}
    lens = {"1": 20000, "2": 5000}
    founders = {"B": "", "D": "DBA_2J"}
    indels = [
        ("1", 2000, 3, {"DBA_2J": "alt"}),      # in a B block: B6 has no indel -> kept
        ("1", 6000, 1, {"DBA_2J": "alt"}),      # in a D block -> masked +/- pad
        ("1", 8000, 1, {"DBA_2J": "ref"}),      # D carries the reference allele -> kept
        ("1", 8500, 1, {"DBA_2J": "unknown"}),  # missing genotype -> masked
        ("1", 4000, 1, {"DBA_2J": "alt"}),      # inside a gap: already masked
    ]
    mask, n_gap, n_indel = genome_mask.build_mask(blocks, {"1", "2"}, lens, indels, founders, pad=10)
    assert mask["1"] == [(3000, 4999), (5989, 6010), (8489, 8510), (9000, 10999)]
    # a contig the cohort has haplotypes for but this genome does not: all masked
    assert mask["2"] == [(0, 5000)]
    assert n_indel == 2 and n_gap == 1999 + 1999 + 5000


def test_gbrs_export_without_marker_ids(tmp_path):
    """GBRS >= 1.0 exports a '# A..H' matrix in grid order, without IDs."""
    sys.modules.setdefault("snakemake", type(sys)("snakemake"))
    import builtins
    builtins.snakemake = type("S", (), {"scriptdir": str(Path(genome_mask.__file__).parent)})
    import combine_gbrs
    p = tmp_path / "x.tsv"
    p.write_text("# A\tB\tC\tD\tE\tF\tG\tH\n" + "0.5\t0.5\t0\t0\t0\t0\t0\t0\n" + "0\t0\t0\t0\t0\t0\t1\t1\n")
    probs = combine_gbrs.read_export(p, ["m1", "m2"])
    assert probs["m1"][:2] == [0.5, 0.5] and probs["m2"][6:] == [0.5, 0.5]
    q = tmp_path / "y.tsv"
    q.write_text("marker\tA\tB\tC\tD\tE\tF\tG\tH\nm9\t1\t0\t0\t0\t0\t0\t0\t0\n")
    assert combine_gbrs.read_export(q)["m9"][0] == 1.0


def test_inbred_lines_get_homozygous_calls_only():
    mix = [0.45, 0.0, 0.0, 0.40, 0.15, 0.0, 0.0, 0.0]
    assert call_haplotypes(mix) == (0, 3)
    assert call_haplotypes(mix, allow_het=False) is None
    assert call_haplotypes([0.8, 0.2] + [0.0] * 6, allow_het=False) == (0, 0)


def test_combine_gbrs_unit_average(tmp_path):
    sys.modules.setdefault("snakemake", type(sys)("snakemake"))
    import builtins
    builtins.snakemake = type("S", (), {"scriptdir": str(Path(genome_mask.__file__).parent)})
    import combine_gbrs
    hdr = "# A\tB\tC\tD\tE\tF\tG\tH\n"
    a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
    a.write_text(hdr + "1\t0\t0\t0\t0\t0\t0\t0\n" + "0\t0\t0\t0\t0\t0\t0\t0\n")
    b.write_text(hdr + "0\t1\t0\t0\t0\t0\t0\t0\n" + "0\t0\t1\t0\t0\t0\t0\t0\n")
    avg = combine_gbrs.unit_average([a, b], ["m1", "m2"])
    assert avg["m1"][:2] == [0.5, 0.5]
    assert avg["m2"][2] == 1.0  # the all-zero row of a.tsv is left out, not averaged in
