"""Unit tests for workflow/scripts/read_support.py (run: python -m pytest tests/python)."""
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import read_support  # noqa: E402

REF = "ACGT" * 50  # 200 bp


def make_bam(tmp_path, reads):
    path = str(tmp_path / "t.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": len(REF)}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for name, start, seq, cigar, flag, mapq in sorted(reads, key=lambda r: r[1]):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.reference_start = name, 0, start
            a.query_sequence, a.cigarstring, a.flag, a.mapping_quality = seq, cigar, flag, mapq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            out.write(a)
    pysam.index(path)
    return pysam.AlignmentFile(path)


def with_alt(start, length, pos0, alt):
    s = list(REF[start:start + length])
    s[pos0 - start] = alt
    return "".join(s)


def test_masking_dedup_and_filters(tmp_path):
    pos = 100  # 1-based; pos0 = 99, REF[99] = 'T'
    alt = "A"
    reads = [
        ("mid_f", 70, with_alt(70, 60, 99, alt), "60M", 0, 60),     # alt, 29 bp from ends
        ("mid_r", 80, with_alt(80, 50, 99, alt), "50M", 16, 60),    # alt, reverse
        ("end", 95, with_alt(95, 30, 99, alt), "30M", 0, 60),       # alt 4 bp from start: masked
        ("dup", 70, with_alt(70, 60, 99, alt), "60M", 1024, 60),    # duplicate: skipped
        ("lowmq", 70, with_alt(70, 60, 99, alt), "60M", 0, 3),      # low MAPQ: skipped
        ("ref1", 60, REF[60:140], "80M", 0, 60),                    # reference read
        ("ref1", 90, REF[90:150], "60M", 16, 60),                   # its mate: counted once
        ("edge", 50, REF[50:100], "50M", 0, 60),                    # ref base at block end: masked
    ]
    bam = make_bam(tmp_path, reads)
    c = read_support.count_site(bam, "1", pos, "T", alt, mapq=60, bq=20, end_mask=6)
    assert c["alt_f"] == 1 and c["alt_r"] == 1
    assert c["alt_masked_out"] == 1
    assert c["ref_f"] == 1 and c["ref_r"] == 0  # mate de-duplicated
    assert c["alt_median_dist"] == 24  # distances 29 and 19


def test_junction_block_is_masked(tmp_path):
    # read spliced right after pos: block ends 2 bp after the site
    seq = with_alt(80, 22, 99, "A") + REF[150:170]
    bam = make_bam(tmp_path, [("spl", 80, seq, "22M28N20M", 0, 60)])
    c = read_support.count_site(bam, "1", 100, "T", "A", mapq=60, bq=20, end_mask=6)
    assert c["alt_masked_out"] == 1 and c["alt_f"] == 0


def test_masked_first_mate_does_not_hide_other_mate(tmp_path):
    # mate 1 (seen first) carries the alt 4 bp from its end (masked); mate 2
    # carries it mid-read. The fragment must still count once, from mate 2.
    reads = [
        ("frag", 60, with_alt(60, 44, 99, "A"), "44M", 0, 60),
        ("frag", 70, with_alt(70, 60, 99, "A"), "60M", 16, 60),
    ]
    bam = make_bam(tmp_path, reads)
    c = read_support.count_site(bam, "1", 100, "T", "A", mapq=60, bq=20, end_mask=6)
    assert c["alt_masked_out"] == 0  # the fragment was counted through mate 2
    assert c["alt_r"] == 1 and c["alt_f"] == 0 and c["depth"] == 1


def test_mask_block_ends_lowers_qualities(tmp_path):
    import mask_block_ends
    bam = make_bam(tmp_path, [("spl", 80, REF[80:102] + REF[150:170], "22M28N20M", 0, 60)])
    aln = next(iter(bam))
    mask_block_ends.mask_read(aln, 6, 2)
    q = list(aln.query_qualities)
    # blocks are query 0-21 and 22-41: first/last 6 bases of each masked
    masked = [i for i, v in enumerate(q) if v == 2]
    assert masked == list(range(0, 6)) + list(range(16, 28)) + list(range(36, 42))


def test_tx_strand_from_library_orientation(tmp_path):
    bam = make_bam(tmp_path, [("r1f", 70, REF[70:130], "60M", 0x1 | 0x40, 60),
                              ("r2f", 80, REF[80:140], "60M", 0x1 | 0x80, 60)])
    r1, r2 = sorted(bam, key=lambda a: a.query_name)
    # reverse-stranded (dUTP / KAPA): read 1 on + means the transcript is on -
    assert read_support.tx_strand(r1, "reverse") == "-"
    assert read_support.tx_strand(r1, "forward") == "+"
    assert read_support.tx_strand(r2, "reverse") == "+"
    assert read_support.tx_strand(r1, "unstranded") is None


def test_eqx_cigar_is_one_block(tmp_path):
    import mask_block_ends
    seq = with_alt(70, 60, 99, "A")
    bam = make_bam(tmp_path, [("eqx", 70, seq, "29=1X30=", 0, 60)])
    aln = next(iter(bam))
    assert mask_block_ends.query_blocks(aln) == [(0, 60)]
    mask_block_ends.mask_read(aln, 6, 2)
    assert aln.query_qualities[29] > 2  # the mismatch itself is not masked
    c = read_support.count_site(bam, "1", 100, "T", "A", mapq=60, bq=20, end_mask=6)
    assert c["alt_f"] == 1 and c["alt_masked_out"] == 0


def test_candidates_without_shearwater(tmp_path):
    """shearwater.enabled: false gives read_support no Shearwater table."""
    import gzip

    m = tmp_path / "m.tsv"
    m.write_text("sample\tchrom\tpos\tref\talt\ns1\t1\t10\tC\tT\n")
    assert read_support.candidates(str(m), [], "s1") == [("1", 10, "C", "T")]
    sw = tmp_path / "sw.tsv.gz"
    with gzip.open(sw, "wt") as fh:
        fh.write("sample\tchrom\tpos\tref\talt\tcall\n"
                 "s1\t1\t20\tA\tG\tTRUE\ns1\t1\t30\tA\tC\tFALSE\ns2\t1\t40\tA\tC\tTRUE\n")
    assert read_support.candidates(str(m), str(sw), "s1") == [("1", 10, "C", "T"), ("1", 20, "A", "G")]
