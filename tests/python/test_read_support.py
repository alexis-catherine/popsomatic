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


def test_split_read_blocks_are_counted(tmp_path):
    """SplitNCigarReads writes each exon block of a spliced read after the
    first as a supplementary record (flag 0x800) with the rest soft-clipped.
    Those blocks are real coverage and must be counted, once per fragment."""
    pos = 100  # pos0 = 99, REF[99] = 'T'
    alt = "A"
    full = REF[20:50] + with_alt(80, 40, 99, alt)  # exon 1: 20-49, exon 2: 80-119
    reads = [
        ("sp_f", 20, full, "30M40S", 0, 60),                 # first block: primary
        ("sp_f", 80, full, "30S40M", 2048, 60),              # second block: supplementary, alt
        ("sp_r", 20, full, "30M40S", 16, 60),
        ("sp_r", 80, full, "30S40M", 2048 | 16, 60),         # reverse strand, alt
        ("ref_sp", 20, REF[20:50] + REF[80:120], "30M40S", 0, 60),
        ("ref_sp", 80, REF[20:50] + REF[80:120], "30S40M", 2048, 60),  # ref
        ("sec", 80, with_alt(80, 40, 99, alt), "40M", 256, 60),        # secondary: skipped
        # mate pair whose two reads both cover the site in second blocks: one fragment
        ("pair", 80, full, "30S40M", 2048 | 1 | 64, 60),
        ("pair", 85, with_alt(85, 30, 99, alt), "30M", 1 | 128 | 16, 60),
    ]
    bam = make_bam(tmp_path, reads)
    c = read_support.count_site(bam, "1", pos, "T", alt, 20, 20, 6)
    assert c["depth"] == 4
    assert (c["alt_f"], c["alt_r"], c["ref_f"]) == (2, 1, 1)
    # a position in the first block is unaffected
    c1 = read_support.count_site(bam, "1", 36, REF[35], "N", 20, 20, 6)
    assert c1["depth"] == 3


def pileup_count_site(bam, chrom, pos, ref, alt, mapq, bq, end_mask, strandedness="unstranded"):
    """The pileup-based count_site that read_support used before the fetch
    rewrite, kept as the reference the new code must match exactly."""
    import statistics
    pos0 = pos - 1
    seen, masked_alt, dists = set(), set(), []
    c = dict(depth=0, alt_f=0, alt_r=0, ref_f=0, ref_r=0, alt_masked_out=0,
             alt_tx_plus=0, alt_tx_minus=0)
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          ignore_overlaps=False, max_depth=1_000_000,
                          min_base_quality=0, ignore_orphans=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.is_del or pr.is_refskip or pr.query_position is None:
                continue
            if (aln.is_unmapped or aln.is_secondary
                    or aln.is_duplicate or aln.is_qcfail or aln.mapping_quality < mapq):
                continue
            if aln.query_name in seen:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            d = read_support.block_distance(aln, pos0)
            if d < end_mask:
                if base == alt:
                    masked_alt.add(aln.query_name)
                continue
            if aln.query_qualities is not None and aln.query_qualities[pr.query_position] < bq:
                continue
            seen.add(aln.query_name)
            c["depth"] += 1
            strand = "r" if aln.is_reverse else "f"
            if base == alt:
                c["alt_" + strand] += 1
                dists.append(d)
                ts = read_support.tx_strand(aln, strandedness)
                if ts:
                    c["alt_tx_plus" if ts == "+" else "alt_tx_minus"] += 1
            elif base == ref:
                c["ref_" + strand] += 1
    c["alt_masked_out"] = len(masked_alt - seen)
    c["alt_median_dist"] = statistics.median(dists) if dists else "NA"
    if strandedness not in ("forward", "reverse"):
        c["alt_tx_plus"] = c["alt_tx_minus"] = "NA"
    return c


def random_read(rng, name, flag):
    """A read near position 100 with random soft clips, insertions,
    deletions, splice gaps, mismatches and base qualities."""
    ops, length = [], 0
    if rng.random() < 0.2:
        ops.append((4, rng.randint(1, 8)))
    for _ in range(rng.randint(1, 4)):
        ops.append((rng.choice([0, 0, 0, 7, 8]), rng.randint(1, 30)))
        r = rng.random()
        if r < 0.15:
            ops.append((1, rng.randint(1, 3)))
        elif r < 0.3:
            ops.append((2, rng.randint(1, 3)))
        elif r < 0.4:
            ops.append((3, rng.randint(5, 30)))
    ops.append((rng.choice([0, 7]), rng.randint(1, 30)))
    if rng.random() < 0.2:
        ops.append((4, rng.randint(1, 8)))
    qlen = sum(n for op, n in ops if op in (0, 1, 4, 7, 8))
    seq = "".join(rng.choice("ACGTTTTN") for _ in range(qlen))  # T is the ref base at pos 100
    cigar = "".join(f"{n}{'MIDNSHP=X'[op]}" for op, n in ops)
    span = sum(n for op, n in ops if op in (0, 2, 3, 7, 8))
    start = rng.randint(max(0, 100 - span), 99)
    quals = "".join(rng.choice("#+5I") for _ in range(qlen))
    return name, start, seq, cigar, flag, rng.choice([60, 60, 60, 3]), quals


def test_fetch_matches_pileup_on_random_reads(tmp_path):
    """The fetch-based count_site gives exactly the pileup-based counts."""
    import random
    rng = random.Random(7)
    for trial in range(40):
        reads = []
        for i in range(rng.randint(1, 60)):
            flag = rng.choice([0, 16, 0x1 | 0x40, 0x1 | 0x80 | 0x10, 1024, 256, 2048, 512])
            reads.append(random_read(rng, f"f{i}", flag))
            if rng.random() < 0.4:  # second mate of the same fragment, also over the site
                reads.append(random_read(rng, f"f{i}", flag ^ 0x10 if flag < 256 else flag))
        path = str(tmp_path / f"r{trial}.bam")
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": len(REF)}]}
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for name, start, seq, cigar, flag, mapq, quals in sorted(reads, key=lambda r: r[1]):
                a = pysam.AlignedSegment()
                a.query_name, a.reference_id, a.reference_start = name, 0, start
                a.query_sequence, a.cigarstring, a.flag, a.mapping_quality = seq, cigar, flag, mapq
                a.query_qualities = pysam.qualitystring_to_array(quals)
                out.write(a)
        pysam.index(path)
        bam = pysam.AlignmentFile(path)
        for alt in "ACG":
            for strandedness in ("reverse", "unstranded"):
                args = (bam, "1", 100, "T", alt, 60, 20, 6, strandedness)
                assert read_support.count_site(*args) == pileup_count_site(*args), (trial, alt)


def test_main_logs_progress(tmp_path):
    """main() writes the support table and logs sites done / total."""
    import io
    from types import SimpleNamespace
    reads = [("a", 70, with_alt(70, 60, 99, "A"), "60M", 0, 60),
             ("b", 80, with_alt(80, 50, 99, "A"), "50M", 16, 60)]
    make_bam(tmp_path, reads)
    fa = tmp_path / "ref.fa"
    fa.write_text(">1\n" + REF + "\n")
    pysam.faidx(str(fa))
    m = tmp_path / "m.tsv"
    m.write_text("sample\tchrom\tpos\tref\talt\ns1\t1\t100\tT\tA\ns1\t1\t150\tT\tC\n")
    st = tmp_path / "st.tsv"
    st.write_text("sample\ta\tb\tstrandedness\ns1\t0\t0\treverse\n")
    out = tmp_path / "out.tsv"
    sm = SimpleNamespace(
        input=SimpleNamespace(bam=str(tmp_path / "t.bam"), fa=str(fa), mutect=str(m),
                              shearwater=[], strandedness=str(st)),
        output=[str(out)], wildcards=SimpleNamespace(sample="s1"),
        params={"mapq": 60, "bq": 20, "end_mask": 6, "progress_seconds": 1e-9})
    sm.params = type("P", (dict,), {"__getattr__": dict.__getitem__})(sm.params)
    log, old = io.StringIO(), sys.stderr
    sys.stderr = log
    try:
        read_support.main(sm)
    finally:
        sys.stderr = old
    rows = out.read_text().splitlines()
    assert len(rows) == 3 and rows[1].split("\t")[4:7] == ["2", "1", "1"]
    text = log.getvalue()
    assert "2 candidate sites" in text and "1/2 sites" in text and "2/2 sites" in text
    assert "done: 2 sites" in text
