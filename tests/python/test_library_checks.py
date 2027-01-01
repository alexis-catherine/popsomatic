"""Library checks on simulated libraries whose mixture, damage and sex are known."""
import json
import random
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace as NS

import pysam
import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))
import library_check as lc  # noqa: E402
import library_checks_summary as ls  # noqa: E402
import library_markers as lm  # noqa: E402

N = 12000
COMP = str.maketrans("ACGT", "TGCA")


def write_fa(path, seqs):
    path.write_text("".join(f">{c}\n{s}\n" for c, s in seqs.items()))
    pysam.faidx(str(path))


def write_bam(path, seqs, frags):
    """frags: (contig, start, sequence on the plus strand, RNA strand); forward
    library, read 1 = RNA strand, 75 bp mates of a 200 bp fragment."""
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6", "SO": "coordinate"},
                                           "SQ": [{"SN": c, "LN": len(s)} for c, s in seqs.items()]})
    recs = []
    for i, (c, s, q, strand) in enumerate(frags):
        for left in (True, False):
            a = pysam.AlignedSegment(hdr)
            r1 = left == (strand == "+")
            a.query_name, a.reference_id = f"f{i}", list(seqs).index(c)
            a.flag = 0x1 | 0x2 | (0x40 if r1 else 0x80) | (0x20 if left else 0x10)
            a.reference_start = s if left else s + 125
            a.query_sequence = q[:75] if left else q[125:]
            a.mapping_quality, a.cigarstring = 60, "75M"
            a.query_qualities = pysam.qualitystring_to_array("I" * 75)
            recs.append(a)
    recs.sort(key=lambda a: (a.reference_id, a.reference_start))
    with pysam.AlignmentFile(path, "wb", header=hdr) as out:
        for a in recs:
            out.write(a)
    pysam.index(str(path))


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    d, rng = tmp_path_factory.mktemp("w"), random.Random(3)
    own = "".join(rng.choice("ACGT") for _ in range(N))
    other, vcf = list(own), ["##fileformat=VCFv4.2", f"##contig=<ID=1,length={N}>",
                             '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
                             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOWN\tFAR\tNEAR"]
    for p in range(100, N - 100, 60):
        other[p] = rng.choice([x for x in "ACGT" if x not in (own[p], lc.TRANSITION[own[p]])])
        near = "1/1" if p % 120 == 100 else "0/0"
        vcf.append(f"1\t{p + 1}\t.\t{own[p]}\t{other[p]}\t.\tPASS\t.\tGT\t0/0\t1/1\t{near}")
    p = 130                                                           # a transition is never a marker
    vcf.insert(5, f"1\t{p + 1}\t.\t{own[p]}\t{lc.TRANSITION[own[p]]}\t.\tPASS\t.\tGT\t0/0\t1/1\t1/1")
    (d / "s.vcf").write_text("\n".join(vcf) + "\n")
    pysam.tabix_index(str(d / "s.vcf"), preset="vcf")
    seqs = {"1": own, "X": own[:3000], "Y": own[3000:6000]}
    write_fa(d / "g.fa", seqs)
    (d / "cov.bed").write_text(f"1\t0\t{N}\t3\ta,b,c\n")
    (d / "genes.bed").write_text("X\t500\t2500\tg1\tXist\t-\tlncRNA\nY\t500\t2500\tg2\tUty\t+\tprotein_coding\n")
    return NS(d=d, own=own, other="".join(other), seqs=seqs)


def markers(w, out, own="OWN", strains=("FAR", "NEAR"), **kw):
    p = dict(vcf=str(w.d / "s.vcf.gz"), own=own, strains=list(strains), anchor="anc", is_anchor=True,
             n_animals=3, min_animal_share=0.5, max_markers=6000, flank=50, min_mapq=30)
    inp = dict(coverage=str(w.d / "cov.bed"), fa=str(w.d / "g.fa"), anchor_fa=str(w.d / "g.fa"), anchor_mmi=[], mmi=[])
    inp.update(kw.pop("input", {}))
    lm.main(NS(input=NS(**inp), output=[str(out)], params=NS(**{**p, **kw}), threads=2, log=[]))
    return lc.read_markers(out)


def library(w, name, share=0.0, oxo=0.0, sex="F", n=8000, strandedness="forward"):
    rng, frags = random.Random(name), []
    for i in range(n):
        s, strand = rng.randrange(N - 200), rng.choice("+-")
        q = list((w.other if i < share * n else w.own)[s:s + 200])
        if oxo:                                                        # sense G read as T
            a, b = ("G", "T") if strand == "+" else ("C", "A")
            q = [b if x == a and rng.random() < oxo else x for x in q]
        frags.append(("1", s, "".join(q), strand))
    c = "X" if sex == "F" else "Y"
    frags += [(c, s, w.seqs[c][s:s + 200], "+") for s in range(600, 2200, 20)]
    write_bam(w.d / f"{name}.bam", w.seqs, frags)
    (w.d / "strand.tsv").write_text(f"sample\tfrac_r1_sense\tn_reads\tstrandedness\n{name}\t1\t9\t{strandedness}\n")
    lc.main(NS(input=NS(bam=str(w.d / f"{name}.bam"), fa=str(w.d / "g.fa"), genes=str(w.d / "genes.bed"),
                        strandedness=str(w.d / "strand.tsv"), markers=str(w.d / "m.tsv")),
               output=[str(w.d / f"{name}.json")], params=NS(mapq=60, bq=20)))
    return json.loads((w.d / f"{name}.json").read_text())


def test_mixture_damage_and_sex(world, tmp_path):
    w = world
    marks = markers(w, w.d / "m.tsv")
    assert len(marks) == len(range(100, N - 100, 60)) and all(lc.TRANSITION[m[2]] != m[3] for m in marks)
    libs = [library(w, "clean"), library(w, "mixed", share=0.02), library(w, "oxidised", oxo=0.002),
            library(w, "swapped", sex="M"), library(w, "unstranded", strandedness="unstranded"),
            library(w, "empty", n=0)]
    names = ["clean", "mixed", "oxidised", "swapped", "unstranded", "empty"]
    for n, lib in zip(names, libs):
        (tmp_path / n).write_text(json.dumps(lib))
    sm = NS(input=NS(libs=[str(tmp_path / n) for n in names], markers=str(w.d / "m.tsv")), output=[str(tmp_path / "o")],
            params=NS(own="OWN", strains=["OWN", "FAR", "NEAR"], max_foreign=0.001, max_oxo=4e-5, min_sites=20,
                      meta=[dict(sample=n, animal=n, tissue="liver", sex="F") for n in names]))
    ls.main(sm)
    head, *rows = [r.split("\t") for r in (tmp_path / "o").read_text().splitlines()]
    d = {r[0]: dict(zip(head, r)) for r in rows}
    assert rows[0][0] == "mixed"
    assert {n: d[n]["flags"] for n in names} == {
        "clean": "", "mixed": "foreign_rna", "oxidised": "rna_damage", "swapped": "sex_mismatch",
        "unstranded": "", "empty": "not_scored"}
    assert 0.015 < float(d["mixed"]["FAR_frac"]) < 0.025 and float(d["clean"]["top_frac"]) == 0
    assert 0.0015 < float(d["oxidised"]["oxo_excess"]) < 0.0025 and d["unstranded"]["oxo_excess"] == ""
    assert d["swapped"]["sex_reads"] == "M" and "OWN_frac" not in head


def test_agrees_with_the_standalone_script(world):
    """Same numbers as scripts/contamination_check.py, which scored GxDiet and
    the B6 pilot (there the library type is fixed: reverse, and the sign of
    oxo_excess turns for a forward library)."""
    sys.path.insert(0, str(ROOT / "scripts"))
    import contamination_check as cc
    w = world
    marks = markers(w, w.d / "m.tsv")
    lib = library(w, "both", share=0.03, oxo=0.001)
    _, _, sites, mism, cov = cc.score_library(("both", "B6", str(w.d / "both.bam"), str(w.d / "g.fa"),
                                               [(m[0], m[1], "ALT", {"B6": m[2], "ALT": m[3]}) for m in marks], 60, 20))
    keep = [x for x in lib["sites"] if marks[x[0]][2:4] not in ls.DAMAGE]
    f, noise = cc.weighted([x for x in sites if (x[3], x[4]) not in cc.DAMAGE])
    assert ls.share(keep, 2) == pytest.approx(f) and ls.share(keep, 3) == pytest.approx(noise)
    assert ls.oxo(lib["mism"]) == pytest.approx(-(mism[2, 3] / cov[2] - mism[1, 0] / cov[1]))


def test_common_allele_is_dropped():
    lib = {"sites": [[0, 50, 20, 0], [1, 50, 0, 0]]}
    assert ls.bad_sites([lib] * 3) == {0} and ls.bad_sites([lib] * 2) == set()


def test_thin_and_coverage(tmp_path):
    (tmp_path / "c.bed").write_text("1\t0\t10\t2\n1\t100\t110\t2\n1\t110\t120\t1\n1\t900\t910\t3\n")
    assert lm.covered_regions(tmp_path / "c.bed", 2) == {"1": [[0, 110], [900, 910]]}
    found = [("1", i, "A", "C", ("s",) if i % 2 else ("s", "t")) for i in range(100)]
    kept = lm.thin(found, 10)
    assert sum("t" in m[4] for m in kept) == 10 and 10 <= len(kept) < 40


@pytest.mark.skipif(not shutil.which("minimap2"), reason="needs minimap2")
def test_markers_on_another_assembly(world, tmp_path):
    """A cohort of strain FAR on its own assembly, here the reverse complement."""
    w = world
    far = w.other.translate(COMP)[::-1]
    write_fa(tmp_path / "far.fa", {"chrA": far})
    (tmp_path / "cov.bed").write_text(f"chrA\t0\t{N}\t3\ta,b,c\n")
    m = markers(w, tmp_path / "m.tsv", own="FAR", strains=("anc", "NEAR", "FAR"), is_anchor=False,
                input=dict(coverage=str(tmp_path / "cov.bed"), fa=str(tmp_path / "far.fa"),
                           anchor_mmi=str(w.d / "g.fa"), mmi=str(tmp_path / "far.fa")))
    assert len(m) > 90            # half of contig 1 is repeated on X and Y, so it is not placed
    for c, p, own, other, has in m:
        q = N - 1 - p
        assert c == "chrA" and far[p] == own and w.own[q].translate(COMP) == other
        assert has == (["anc", "NEAR"] if (q % 120) != 100 else ["anc"])
