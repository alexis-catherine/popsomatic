"""Unit tests for foreign_alleles.py (calls that are germline in another strain)."""
import gzip
import sys
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
from foreign_alleles import (  # noqa: E402
    catalogue_alleles, founder_hits, is_cpg, near_hom_alleles, other_line_hits, read_candidates, sample_positions,
)

VCF = """##fileformat=VCFv4.2
##contig=<ID=1,length=100>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCAST_EiJ\tNZO_HlLtJ
1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\t0/0
1\t20\t.\tA\tC,T\t.\tPASS\t.\tGT\t2/2\t0/1
1\t30\t.\tA\tG\t.\tPASS\t.\tGT\t./.\t0/0
"""
STRAINS = ["CAST_EiJ", "NZO_HlLtJ"]


def vcf_and_fa(tmp_path):
    (tmp_path / "s.vcf").write_text(VCF)
    (tmp_path / "a.fa").write_text(">1\n" + "A" * 100 + "\n>2\n" + "A" * 100 + "\n")
    return (pysam.VariantFile(pysam.tabix_index(str(tmp_path / "s.vcf"), preset="vcf", force=True)),
            pysam.FastaFile(str(tmp_path / "a.fa")))


def test_every_carried_allele_counts_and_missing_genotypes_do_not(tmp_path):
    vcf, _ = vcf_and_fa(tmp_path)
    assert catalogue_alleles(vcf, STRAINS, "1", 20) == {"T": ["CAST_EiJ"], "C": ["NZO_HlLtJ"]}
    assert catalogue_alleles(vcf, STRAINS, "1", 30) == {}


def test_founder_hits_include_the_anchor_base_and_follow_the_strand(tmp_path):
    vcf, fa = vcf_and_fa(tmp_path)
    got = founder_hits({0: ("1", 10, False), 1: ("1", 10, True), 2: ("2", 5, False)}, fa, "GRCm39", vcf, STRAINS)
    assert got == {0: {"A": ["GRCm39"], "G": ["CAST_EiJ"]}, 1: {"T": ["GRCm39"], "C": ["CAST_EiJ"]},
                   2: {"A": ["GRCm39"]}}


def test_near_homozygous_needs_two_animals_with_depth(tmp_path):
    rows = [
        # G in two animals (m1 over two tissues), one read of A left
        ("1", 5, "A", "G", "s1", "0,6"), ("1", 5, "A", "G", "s2", "1,9"), ("1", 5, "A", "G", "s3", "0,12"),
        # near-homozygous in one animal, het in the other
        ("1", 6, "A", "G", "s1", "0,20"), ("1", 6, "A", "G", "s3", "10,10"),
        # second animal too shallow
        ("1", 7, "A", "G", "s1", "0,20"), ("1", 7, "A", "G", "s3", "0,5"),
        # not wanted; a sample outside the line
        ("1", 8, "A", "G", "s1", "0,20"), ("1", 8, "A", "G", "s3", "0,20"), ("1", 7, "A", "G", "zz", "0,50"),
    ]
    p = tmp_path / "c.tsv.gz"
    with gzip.open(p, "wt") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\t0,0\t0,0\n")
    animals = {"s1": "m1", "s2": "m1", "s3": "m2"}
    assert near_hom_alleles(p, {("1", 5), ("1", 6), ("1", 7)}, animals, 2, 0.9, 10) == {("1", 5): {"G"}}


def test_other_line_hits_join_assembly_base_and_reads(tmp_path):
    _, fa = vcf_and_fa(tmp_path)
    assert other_line_hits({0: ("1", 5, False), 1: ("1", 6, True)}, fa, "CAST", {("1", 5): {"G"}}) == {
        0: {"A": ["CAST"], "G": ["CAST"]}, 1: {"T": ["CAST"]}}


def test_sampled_positions_are_callable_and_weighted_by_animals(tmp_path):
    bed = tmp_path / "cov.bed"
    bed.write_text("1\t0\t100\t2\ta,b\n1\t100\t200\t6\tx\n2\t50\t150\t12\ty\n")
    got = sample_positions(bed, 6, 3000)
    assert len(got) == 3000
    assert {c for c, _ in got} == {"1", "2"}
    assert all(100 < p <= 200 if c == "1" else 50 < p <= 150 for c, p in got)
    assert 0.6 < sum(c == "2" for c, _ in got) / 3000 < 0.73
    assert sample_positions(bed, 99, 10) == []


def test_candidates_and_cpg(tmp_path):
    f = tmp_path / "x.tsv"
    f.write_text("chrom\tpos\tref\talt\n1\t5\tA\tG\n1\t5\tA\tC\n1\t7\tAT\tG\n")
    assert dict(read_candidates([f, f])) == {("1", 5, "A"): {"G", "C"}}
    assert [is_cpg(s) for s in ("ACG", "CGA", "CCA", "GCA")] == [True, True, False, False]
