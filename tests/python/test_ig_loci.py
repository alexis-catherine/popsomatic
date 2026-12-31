"""Unit tests for workflow/scripts/ig_loci.py."""
import re
import sys
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "workflow" / "scripts"))
import ig_loci  # noqa: E402

M = 1000000


def gtf(rows):
    return "".join(f'{c}\tx\t{feat}\t{s + 1}\t{e}\t.\t+\t.\tgene_id "{g}"; gene_biotype "{bt}";\n'
                   for c, feat, s, e, g, bt in rows)


def test_whole_locus_and_orphans(tmp_path):
    (tmp_path / "a.gtf").write_text(gtf([
        ("12", "gene", 1000, 2000, "Ighm", "IG_C_gene"),
        ("12", "gene", 3000, 4000, "Gm56536", "lncRNA"),          # inside: covered by the span
        ("12", "gene", 5000, 5100, "Ighj4", "IG_J_gene"),
        ("12", "gene", M, M + 100, "Ighv1", "IG_V_gene"),          # gap just under 1 Mb
        ("12", "gene", 3 * M, 3 * M + 100, "far", "IG_V_gene"),    # too far, no constant gene
        ("6", "gene", 50, 90, "orphan", "IG_V_pseudogene"),
        ("14", "gene", 50, 90, "Trac", "TR_C_gene"),
        ("GL1", "gene", 50, 90, "scaffold", "IG_C_gene"),          # contig not called on
    ]))
    sm = SimpleNamespace(input=SimpleNamespace(gtf=str(tmp_path / "a.gtf")), output=[str(tmp_path / "o.bed")],
                         log=[str(tmp_path / "l")], params=SimpleNamespace(contigs_regex=r"^(\d+|X|Y)$", max_gap=M))
    ig_loci.main(sm)
    assert (tmp_path / "o.bed").read_text() == f"12\t1000\t{M + 100}\n"
    assert "WARNING" in (tmp_path / "l").read_text()


def test_gtf_without_gene_records_and_empty():
    rec = [("12", 100, 200, "+", "exon", {"gene_id": "a", "gene_type": "IG_C_gene"}),
           ("12", 300, 400, "+", "exon", {"gene_id": "a", "gene_type": "IG_C_gene"})]
    genes = ig_loci.gene_spans(rec, re.compile("."))
    assert ig_loci.find_loci(genes, M) == [("12", 100, 400, 1)]
    assert ig_loci.find_loci({}, M) == []
