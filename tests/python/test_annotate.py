import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "workflow", "scripts"))
from annotate_calls import base_id, effect_class, transcript_table  # noqa: E402
from dndscv_cds import cds_rows  # noqa: E402

GTF = os.path.join(os.path.dirname(__file__), "..", "..", ".test", "data", "CAST.gtf")


def test_base_id_strips_version_and_liftoff_suffix():
    assert base_id("ENSMUST00000186780.2") == "ENSMUST00000186780"
    assert base_id("ENSMUST00000186780_1") == "ENSMUST00000186780"
    assert base_id("") == ""


def test_effect_class():
    assert effect_class("missense_variant&splice_region_variant") == "missense"
    assert effect_class("stop_gained") == "nonsense"
    assert effect_class("intergenic_region") == "intergenic"


def test_projection_parent_from_strain_gtf():
    tx = transcript_table(GTF)
    assert tx["ENSCAST2"] == ("G2", "GeneC", "ENSMUST0000003")


def test_cds_rows_minus_strand_order_and_length():
    rows = cds_rows(GTF)
    b = [r for r in rows if r[1] == "GeneB"]
    assert len(b) == 2 and all(r[8] == 1002 for r in b)
    # minus strand: CDS numbering starts at the 3'-most genomic segment
    assert b[0][4:8] == (11000, 11700, 1, 701) and b[1][4:8] == (9200, 9500, 702, 1002)
    assert all(r[9] == -1 for r in b)
