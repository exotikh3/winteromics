import pandas as pd
import pytest

from winteromics import schemas
from winteromics.homopolymers import find_runs, scan_panel


def runs(seq, min_len=4):
    return [(r.start, r.end, r.base, r.length) for r in find_runs(seq, min_len)]


def test_finds_single_run():
    assert runs("ACGAAAAT") == [(3, 7, "A", 4)]


def test_ignores_runs_shorter_than_min_len():
    assert runs("AAACCCGGGTTT") == []


def test_run_at_sequence_edges_and_lowercase():
    assert runs("ttttCAGGGGG") == [(0, 4, "T", 4), (6, 11, "G", 5)]


def test_skips_n_runs():
    assert runs("NNNNNNACGT") == []


def test_min_len_is_configurable():
    assert runs("AAACC", min_len=3) == [(0, 3, "A", 3)]


def test_scan_panel_on_tiny_reference(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 20 + "GGGGGGG" + "ACGT" * 5 + "TTTT" + "ACGT" * 20  # G-run at 80; TTTT joins the preceding T -> 5 Ts at 106
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrT\n" + seq + "\n")
    pysam.faidx(str(fa))
    bed = tmp_path / "panel.bed"
    bed.write_text("chrT\t70\t120\tGENE1_amp1\n")

    df = scan_panel(bed, fa)

    assert list(df.columns) == schemas.COLUMNS[schemas.HOMOPOLYMERS]
    assert df[["start", "end", "base", "length"]].values.tolist() == [
        [80, 87, "G", 7],
        [106, 111, "T", 5],
    ]
    assert (df["gene"] == "GENE1").all()
    assert df.loc[0, "left_context"] == seq[70:80]
    assert df.loc[0, "right_context"] == seq[87:97]


def test_schemas_validate_rejects_missing_columns():
    with pytest.raises(ValueError):
        schemas.validate(schemas.HOMOPOLYMERS, pd.DataFrame({"hp_id": []}))


def test_scan_panel_takes_gene_from_hotspot_bed(tmp_path):
    pysam = pytest.importorskip("pysam")
    seq = "ACGT" * 20 + "GGGGGGG" + "ACGT" * 20
    fa = tmp_path / "ref.fa"
    fa.write_text(">chrT\n" + seq + "\n")
    pysam.faidx(str(fa))
    bed = tmp_path / "panel.bed"
    bed.write_text("track name=x\nchrT\t70\t120\tAMPL123\t.\tPool=1\n")
    hot = tmp_path / "hot.bed"
    hot.write_text("chrT\t82\t83\tCOSM1\tREF=G;OBS=\tCHP2_BRAF_1\n")

    df = scan_panel(bed, fa, hotspots_bed=hot)

    assert df["amplicon"].tolist() == ["AMPL123"] and df["gene"].tolist() == ["BRAF"]
