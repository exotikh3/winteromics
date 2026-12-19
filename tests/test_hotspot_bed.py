import pandas as pd

from winteromics.hotspot_bed import TRACK_HEADER, hotspot_rows, write_hotspot_bed

# The BRAF lines of data/panel/Homopolymer_Hotspots_Example.bed (columns 1-5)
BRAF_EXAMPLE = [
    "chr7\t140453131\t140453134\tCOSM30594\tREF=TTT;OBS=;ANCHOR=A",
    "chr7\t140453131\t140453134\tCOSM30594\tREF=TTT;OBS=T;ANCHOR=A",
    "chr7\t140453131\t140453134\tCOSM30594\tREF=TTT;OBS=TT;ANCHOR=A",
    "chr7\t140453131\t140453134\tCOSM30594\tREF=TTT;OBS=TTTT;ANCHOR=A",
    "chr7\t140453131\t140453134\tCOSM30594\tREF=TTT;OBS=TTTTT;ANCHOR=A",
]


def hp(**kw):
    row = {"hp_id": "chr7:140453131-140453134:T", "chrom": "chr7", "start": 140453131,
           "end": 140453134, "base": "T", "length": 3, "amplicon": "AMPL1", "gene": "BRAF",
           "left_context": "TCGAGA", "right_context": "CACTGT"}
    row.update(kw)
    return pd.DataFrame([row])


def test_rows_match_the_braf_example():
    lines = hotspot_rows(hp())
    assert [ln.rsplit("\t", 1)[0].replace("chr7:140453131-140453134:T", "COSM30594")
            for ln in lines] == BRAF_EXAMPLE


def test_last_column_names_gene_and_amplicon():
    assert all(ln.endswith("\tBRAF_AMPL1") for ln in hotspot_rows(hp()))


def test_longer_run_gets_full_deletion_and_plus_minus_two():
    obs = [ln.split("\t")[4] for ln in hotspot_rows(
        hp(start=10, end=16, length=6, base="A", left_context="GC"))]
    assert obs == ["REF=AAAAAA;OBS=;ANCHOR=C", "REF=AAAAAA;OBS=AAAA;ANCHOR=C",
                   "REF=AAAAAA;OBS=AAAAA;ANCHOR=C", "REF=AAAAAA;OBS=AAAAAAA;ANCHOR=C",
                   "REF=AAAAAA;OBS=AAAAAAAA;ANCHOR=C"]


def test_write_hotspot_bed_has_bed_detail_header_and_keeps_input_order(tmp_path):
    hps = pd.concat([hp(), hp(hp_id="chr1:5-9:G", chrom="chr1", start=5, end=9, base="G",
                              length=4, gene="MPL", left_context="A")])
    out = write_hotspot_bed(hps, tmp_path / "hp.bed")
    lines = out.read_text().splitlines()
    assert lines[0] == TRACK_HEADER and "type=bedDetail" in lines[0]
    assert len(lines) == 1 + 5 + 5
    assert lines[1].startswith("chr7\t") and lines[-1].startswith("chr1\t5\t9\t")
