from winteromics.io import annotate_genes, read_hotspot_genes, read_panel_bed


def test_read_panel_bed_skips_track_header_and_extra_columns(tmp_path):
    bed = tmp_path / "panel.bed"
    bed.write_text(
        "track name=X description=Y db=hg19\n"
        "chr1\t100\t200\tAMPL1\t.\tPool=1;SUBMITTED_REGION=COSM1\n"
        "chr2\t300\t400\tAMPL2\t.\tPool=2\n"
    )
    df = read_panel_bed(bed)
    assert df[["chrom", "start", "end", "amplicon"]].values.tolist() == [
        ["chr1", 100, 200, "AMPL1"],
        ["chr2", 300, 400, "AMPL2"],
    ]


def test_read_hotspot_genes_parses_chp2_names(tmp_path):
    bed = tmp_path / "hot.bed"
    bed.write_text(
        'track name="CHP2_HotSpots" type=bedDetail\n'
        "chr1\t150\t151\tCOSM1\tREF=G;OBS=A;ANCHOR=A\tCHP2_MPL_1\n"
        "chr7\t140453131\t140453134\tCOSM2\tREF=TTT;OBS=;ANCHOR=A\tCHP2_BRAF_2\n"
    )
    hs = read_hotspot_genes(bed)
    assert hs[["chrom", "start", "end", "gene"]].values.tolist() == [
        ["chr1", 150, 151, "MPL"],
        ["chr7", 140453131, 140453134, "BRAF"],
    ]


def test_annotate_genes_uses_overlapping_hotspots_and_keeps_unmatched(tmp_path):
    panel = tmp_path / "panel.bed"
    panel.write_text("chr1\t100\t200\tAMPL1\nchr1\t500\t600\tAMPL2\n")
    hot = tmp_path / "hot.bed"
    hot.write_text(
        "chr1\t150\t151\tCOSM1\tREF=G;OBS=A\tCHP2_MPL_1\n"
        "chr1\t160\t161\tCOSM2\tREF=G;OBS=A\tCHP2_MPL_2\n"
        "chr1\t900\t901\tCOSM3\tREF=G;OBS=A\tCHP2_KRAS_1\n"
    )
    df = annotate_genes(read_panel_bed(panel), read_hotspot_genes(hot))
    assert df["gene"].tolist() == ["MPL", None]
