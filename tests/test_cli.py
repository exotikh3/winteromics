from pathlib import Path

from run import parse_args
from winteromics.align import align_command


def test_cli_parses_stage_and_paths():
    a = parse_args(["homopolymers", "--panel", "p.bed", "--ref", "r.fa"])
    assert a.stage == "homopolymers" and a.panel == Path("p.bed") and a.ref == Path("r.fa")


def test_align_command_pipes_bwa_into_samtools():
    cmd = align_command("S1", Path("S1_R1.fq.gz"), Path("S1_R2.fq.gz"), Path("ref.fa"), Path("S1.bam"), 2)
    assert cmd.startswith("bwa mem -t 2")
    assert "samtools sort" in cmd and "samtools index S1.bam" in cmd


def test_cli_defaults_point_at_hackathon_inputs():
    a = parse_args(["count"])
    assert a.ref == Path("data/reference/hg19.fasta")
    assert a.panel == Path("data/panel/OncoPanel_Hotspot_210_Designed.bed")
    assert a.hotspots == Path("data/panel/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed")
    assert a.bam_dir == Path("data/align/bam")


def test_bed_stage_writes_hotspot_bed_from_homopolymer_table(tmp_path):
    import pandas as pd
    from run import main
    from winteromics import schemas
    from winteromics.io import write_result

    hps = pd.DataFrame([
        {"hp_id": "chr2:50-54:G", "chrom": "chr2", "start": 50, "end": 54, "base": "G",
         "length": 4, "amplicon": "A2", "gene": "KRAS", "left_context": "AC", "right_context": "T"},
        {"hp_id": "chr1:10-15:A", "chrom": "chr1", "start": 10, "end": 15, "base": "A",
         "length": 5, "amplicon": "A1", "gene": "MPL", "left_context": "GT", "right_context": "C"},
    ], columns=schemas.COLUMNS[schemas.HOMOPOLYMERS])
    write_result(hps, schemas.HOMOPOLYMERS, tmp_path)

    main(["bed", "--results-dir", str(tmp_path)])

    lines = (tmp_path / "homopolymer_hotspots.bed").read_text().splitlines()
    assert lines[0].startswith("track ") and len(lines) == 11
    assert lines[1].startswith("chr1\t10\t15\t")  # genomic order, not length order
