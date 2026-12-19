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
