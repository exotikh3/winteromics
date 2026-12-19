"""Default paths and thresholds. Override paths from the CLI (`run.py --help`)."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class Paths:
    fastq_dir: Path = Path("data/fastq")
    panel_bed: Path = Path("data/panel/OncoPanel_Hotspot_210_Designed.bed")
    reference: Path = Path("data/reference/hg19.fasta")
    population_af: Path | None = None
    work_dir: Path = Path("results/work")      # intermediates (BAMs from `align`)
    results_dir: Path = Path("results")        # Parquet outputs read by the app
    # COSMIC hotspot BED: only used to put gene names on the amplicons
    hotspots_bed: Path | None = Path("data/panel/hotspot_region_Ion_AmpliSeq_CHPv2_Hotspots.bed")
    # Pre-aligned BAMs, searched recursively (data/align/bam/{tumor,blood}/*.bam)
    bam_dir: Path = Path("data/align/bam")

    def output(self, name: str) -> Path:
        return self.results_dir / f"{name}.parquet"


@dataclass(frozen=True)
class Thresholds:
    # Warm-up definition: "longer than 3 identical nucleotides" -> length >= 4
    min_homopolymer_len: int = 4
    # Reads must cover this many bases on each side of the run to be counted
    flank: int = 3
    min_mapq: int = 20
    min_base_qual: int = 20
    # Classification (placeholders; tune on the real cohort)
    min_depth: int = 100
    germline_het_vaf: tuple[float, float] = (0.35, 0.65)
    germline_hom_vaf: float = 0.90
    somatic_min_vaf: float = 0.05
    noise_z: float = 3.0        # how far above the cohort background a VAF must be
    common_pop_af: float = 0.01  # population AF above which a variant is considered common


@dataclass(frozen=True)
class Config:
    paths: Paths = field(default_factory=Paths)
    thresholds: Thresholds = field(default_factory=Thresholds)
    threads: int = 4
