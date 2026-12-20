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
    # Classification
    min_depth: int = 100            # informative reads at the site, else low_depth
    # 50% +/- 10; below it, down to somatic_min_vaf, is the somatic range (no separate 35% cut)
    germline_het_vaf: tuple[float, float] = (0.40, 0.60)
    germline_hom_vaf: float = 0.85
    somatic_min_vaf: float = 0.05
    min_excess_vaf: float = 0.05    # VAF must exceed the cohort background by at least this
    max_q_value: float = 0.01       # beta-binomial test vs background, BH-adjusted
    min_spread: float = 0.005       # floor for the background spread (few samples, zero MAD)
    # Sites where calls are not trusted: very long runs or a high noise background
    unreliable_len: int = 10
    unreliable_background: float = 0.15
    # A germline-like VAF that many samples share is a common germline variant only at a
    # short run, and only if the cohort is spread out like genotypes (0 / 50 / 100%).
    # A tight high background (e.g. 44% +/- 2% everywhere) is a systematic artefact.
    short_run_len: int = 6
    genotype_spread: float = 0.15
    common_pop_af: float = 0.01     # population AF above which a variant is considered common
    # Calls set by hand after review: (sample, hp_id, delta, classification, why)
    reviewed_calls: tuple = (
        ("VP_3434", "chr7:55241604-55241611:C", -1, "somatic",
         "EGFR C7 -1 at 37%; VP_3434 shares three exact changes with tumour B340, so this "
         "blood sample likely carries tumour DNA"),
    )


@dataclass(frozen=True)
class Config:
    paths: Paths = field(default_factory=Paths)
    thresholds: Thresholds = field(default_factory=Thresholds)
    threads: int = 4
