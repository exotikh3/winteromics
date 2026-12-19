#!/usr/bin/env python3
"""Pipeline entry point.

    python run.py all                       # every stage, default paths from winteromics/config.py
    python run.py homopolymers --panel data/panel/OncoPanel_Hotspot_210_Designed.bed --ref data/reference/hg19.fasta
    python run.py align --dry-run           # print the bwa/samtools commands only

Stages: homopolymers -> (align) -> count -> stats -> classify -> bed. `all` runs every stage
but align, because the hackathon BAMs come pre-aligned. Each stage reads the previous
stage's output from results/, so stages can be re-run one at a time.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from winteromics import align, classify, counting, homopolymers, hotspot_bed, report, schemas, stats
from winteromics.config import Config, Paths, Thresholds
from winteromics.io import read_hotspots, read_result, write_result

STAGES = ["homopolymers", "align", "count", "stats", "classify", "bed"]
# `all` skips align: the hackathon BAMs come pre-aligned (run `align` explicitly if needed)
ALL = ["homopolymers", "count", "stats", "classify", "bed"]


def stage_homopolymers(cfg: Config) -> None:
    df = homopolymers.scan_panel(cfg.paths.panel_bed, cfg.paths.reference,
                                 cfg.thresholds.min_homopolymer_len, cfg.paths.hotspots_bed)
    out = write_result(df, schemas.HOMOPOLYMERS, cfg.paths.results_dir)
    print(f"homopolymers: {len(df)} runs -> {out}")


def stage_bed(cfg: Config) -> None:
    """Final deliverable: homopolymers as a hotspot BED in the organisers' example format."""
    hps = read_result(schemas.HOMOPOLYMERS, cfg.paths.results_dir)
    hps = hps.sort_values(["chrom", "start"], key=_natural_chrom).reset_index(drop=True)
    out = hotspot_bed.write_hotspot_bed(hps, cfg.paths.results_dir / "homopolymer_hotspots.bed")
    print(f"bed: {len(hps)} homopolymers -> {out}")


def _natural_chrom(col: pd.Series) -> pd.Series:
    if col.name != "chrom":
        return col
    key = col.str.removeprefix("chr").replace({"X": "23", "Y": "24", "M": "25"})
    return pd.to_numeric(key, errors="coerce").fillna(99)


def stage_align(cfg: Config, dry_run: bool = False) -> None:
    bams = align.align_all(cfg.paths.fastq_dir, cfg.paths.reference, cfg.paths.work_dir,
                           cfg.threads, dry_run=dry_run)
    print(f"align: {len(bams)} samples -> {cfg.paths.work_dir / 'bam'}")


def stage_count(cfg: Config) -> None:
    hps = read_result(schemas.HOMOPOLYMERS, cfg.paths.results_dir)
    bams = sorted(cfg.paths.bam_dir.rglob("*.bam"))
    if not bams:
        raise SystemExit(f"count: no BAMs under {cfg.paths.bam_dir}")
    df = counting.count_all(bams, hps, cfg.thresholds, cfg.threads)
    out = write_result(df, schemas.PER_SAMPLE_COUNTS, cfg.paths.results_dir)
    print(f"count: {len(df)} rows -> {out}")


def stage_stats(cfg: Config) -> None:
    hps = read_result(schemas.HOMOPOLYMERS, cfg.paths.results_dir)
    counts = read_result(schemas.PER_SAMPLE_COUNTS, cfg.paths.results_dir)
    df = stats.region_stats(counts, hps, cfg.thresholds.min_depth)
    out = write_result(df, schemas.REGION_STATS, cfg.paths.results_dir)
    df.to_csv(out.with_suffix(".csv"), index=False)
    plots = report.plot_error_vs_length(counts, hps, cfg.paths.results_dir / "plots",
                                        cfg.thresholds.min_depth)
    print(f"stats: {len(df)} (region, cohort) rows -> {out}, plot -> {plots}")


def stage_classify(cfg: Config, offline: bool = False) -> None:
    hps = read_result(schemas.HOMOPOLYMERS, cfg.paths.results_dir)
    counts = read_result(schemas.PER_SAMPLE_COUNTS, cfg.paths.results_dir)
    pop = pd.read_csv(cfg.paths.population_af, sep="\t") if cfg.paths.population_af else None
    hot = read_hotspots(cfg.paths.hotspots_bed) if cfg.paths.hotspots_bed else None
    df = classify.classify(counts, hps, cfg.thresholds, pop, hot)
    if not offline:
        df = classify.add_population(df, hps, cfg.thresholds,
                                     cfg.paths.results_dir / "vep_cache.json")
    out = write_result(df, schemas.VARIANTS_CLASSIFIED, cfg.paths.results_dir)
    df.to_csv(out.with_suffix(".csv"), index=False)
    print(f"classify: {len(df)} variants -> {out}")
    print(df["classification"].value_counts().to_string())


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    d = Paths()
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage", choices=STAGES + ["all"])
    p.add_argument("--fastq-dir", type=Path, default=d.fastq_dir)
    p.add_argument("--panel", type=Path, default=d.panel_bed)
    p.add_argument("--ref", type=Path, default=d.reference)
    p.add_argument("--population-af", type=Path, default=d.population_af)
    p.add_argument("--hotspots", type=Path, default=d.hotspots_bed,
                   help="hotspot BED used for gene names")
    p.add_argument("--bam-dir", type=Path, default=d.bam_dir,
                   help="folder searched recursively for *.bam (count stage)")
    p.add_argument("--work-dir", type=Path, default=d.work_dir)
    p.add_argument("--results-dir", type=Path, default=d.results_dir)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--offline", action="store_true",
                   help="classify: skip the gnomAD / ClinVar lookup (Ensembl VEP REST)")
    p.add_argument("--dry-run", action="store_true", help="align: print commands, run nothing")
    return p.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    a = parse_args(argv)
    cfg = Config(
        paths=Paths(a.fastq_dir, a.panel, a.ref, a.population_af, a.work_dir, a.results_dir,
                    a.hotspots, a.bam_dir),
        thresholds=Thresholds(),
        threads=a.threads,
    )
    runners = {
        "homopolymers": lambda: stage_homopolymers(cfg),
        "align": lambda: stage_align(cfg, a.dry_run),
        "count": lambda: stage_count(cfg),
        "stats": lambda: stage_stats(cfg),
        "classify": lambda: stage_classify(cfg, a.offline),
        "bed": lambda: stage_bed(cfg),
    }
    for stage in ALL if a.stage == "all" else [a.stage]:
        runners[stage]()


if __name__ == "__main__":
    main()
