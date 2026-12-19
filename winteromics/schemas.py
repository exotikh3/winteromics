"""Column contracts for the Parquet files in results/.

The pipeline writes these and the Streamlit app reads them, so this file is the
single source of truth both sides agree on. Coordinates are 0-based, half-open
(BED style) unless stated otherwise.
"""
from __future__ import annotations

import pandas as pd

HOMOPOLYMERS = "homopolymers"
PER_SAMPLE_COUNTS = "per_sample_counts"
REGION_STATS = "region_stats"
VARIANTS_CLASSIFIED = "variants_classified"

COLUMNS: dict[str, list[str]] = {
    # One row per homopolymer run in the panel (warm-up output)
    HOMOPOLYMERS: [
        "hp_id",       # "chr:start-end:base", stable key used everywhere else
        "chrom", "start", "end",
        "base",        # A / C / G / T
        "length",      # reference run length
        "amplicon",    # panel region name from the BED
        "gene",
        "left_context", "right_context",  # flanking reference bases (for the ML bonus)
    ],
    # One row per (sample, homopolymer, observed run length) = a histogram per site
    PER_SAMPLE_COUNTS: [
        "sample",
        "cohort",           # tumor | blood (from the BAM read group LB, else the folder name)
        "hp_id",
        "observed_length",  # run length seen in the read
        "delta",            # observed_length - reference length (0 = matches reference)
        "reads",            # reads supporting that length
        "depth",            # total informative reads at the site in this sample
        "fraction",         # reads / depth
    ],
    # One row per homopolymer, summarised across the cohort
    REGION_STATS: [
        "hp_id", "chrom", "start", "end", "base", "length", "gene",
        "n_samples",
        "median_depth",
        "mean_ref_fraction",     # share of reads matching the reference length
        "mean_indel_fraction",   # 1 - mean_ref_fraction
        "sd_indel_fraction",
        "instability_score",     # ranking metric, higher = less reliable
        "rank",
    ],
    # One row per (sample, homopolymer, non-reference length) with a call
    VARIANTS_CLASSIFIED: [
        "sample", "hp_id", "chrom", "start", "end", "base", "length", "gene",
        "delta", "reads", "depth", "vaf",
        "cohort_background_vaf",  # typical VAF of this delta at this site across samples
        "population_af",          # NaN if unknown
        "classification",         # noise | germline_het | germline_hom | somatic | low_depth
        "reason",                 # short human-readable explanation of the call
    ],
}

CLASSES = ("noise", "germline_het", "germline_hom", "somatic", "low_depth")


def empty(name: str) -> pd.DataFrame:
    return pd.DataFrame(columns=COLUMNS[name])


def validate(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Raise if df is missing required columns; return it ordered as in the schema."""
    missing = [c for c in COLUMNS[name] if c not in df.columns]
    if missing:
        raise ValueError(f"{name}: missing columns {missing}")
    return df[COLUMNS[name]]
