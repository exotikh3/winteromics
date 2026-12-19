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
    # One row per (homopolymer, cohort), summarised across the samples of that cohort.
    # Only samples with depth >= Thresholds.min_depth at the site are used.
    REGION_STATS: [
        "hp_id",
        "cohort",                  # tumor | blood | all
        "chrom", "start", "end", "base", "length", "gene",
        "n_samples",
        "median_depth",
        "mean_ref_fraction",       # share of reads matching the reference length
        "mean_indel_fraction",     # 1 - ref fraction, averaged over samples
        "median_indel_fraction",
        "iqr_indel_fraction",
        "sd_indel_fraction",
        "cv_indel_fraction",       # sd / mean
        "mean_del1", "mean_ins1", "mean_del2", "mean_ins2",  # share of reads at -1, +1, -2, +2
        "instability_score",       # = median indel fraction; higher = less reliable
        "rank",                    # 1 = least stable site within the cohort
    ],
    # One row per (sample, homopolymer, non-reference length) with a call
    VARIANTS_CLASSIFIED: [
        "sample", "cohort", "hp_id", "chrom", "start", "end", "base", "length", "gene",
        "observed_length", "delta", "reads", "depth", "vaf",
        "cohort_background_vaf",  # leave-one-out median VAF of this delta, same site and cohort
        "background_spread",      # robust SD (1.4826 * MAD) of that background
        "n_background",           # samples the background was computed from
        "p_value", "q_value",     # beta-binomial test: reads above the background? (BH-adjusted)
        "population_af",          # gnomAD AF (Ensembl VEP, GRCh37) for non-noise calls, else NaN
        "dbsnp_id",               # known variant(s) at the same spot, e.g. rs121913291
        "clin_sig",               # ClinVar significance of those, e.g. pathogenic
        "consequence",            # VEP most severe consequence, e.g. frameshift_variant
        "cosmic_ids",             # COSMIC hotspots of the panel overlapping the run, "" if none
        "classification",         # see CLASSES
        "reason",                 # short human-readable explanation of the call
    ],
}

CLASSES = ("noise", "germline_het", "germline_hom", "somatic", "low_confidence", "low_depth")


def empty(name: str) -> pd.DataFrame:
    return pd.DataFrame(columns=COLUMNS[name])


def validate(name: str, df: pd.DataFrame) -> pd.DataFrame:
    """Raise if df is missing required columns; return it ordered as in the schema."""
    missing = [c for c in COLUMNS[name] if c not in df.columns]
    if missing:
        raise ValueError(f"{name}: missing columns {missing}")
    return df[COLUMNS[name]]
