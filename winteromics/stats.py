"""Stage 4 (main problem, part 2): cohort statistics per homopolymer and instability ranking."""
from __future__ import annotations

import pandas as pd


def region_stats(counts: pd.DataFrame, homopolymers: pd.DataFrame) -> pd.DataFrame:
    """Summarise per_sample_counts across samples into the region_stats table.

    TODO: implement:
      1. per (sample, hp_id): ref_fraction = fraction where delta == 0
      2. per hp_id across samples: n_samples, median_depth, mean/sd of indel fraction
      3. instability_score: start simple (mean_indel_fraction), then consider weighting by
         depth or using a robust stat (median, MAD) so one tumour with a real indel does
         not make the whole site look "unstable"
      4. rank descending by instability_score; join coordinates/gene from homopolymers
    The organisers promised an example output format: align column names with it when it
    arrives (and update schemas.REGION_STATS).
    """
    raise NotImplementedError
