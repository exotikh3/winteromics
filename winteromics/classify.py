"""Stage 5 (main problem, part 3): label each homopolymer variant as noise / germline / somatic.

Domain logic in plain words (see README for background):
  * noise     - the same small +/-1 shift shows up at a similar low fraction in most samples:
                it is the sequencer struggling with this run, not biology.
  * germline  - inherited; present in ~50% (heterozygous) or ~100% (homozygous) of reads,
                often common in the population (population AF).
  * somatic   - tumour-only; a fraction clearly above this site's cohort background,
                but not at a germline-like 50/100% level, and rare in the population.
  * low_depth - too few reads to say anything.
"""
from __future__ import annotations

import pandas as pd

from winteromics.config import Thresholds


def background_vaf(counts: pd.DataFrame) -> pd.DataFrame:
    """Per (hp_id, delta): typical fraction across the cohort, e.g. median and MAD.

    TODO: implement. Exclude the sample being tested (leave-one-out) if the cohort is small.
    """
    raise NotImplementedError


def classify_row(vaf: float, depth: int, background: float, background_spread: float,
                 population_af: float | None, t: Thresholds) -> tuple[str, str]:
    """Return (classification, reason) for one variant. Pure function -> easy to unit test.

    TODO: implement the rules, roughly in this order:
      depth < t.min_depth                                          -> low_depth
      vaf >= t.germline_hom_vaf                                    -> germline_hom
      t.germline_het_vaf[0] <= vaf <= t.germline_het_vaf[1]        -> germline_het
      vaf not above background + t.noise_z * spread                -> noise
      vaf >= t.somatic_min_vaf and (population_af or 0) < t.common_pop_af -> somatic
      otherwise                                                    -> noise
    A binomial test of reads vs. depth at the background rate is a sound upgrade over z-scores.
    """
    raise NotImplementedError


def classify(counts: pd.DataFrame, homopolymers: pd.DataFrame, thresholds: Thresholds,
             population_af: pd.DataFrame | None = None) -> pd.DataFrame:
    """Build the variants_classified table from non-reference rows (delta != 0) of counts.

    TODO: implement: background_vaf -> join -> classify_row per row -> schemas.VARIANTS_CLASSIFIED.
    """
    raise NotImplementedError
