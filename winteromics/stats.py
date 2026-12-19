"""Stage 4: cohort statistics per homopolymer and the instability ranking.

For every sample and site we turn the run-length histogram into a few fractions (share of
reads matching the reference length, -1, +1, -2, +2). Per site we then summarise them
across samples, separately for each cohort (tumour and blood were sequenced in different
runs and have different noise) and for everyone together ("all").

The instability score is the cohort *median* indel fraction: a robust statistic, so one
sample carrying a real variant does not make a stable site look unstable.
"""
from __future__ import annotations

import pandas as pd

from winteromics import schemas

DELTA_COLUMNS = {-1: "del1", 1: "ins1", -2: "del2", 2: "ins2"}


def site_table(counts: pd.DataFrame) -> pd.DataFrame:
    """One row per (sample, cohort, hp_id): depth, ref/indel fraction and the +/-1, +/-2 shares."""
    keys = ["sample", "cohort", "hp_id"]
    wide = counts.pivot_table(index=keys, columns="delta", values="fraction",
                              aggfunc="sum", fill_value=0.0)
    out = counts.groupby(keys)["depth"].first().to_frame()
    out["ref_fraction"] = wide[0] if 0 in wide.columns else 0.0
    out["indel_fraction"] = 1.0 - out["ref_fraction"]
    for delta, name in DELTA_COLUMNS.items():
        out[name] = wide[delta] if delta in wide.columns else 0.0
    return out.reset_index()


def _summarise(sites: pd.DataFrame) -> pd.DataFrame:
    g = sites.groupby("hp_id")
    ind = g["indel_fraction"]
    out = pd.DataFrame({
        "n_samples": g.size(),
        "median_depth": g["depth"].median(),
        "mean_ref_fraction": g["ref_fraction"].mean(),
        "mean_indel_fraction": ind.mean(),
        "median_indel_fraction": ind.median(),
        "iqr_indel_fraction": ind.quantile(0.75) - ind.quantile(0.25),
        "sd_indel_fraction": ind.std(ddof=1).fillna(0.0),
    })
    out["cv_indel_fraction"] = out["sd_indel_fraction"] / out["mean_indel_fraction"].where(
        out["mean_indel_fraction"] > 0)
    for name in DELTA_COLUMNS.values():
        out[f"mean_{name}"] = g[name].mean()
    out["instability_score"] = out["median_indel_fraction"]
    out["rank"] = out["instability_score"].rank(ascending=False, method="min").astype(int)
    return out.reset_index()


def region_stats(counts: pd.DataFrame, homopolymers: pd.DataFrame,
                 min_depth: int = 100) -> pd.DataFrame:
    """Return the region_stats table: one row per (hp_id, cohort), cohorts + "all"."""
    sites = site_table(counts)
    sites = sites[sites["depth"] >= min_depth]
    frames = []
    for cohort, sub in [*sites.groupby("cohort"), ("all", sites)]:
        frames.append(_summarise(sub).assign(cohort=cohort))
    df = pd.concat(frames, ignore_index=True)
    coords = homopolymers[["hp_id", "chrom", "start", "end", "base", "length", "gene"]]
    df = df.merge(coords, on="hp_id", how="left")
    df = df.sort_values(["cohort", "rank", "hp_id"]).reset_index(drop=True)
    return schemas.validate(schemas.REGION_STATS, df)
