"""Per-site noise level: how often reads show a wrong run length at a homopolymer.

For each (sample, site) the indel fraction is the share of reads whose run length differs
from the reference. Germline variants are not noise, so a sample is dropped for a site when
one non-reference length carries a VAF-like share of reads (het ~0.5, hom ~1) and clearly
dominates the other wrong lengths. Long runs smear reads over several lengths instead; that
pattern is noise and is kept.
"""
from __future__ import annotations

import pandas as pd

GERMLINE_MIN_FRACTION = 0.30   # one wrong length with at least this share of reads ...
GERMLINE_DOMINANCE = 2.0       # ... and at least this many times all other wrong lengths together


def sample_site_table(counts: pd.DataFrame, min_depth: int = 100) -> pd.DataFrame:
    """One row per (sample, site): indel fraction, depth and whether it looks germline."""
    c = counts[counts["depth"] >= min_depth]
    alt = c[c["delta"] != 0]
    keys = ["sample", "cohort", "hp_id"]
    base = c.groupby(keys, as_index=False).agg(depth=("depth", "first"))
    agg = alt.groupby(keys).agg(indel_fraction=("fraction", "sum"), top_alt=("fraction", "max"))
    t = base.join(agg, on=keys).fillna({"indel_fraction": 0.0, "top_alt": 0.0})
    rest = t["indel_fraction"] - t["top_alt"]
    t["germline"] = (t["top_alt"] >= GERMLINE_MIN_FRACTION) & (t["top_alt"] >= GERMLINE_DOMINANCE * rest)
    return t


def site_noise(counts: pd.DataFrame, min_depth: int = 100, min_samples: int = 5) -> pd.DataFrame:
    """One row per site: median indel fraction over non-germline samples, overall and per cohort.

    Columns: hp_id, noise, noise_blood, noise_tumor, n_samples, n_germline, germline_share.
    Sites with fewer than `min_samples` usable samples are dropped.
    """
    t = sample_site_table(counts, min_depth)
    germ = t.groupby("hp_id").agg(n_germline=("germline", "sum"), n_total=("germline", "size"))
    clean = t[~t["germline"]]
    out = clean.groupby("hp_id").agg(noise=("indel_fraction", "median"),
                                     n_samples=("indel_fraction", "size"))
    per_cohort = clean.pivot_table(index="hp_id", columns="cohort", values="indel_fraction",
                                   aggfunc="median")
    for cohort in ("blood", "tumor"):
        out[f"noise_{cohort}"] = per_cohort[cohort] if cohort in per_cohort else float("nan")
    out = out.join(germ, how="outer").fillna({"n_samples": 0})
    out["germline_share"] = out["n_germline"] / out["n_total"]
    out = out[out["n_samples"] >= min_samples].drop(columns="n_total")
    out["n_samples"] = out["n_samples"].astype(int)
    out["n_germline"] = out["n_germline"].astype(int)
    return out.reset_index()[["hp_id", "noise", "noise_blood", "noise_tumor",
                              "n_samples", "n_germline", "germline_share"]]
