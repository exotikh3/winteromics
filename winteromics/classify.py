"""Stage 5: label each homopolymer variant as noise / germline / somatic.

A "variant" is one (sample, homopolymer, observed length != reference) with at least one read.

1. Background. For each site, alt length and cohort we take the VAF of that alt length in
   every *other* sample of the same cohort (leave-one-out, samples without such reads count
   as 0) and use their median as the expected noise level, with 1.4826 * MAD as its spread.
   Tumour and blood are kept apart because they were sequenced in different runs.
2. Test. Alt reads are compared with that background with a one-sided beta-binomial test:
   the beta-binomial (not a plain binomial) because noise varies between samples more than
   read sampling alone explains. P-values are BH-adjusted over all variants.
3. Rules (classify_row):
     depth < min_depth                                   -> low_depth
     not significant, or VAF - background < min_excess   -> noise
       (except: germline-like VAF at a short run where the cohort itself is spread out
        like genotypes 0/50/100% -> a common germline variant many samples share)
     long run or high background                         -> low_confidence
     VAF >= 85%                                          -> germline_hom
     40% <= VAF <= 60%                                   -> germline_het
     5% <= VAF < 40%, tumour                             -> somatic
     5% <= VAF < 40%, blood                              -> low_confidence (CHIP or artefact)
     anything else (60-85%)                              -> low_confidence
4. Reviewed calls (Thresholds.reviewed_calls) override the rules, see apply_reviewed.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from winteromics import schemas
from winteromics.config import Thresholds


def _germline(vaf: float, t: Thresholds) -> str | None:
    if vaf >= t.germline_hom_vaf:
        return "germline_hom"
    if t.germline_het_vaf[0] <= vaf <= t.germline_het_vaf[1]:
        return "germline_het"
    return None


def classify_row(vaf: float, depth: int, background: float, background_spread: float,
                 q_value: float, length: int, cohort: str, t: Thresholds) -> tuple[str, str]:
    """Return (classification, reason) for one variant. Pure function, see module docstring."""
    if depth < t.min_depth:
        return "low_depth", f"depth {depth} < {t.min_depth}"
    excess = vaf - background
    significant = q_value <= t.max_q_value and excess >= t.min_excess_vaf
    if not significant:
        g = _germline(vaf, t)
        if g and length <= t.short_run_len and background_spread >= t.genotype_spread:
            return g, (f"VAF {vaf:.2f}; the cohort varies like genotypes (spread "
                       f"{background_spread:.2f}): common germline variant")
        return "noise", f"VAF {vaf:.3f} within cohort background {background:.3f} (q={q_value:.2g})"
    if length >= t.unreliable_len or background >= t.unreliable_background:
        return "low_confidence", (f"above background ({vaf:.2f} vs {background:.2f}) but site is "
                                  f"unreliable ({length} bp run, background {background:.2f})")
    g = _germline(vaf, t)
    if g:
        return g, f"VAF {vaf:.2f}, background {background:.3f}"
    if t.somatic_min_vaf <= vaf < t.germline_het_vaf[0]:
        if cohort == "tumor":
            return "somatic", f"VAF {vaf:.2f} vs background {background:.3f} (q={q_value:.2g})"
        return "low_confidence", f"VAF {vaf:.2f} in blood: clonal haematopoiesis or artefact"
    return "low_confidence", f"VAF {vaf:.2f} between germline het and hom levels"


def add_background(counts: pd.DataFrame, min_depth: int = 100,
                   min_spread: float = 0.0) -> pd.DataFrame:
    """Non-reference rows of counts plus background_vaf, background_spread and n_background."""
    depth = counts.groupby(["hp_id", "cohort", "sample"])["depth"].first()
    alt = counts[counts["delta"] != 0]
    out = []
    for (hp_id, cohort), sub in alt.groupby(["hp_id", "cohort"]):
        covered = depth.loc[(hp_id, cohort)]
        covered = covered[covered >= min_depth].index
        wide = sub.pivot_table(index="sample", columns="delta", values="fraction", aggfunc="sum")
        wide = wide.reindex(covered.union(wide.index)).fillna(0.0)
        for delta in wide.columns:
            col = wide[delta]
            ok = col.loc[covered]
            for row in sub[sub["delta"] == delta].itertuples(index=False):
                others = ok.drop(row.sample, errors="ignore").to_numpy()
                if len(others) == 0:
                    bg, sd = np.nan, np.nan
                else:
                    bg = float(np.median(others))
                    sd = max(1.4826 * float(np.median(np.abs(others - bg))), min_spread)
                out.append({**row._asdict(), "background_vaf": bg, "background_spread": sd,
                            "n_background": len(others)})
    cols = [*counts.columns, "background_vaf", "background_spread", "n_background"]
    return pd.DataFrame(out, columns=cols)


def betabinom_pvalue(reads: np.ndarray, depth: np.ndarray, mean: np.ndarray,
                     spread: np.ndarray) -> np.ndarray:
    """P(X >= reads) for X ~ BetaBinomial(depth, mean, var = spread^2), elementwise."""
    from scipy.stats import betabinom

    m = np.clip(np.nan_to_num(mean, nan=1e-3), 1e-4, 0.999)
    var = np.maximum(np.nan_to_num(spread, nan=0.0) ** 2, 1e-8)
    conc = np.clip(m * (1 - m) / var - 1, 1.0, 1e6)  # alpha + beta
    return betabinom.sf(reads - 1, depth, m * conc, (1 - m) * conc)


def bh_adjust(p: np.ndarray) -> np.ndarray:
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def cosmic_overlaps(homopolymers: pd.DataFrame, hotspots: pd.DataFrame | None) -> pd.Series:
    """hp_id -> comma-separated COSMIC/hotspot ids overlapping the run ("" if none)."""
    ids = {}
    for hp in homopolymers.itertuples(index=False):
        hit = [] if hotspots is None else hotspots[
            (hotspots["chrom"] == hp.chrom) & (hotspots["start"] < hp.end)
            & (hotspots["end"] > hp.start)]["name"].astype(str).unique().tolist()
        ids[hp.hp_id] = ",".join(sorted(hit))
    return pd.Series(ids, name="cosmic_ids")


def classify(counts: pd.DataFrame, homopolymers: pd.DataFrame, thresholds: Thresholds,
             population_af: pd.DataFrame | None = None,
             hotspots: pd.DataFrame | None = None) -> pd.DataFrame:
    """Build the variants_classified table (see schemas.VARIANTS_CLASSIFIED)."""
    t = thresholds
    df = add_background(counts, t.min_depth, t.min_spread)
    if df.empty:
        return schemas.empty(schemas.VARIANTS_CLASSIFIED)
    coords = homopolymers[["hp_id", "chrom", "start", "end", "base", "length", "gene"]]
    df = df.merge(coords, on="hp_id", how="left")
    df["vaf"] = df["fraction"]
    df["cohort_background_vaf"] = df["background_vaf"]
    df["p_value"] = betabinom_pvalue(df["reads"].to_numpy(), df["depth"].to_numpy(),
                                     df["background_vaf"].to_numpy(),
                                     df["background_spread"].to_numpy())
    testable = df["depth"] >= t.min_depth
    df["q_value"] = 1.0
    df.loc[testable, "q_value"] = bh_adjust(df.loc[testable, "p_value"].to_numpy())
    df["cosmic_ids"] = df["hp_id"].map(cosmic_overlaps(homopolymers, hotspots)).fillna("")
    df["population_af"] = np.nan
    df["dbsnp_id"] = df["clin_sig"] = df["consequence"] = ""
    if population_af is not None and not population_af.empty:
        key = ["hp_id", "delta"]
        df = df.drop(columns="population_af").merge(
            population_af[[*key, "population_af"]], on=key, how="left")
    calls = [classify_row(r.vaf, int(r.depth), 0.0 if np.isnan(r.background_vaf) else r.background_vaf,
                          r.background_spread, r.q_value, int(r.length), r.cohort, t)
             for r in df.itertuples(index=False)]
    df["classification"] = [c for c, _ in calls]
    df["reason"] = [why for _, why in calls]
    df = apply_reviewed(df, t.reviewed_calls)
    df = df.sort_values(["classification", "q_value"]).reset_index(drop=True)
    return schemas.validate(schemas.VARIANTS_CLASSIFIED, df)


def demote_common(df: pd.DataFrame, t: Thresholds) -> pd.DataFrame:
    """A 'somatic' call that is common in the population is more likely germline or artefact."""
    df = df.copy()
    common = (df["classification"] == "somatic") & (df["population_af"] >= t.common_pop_af)
    for i in df.index[common]:
        df.loc[i, "classification"] = "low_confidence"
        df.loc[i, "reason"] += f"; common in gnomAD (AF {df.loc[i, 'population_af']:.3f})"
    return df


def apply_reviewed(df: pd.DataFrame, reviewed) -> pd.DataFrame:
    """Set the label of calls reviewed by hand: (sample, hp_id, delta, classification, why)."""
    df = df.copy()
    for sample, hp_id, delta, label, why in reviewed:
        hit = (df["sample"] == sample) & (df["hp_id"] == hp_id) & (df["delta"] == delta)
        df.loc[hit, "classification"] = label
        df.loc[hit, "reason"] = f"reviewed: {why}"
    return df


def add_population(df: pd.DataFrame, homopolymers: pd.DataFrame, t: Thresholds,
                   cache: Path) -> pd.DataFrame:
    """Look up gnomAD AF / dbSNP / ClinVar for the calls that are not noise, via Ensembl VEP."""
    from winteromics import popfreq

    mask = ~df["classification"].isin(["noise", "low_depth"])
    if mask.any():
        ann = popfreq.annotate(df[mask], homopolymers, cache)
        for col in ["population_af", "dbsnp_id", "clin_sig", "consequence"]:
            df.loc[mask, col] = ann[col]
    return schemas.validate(schemas.VARIANTS_CLASSIFIED,
                            apply_reviewed(demote_common(df, t), t.reviewed_calls))
