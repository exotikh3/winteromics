import pandas as pd
import pytest

from winteromics import schemas
from winteromics.stats import region_stats, site_table


def hps():
    return pd.DataFrame([
        {"hp_id": "h1", "chrom": "chr1", "start": 10, "end": 14, "base": "A", "length": 4,
         "amplicon": "a", "gene": "G1", "left_context": "C", "right_context": "G"},
        {"hp_id": "h2", "chrom": "chr1", "start": 50, "end": 58, "base": "T", "length": 8,
         "amplicon": "a", "gene": "G1", "left_context": "C", "right_context": "G"},
    ])


def rows(sample, cohort, hp_id, length, hist):
    depth = sum(hist.values())
    return [{"sample": sample, "cohort": cohort, "hp_id": hp_id, "observed_length": length + d,
             "delta": d, "reads": n, "depth": depth, "fraction": n / depth}
            for d, n in hist.items()]


def counts():
    r = []
    for i in range(4):
        r += rows(f"T{i}", "tumor", "h1", 4, {0: 980, -1: 10, 1: 10})          # 2% noise
        r += rows(f"T{i}", "tumor", "h2", 8, {0: 600, -1: 300, 1: 100})        # 40% noise
        r += rows(f"B{i}", "blood", "h1", 4, {0: 900, -1: 50, 1: 50})          # 10% noise
    r += rows("T9", "tumor", "h1", 4, {0: 20, -1: 5})                          # too shallow
    return pd.DataFrame(r)


def test_site_table_has_one_row_per_sample_and_site_with_delta_fractions():
    s = site_table(counts())
    t0 = s[(s["sample"] == "T0") & (s["hp_id"] == "h2")].iloc[0]
    assert t0["depth"] == 1000
    assert t0["indel_fraction"] == pytest.approx(0.4)
    assert t0["del1"] == pytest.approx(0.3) and t0["ins1"] == pytest.approx(0.1)
    assert t0["del2"] == 0 and t0["ins2"] == 0


def test_region_stats_per_cohort_and_ranked_by_instability():
    df = region_stats(counts(), hps(), min_depth=100)
    assert list(df.columns) == schemas.COLUMNS[schemas.REGION_STATS]
    tumor = df[df["cohort"] == "tumor"].set_index("hp_id")
    assert tumor.loc["h1", "n_samples"] == 4             # shallow T9 dropped
    assert tumor.loc["h2", "median_indel_fraction"] == pytest.approx(0.4)
    assert tumor.loc["h2", "rank"] == 1 and tumor.loc["h1", "rank"] == 2
    blood = df[df["cohort"] == "blood"].set_index("hp_id")
    assert blood.loc["h1", "median_indel_fraction"] == pytest.approx(0.1)
    assert "h2" not in blood.index
    assert set(df["cohort"]) == {"tumor", "blood", "all"}
