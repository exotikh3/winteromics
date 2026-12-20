import numpy as np
import pandas as pd
import pytest

from winteromics.classify import add_background, classify, classify_row
from winteromics.config import Thresholds

T = Thresholds()


def call(vaf, depth=1000, bg=0.01, spread=0.005, q=1e-10, length=5, cohort="tumor"):
    return classify_row(vaf=vaf, depth=depth, background=bg, background_spread=spread,
                        q_value=q, length=length, cohort=cohort, t=T)[0]


def test_low_depth():
    assert call(0.5, depth=20) == "low_depth"


def test_germline_het_and_hom():
    assert call(0.48) == "germline_het"
    assert call(0.97) == "germline_hom"


def test_not_significant_is_noise():
    assert call(0.03, bg=0.02, q=0.4) == "noise"


def test_small_excess_over_background_is_noise_even_if_significant():
    assert call(0.04, bg=0.02, q=1e-6) == "noise"


def test_clear_low_vaf_excess_in_tumour_is_somatic():
    assert call(0.20, bg=0.02, q=1e-30) == "somatic"


def test_same_signal_in_blood_is_low_confidence_not_somatic():
    assert call(0.20, bg=0.02, q=1e-30, cohort="blood") == "low_confidence"


def test_unreliable_site_turns_calls_into_low_confidence():
    assert call(0.48, bg=0.25, spread=0.05, q=1e-6, length=8) == "low_confidence"
    assert call(0.30, bg=0.02, q=1e-9, length=12) == "low_confidence"


def site(sample, cohort, delta, reads, depth):
    return {"sample": sample, "cohort": cohort, "hp_id": "h1", "observed_length": 5 + delta,
            "delta": delta, "reads": reads, "depth": depth, "fraction": reads / depth}


def test_background_is_leave_one_out_within_the_same_cohort():
    rows = [site(f"T{i}", "tumor", 1, 10, 1000) for i in range(5)]
    rows += [site("T9", "tumor", 1, 500, 1000)]
    rows += [site(f"B{i}", "blood", 1, 100, 1000) for i in range(5)]
    df = add_background(pd.DataFrame(rows), min_depth=100)
    t9 = df[df["sample"] == "T9"].iloc[0]
    t0 = df[df["sample"] == "T0"].iloc[0]
    assert t9["background_vaf"] == pytest.approx(0.01)   # its own 50% is excluded
    assert t0["background_vaf"] == pytest.approx(0.01)   # blood's 10% is not mixed in
    # samples with no reads at this delta count as 0% in the background
    rows2 = rows + [{**site("T5", "tumor", 0, 1000, 1000)}]
    df2 = add_background(pd.DataFrame(rows2), min_depth=100)
    assert df2[df2["sample"] == "T9"].iloc[0]["n_background"] == 6


def test_classify_end_to_end_flags_outlier_and_cosmic():
    rows = []
    for i in range(10):
        rows += [site(f"T{i}", "tumor", 0, 980, 1000), site(f"T{i}", "tumor", 1, 20, 1000)]
    rows += [site("TX", "tumor", 0, 500, 1000), site("TX", "tumor", 1, 500, 1000)]
    rows += [site("TS", "tumor", 0, 800, 1000), site("TS", "tumor", 1, 200, 1000)]
    hps = pd.DataFrame([{"hp_id": "h1", "chrom": "chr7", "start": 100, "end": 105, "base": "A",
                         "length": 5, "amplicon": "a", "gene": "BRAF", "left_context": "C",
                         "right_context": "G"}])
    hot = pd.DataFrame([{"chrom": "chr7", "start": 102, "end": 103, "name": "COSM1"}])
    df = classify(pd.DataFrame(rows), hps, T, hotspots=hot)
    calls = df.set_index("sample")["classification"]
    assert calls["TX"] == "germline_het" and calls["TS"] == "somatic"
    assert (calls.drop(["TX", "TS"]) == "noise").all()
    assert (df["cosmic_ids"] == "COSM1").all()


def test_genotype_like_spread_in_cohort_means_common_germline():
    # the cohort is a mix of 0 / 50 / 100% carriers -> wide background, not significant
    assert call(0.48, bg=0.45, spread=0.25, q=0.5, length=4) == "germline_het"


def test_tight_high_background_at_short_run_is_systematic_noise_not_germline():
    # e.g. a -1 seen at ~44% in nearly every sample with little spread: an artefact
    assert call(0.44, bg=0.43, spread=0.02, q=0.5, length=4) == "noise"


def test_somatic_call_common_in_population_is_demoted():
    from winteromics.classify import demote_common
    df = pd.DataFrame({"classification": ["somatic", "somatic", "germline_het"],
                       "population_af": [0.2, np.nan, 0.3], "reason": ["", "", ""]})
    out = demote_common(df, T)
    assert out["classification"].tolist() == ["low_confidence", "somatic", "germline_het"]
    assert "gnomAD" in out.loc[0, "reason"]


def test_no_35_percent_cut_somatic_runs_up_to_the_het_window():
    assert call(0.37, bg=0.02, q=1e-30) == "somatic"
    assert call(0.41) == "germline_het"
    assert call(0.62) == "low_confidence"


def test_reviewed_call_overrides_the_rule_based_label():
    from winteromics.classify import apply_reviewed
    df = pd.DataFrame({"sample": ["VP_3434", "VP_3434"], "hp_id": ["h1", "h1"], "delta": [-1, 1],
                       "classification": ["low_confidence", "noise"], "reason": ["x", "y"]})
    out = apply_reviewed(df, (("VP_3434", "h1", -1, "somatic", "seen in tumour B340 too"),))
    assert out["classification"].tolist() == ["somatic", "noise"]
    assert "reviewed" in out.loc[0, "reason"] and "B340" in out.loc[0, "reason"]
