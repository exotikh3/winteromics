"""Tests for the ML bonus: noise target, sequence-context features, grouped CV, predict."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("lightgbm")

from winteromics.ml import features, model, target  # noqa: E402


def _hist(sample, cohort, hp_id, depth, by_delta):
    return [{"sample": sample, "cohort": cohort, "hp_id": hp_id, "observed_length": 5 + d,
             "delta": d, "reads": round(f * depth), "depth": depth, "fraction": f}
            for d, f in by_delta.items()]


def test_site_noise_is_median_indel_fraction_without_germline_samples():
    rows = []
    rows += _hist("s1", "blood", "hp1", 1000, {0: 0.98, -1: 0.02})
    rows += _hist("s2", "blood", "hp1", 1000, {0: 0.96, -1: 0.03, 1: 0.01})
    rows += _hist("s3", "blood", "hp1", 1000, {0: 0.50, -1: 0.50})   # germline het
    rows += _hist("s4", "blood", "hp1", 1000, {-1: 1.0})              # germline hom
    rows += _hist("s5", "tumor", "hp1", 1000, {0: 0.90, 1: 0.10})
    rows += _hist("s6", "blood", "hp1", 20, {0: 0.5, 1: 0.5})        # too shallow
    out = target.site_noise(pd.DataFrame(rows), min_depth=100, min_samples=1).set_index("hp_id")
    r = out.loc["hp1"]
    assert r["n_samples"] == 3
    assert r["n_germline"] == 2
    assert r["noise_blood"] == pytest.approx(0.03)
    assert r["noise_tumor"] == pytest.approx(0.10)
    assert r["noise"] == pytest.approx(0.04)


def test_spread_out_noise_in_a_long_run_is_not_called_germline():
    # long runs smear over several lengths; no single delta dominates -> keep the sample
    rows = _hist("s1", "blood", "hp1", 1000, {0: 0.35, -1: 0.26, 1: 0.24, -2: 0.09, 2: 0.06})
    out = target.site_noise(pd.DataFrame(rows), min_depth=100, min_samples=1)
    assert out.loc[0, "n_germline"] == 0
    assert out.loc[0, "noise"] == pytest.approx(0.65)


def test_run_features_describe_the_context():
    f = features.run_features(left="TTATCTGATT", base="A", length=14, right="GGTAAAATAA")
    assert f["length"] == 14
    assert f["base_is_gc"] == 0
    assert f["left1_T"] == 1 and f["right1_G"] == 1
    assert f["right1_A"] == 0
    # 20 flank bases, 4 of them G/C
    assert f["gc_flank10"] == pytest.approx(4 / 20)
    # AAAA in the right flank: a second run of the same base nearby
    assert f["same_base_flank5"] == 3   # right flank GGTAA + left TGATT -> A,A,A
    assert f["longest_other_run"] == 4
    assert f["right2_same"] == 0


def test_interrupted_homopolymer_is_flagged():
    # AAAAA G AAA: the base after the interruption repeats the run base
    f = features.run_features(left="CCCCCTGCTC", base="A", length=5, right="GAAATTCGCG")
    assert f["right2_same"] == 1
    assert f["left2_same"] == 0


def test_ion_torrent_flow_gaps_between_neighbours_and_run():
    # flow order TACG: C -> A needs 3 flows, A -> G needs 2
    f = features.run_features(left="TTTTTTTTTC", base="A", length=4, right="GTTTTTTTTT")
    assert f["flow_gap_left"] == 3
    assert f["flow_gap_right"] == 2


def test_edge_distance_is_nan_when_unknown():
    f = features.run_features(left="ACGTACGTAC", base="T", length=4, right="GCATGCATGC")
    assert np.isnan(f["dist_amp_edge"])


def test_scan_sequence_finds_runs_with_their_context():
    seq = "ACGTACGTAC" + "TTTTTT" + "GCATGCATGC" + "GGGG" + "A"
    runs = features.scan_sequence(seq, min_len=4)
    assert list(runs["base"]) == ["T", "G"]
    assert list(runs["length"]) == [6, 4]
    assert runs.loc[0, "left_context"] == "ACGTACGTAC"
    assert runs.loc[1, "right_context"] == "A"


def _toy_table(n_amp=12, per_amp=8, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for a in range(n_amp):
        for i in range(per_amp):
            length = int(rng.integers(4, 9))
            left = "".join(rng.choice(list("ACGT"), 10))
            right = "".join(rng.choice(list("ACGT"), 10))
            base = str(rng.choice(list("ACGT")))
            noise = 0.004 * length ** 2 * (2 if base in "AT" else 1)
            rows.append({"hp_id": f"hp{a}_{i}", "amplicon": f"amp{a}", "length": length, "base": base,
                         "left_context": left, "right_context": right, "dist_amp_edge": 20.0,
                         "amp_len": 120.0, "noise": noise})
    return pd.DataFrame(rows)


def test_grouped_cv_never_shares_an_amplicon_between_train_and_test():
    df = _toy_table()
    for train_idx, test_idx in model.grouped_folds(df, n_splits=4):
        assert not set(df.amplicon.iloc[train_idx]) & set(df.amplicon.iloc[test_idx])


def test_model_beats_nothing_and_predicts_new_sequence(tmp_path):
    df = _toy_table()
    res = model.train_and_evaluate(df, n_splits=4, seed=0)
    assert {"baseline_length", "lightgbm"} <= set(res.metrics.index)
    # the toy target depends on length and base, so the full model should not be worse
    assert res.metrics.loc["lightgbm", "spearman"] >= res.metrics.loc["baseline_length", "spearman"] - 0.05
    path = model.save(res, tmp_path)
    loaded = model.load(path)
    scored = model.score_sequence(loaded, "ACGTACGTAC" + "TTTTTTTT" + "GCATGCATGC")
    assert len(scored) == 1
    assert scored.loc[0, "risk"] in {"low", "medium", "high"}
    assert scored.loc[0, "predicted_noise"] > 0
    # the saved model reproduces the in-memory one
    X = res.X.iloc[:5]
    in_memory = model.from_log(res.baseline.predict(X["length"]) + res.final_model.predict(X))
    assert np.allclose(loaded.predict_noise(X), in_memory)


def test_predict_cli_scores_a_bed_against_a_reference(tmp_path, capsys):
    pysam = pytest.importorskip("pysam")
    from winteromics.ml.__main__ import main

    res = model.train_and_evaluate(_toy_table(), n_splits=4, seed=0)
    model.save(res, tmp_path / "m")
    seq = "ACGTACGTACGTGCT" + "AAAAAAA" + "CGTGCATGCAGT" + "CCCC" + "TGACTGACTGA" * 6
    (tmp_path / "ref.fa").write_text(">chrT\n" + seq + "\n")
    pysam.faidx(str(tmp_path / "ref.fa"))
    # the region starts inside the A run: the run is still reported whole
    (tmp_path / "p.bed").write_text("chrT\t18\t90\tAMP1\n")
    out = tmp_path / "scores.tsv"
    main(["predict", "--bed", str(tmp_path / "p.bed"), "--ref", str(tmp_path / "ref.fa"),
          "--model", str(tmp_path / "m"), "--out", str(out)])
    df = pd.read_csv(out, sep="\t")
    assert set(zip(df.start, df.base, df.length)) == {(15, "A", 7), (34, "C", 4)}
    # flanks come from the reference, not cut at the region start
    a = df[df.base == "A"].iloc[0]
    assert a.left_context == seq[5:15]
    assert a.dist_amp_edge == 0
    assert {"predicted_noise", "risk", "region"} <= set(df.columns)

    main(["predict", "--seq", seq, "--model", str(tmp_path / "m")])
    assert "predicted_noise" in capsys.readouterr().out
