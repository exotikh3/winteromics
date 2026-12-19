"""Noise model: LightGBM on sequence context vs a baseline that only knows the run length.

The target is log10(noise + PSEUDO): noise spans three orders of magnitude and the log keeps
long runs from dominating the loss. Run length explains most of it, so the model is the
length baseline plus a LightGBM correction learned on the residual: the trees only have to
find what the context adds. With ~400 sites a small, curated feature set and an L1 loss
generalise better than every feature (checked with the same grouped CV). Cross-validation groups sites by amplicon, so runs that
share an amplicon (same PCR product, same coverage, overlapping flanks) never sit on both sides
of a split.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score
from sklearn.model_selection import GroupKFold

from winteromics.ml import features as feat

PSEUDO = 1e-3
PARAMS = dict(objective="l1", n_estimators=200, learning_rate=0.02, num_leaves=4,
              min_child_samples=20, subsample=0.8, subsample_freq=1, colsample_bytree=0.7,
              reg_lambda=5.0, verbose=-1)
FEATURES = ["length", "base_is_gc", "base_A", "base_C", "base_G", "base_T",
            "gc_flank10", "gc_flank5", "flow_gap_left", "flow_gap_right",
            "left2_same", "right2_same", "longest_other_run", "same_base_flank5",
            "amp_gc", "dist_amp_edge"]
MODEL_FILE = "noise_model.txt"
META_FILE = "noise_model.json"


def to_log(noise) -> np.ndarray:
    return np.log10(np.asarray(noise, dtype=float) + PSEUDO)


def from_log(y) -> np.ndarray:
    return np.clip(10 ** np.asarray(y, dtype=float) - PSEUDO, 0, 1)


def grouped_folds(df: pd.DataFrame, n_splits: int = 5):
    return list(GroupKFold(n_splits=n_splits).split(df, groups=df["amplicon"]))


class LengthBaseline:
    """Median log-noise per run length seen in training; unseen lengths take the nearest one."""

    def fit(self, length, y):
        s = pd.Series(np.asarray(y), index=np.asarray(length)).groupby(level=0).median()
        self.table = s.sort_index()
        return self

    @classmethod
    def from_dict(cls, d: dict) -> "LengthBaseline":
        b = cls()
        b.table = pd.Series({int(k): v for k, v in d.items()}).sort_index()
        return b

    def to_dict(self) -> dict:
        return {str(int(k)): float(v) for k, v in self.table.items()}

    def predict(self, length):
        known = self.table.index.to_numpy()
        idx = np.abs(np.asarray(length)[:, None] - known[None, :]).argmin(axis=1)
        return self.table.to_numpy()[idx]


def _lgbm(seed: int):
    import lightgbm as lgb
    return lgb.LGBMRegressor(random_state=seed, **PARAMS)


def _metrics(y_true_log, y_pred_log) -> dict:
    return {"spearman": float(spearmanr(y_true_log, y_pred_log).statistic),
            "r2_log": float(r2_score(y_true_log, y_pred_log)),
            "mae_log": float(mean_absolute_error(y_true_log, y_pred_log))}


@dataclass
class TrainResult:
    metrics: pd.DataFrame        # rows: baseline_length, lightgbm
    oof: pd.DataFrame            # out-of-fold predictions per site
    final_model: object          # LightGBM residual model fitted on all sites
    baseline: LengthBaseline     # length baseline fitted on all sites
    feature_names: list[str]
    X: pd.DataFrame
    risk_cutoffs: dict


def train_and_evaluate(table: pd.DataFrame, target: str = "noise", n_splits: int = 5,
                       seed: int = 0) -> TrainResult:
    """`table`: one row per site with amplicon, base, length, left/right_context,
    dist_amp_edge, amp_len and the target column (noise fraction)."""
    table = table.dropna(subset=[target]).reset_index(drop=True)
    X = feat.feature_frame(table)[FEATURES]
    y = to_log(table[target])
    length = table["length"]
    oof_base = np.zeros(len(table))
    oof_gbm = np.zeros(len(table))
    for tr, te in grouped_folds(table, n_splits):
        base = LengthBaseline().fit(length.iloc[tr], y[tr])
        m = _lgbm(seed).fit(X.iloc[tr], y[tr] - base.predict(length.iloc[tr]))
        oof_base[te] = base.predict(length.iloc[te])
        oof_gbm[te] = oof_base[te] + m.predict(X.iloc[te])
    metrics = pd.DataFrame({"baseline_length": _metrics(y, oof_base),
                            "lightgbm": _metrics(y, oof_gbm)}).T
    # does the context rank sites better than length alone *among runs of the same length*?
    metrics["within_length_spearman"] = [0.0, float(spearmanr(y - oof_base, oof_gbm - oof_base).statistic)]
    final_base = LengthBaseline().fit(length, y)
    final = _lgbm(seed).fit(X, y - final_base.predict(length))
    oof = table[["hp_id", "amplicon", "base", "length"]].copy()
    oof["observed_noise"] = table[target].to_numpy()
    oof["pred_baseline"] = from_log(oof_base)
    oof["pred_lightgbm"] = from_log(oof_gbm)
    # risk tiers from the cross-validated predictions: top 20 % = high, below median = low
    cut = {"medium": float(np.quantile(oof["pred_lightgbm"], 0.5)),
           "high": float(np.quantile(oof["pred_lightgbm"], 0.8))}
    return TrainResult(metrics, oof, final, final_base, list(X.columns), X, cut)


@dataclass
class LoadedModel:
    booster: object
    baseline: LengthBaseline
    feature_names: list[str]
    risk_cutoffs: dict

    def predict_noise(self, X: pd.DataFrame) -> np.ndarray:
        y = self.baseline.predict(X["length"]) + self.booster.predict(X[self.feature_names])
        return from_log(y)


def save(res: TrainResult, out_dir: Path) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res.final_model.booster_.save_model(str(out_dir / MODEL_FILE))
    (out_dir / META_FILE).write_text(json.dumps(
        {"features": res.feature_names, "risk_cutoffs": res.risk_cutoffs, "pseudo": PSEUDO,
         "length_baseline_log10": res.baseline.to_dict(),
         "target": "log10(median indel fraction + pseudo) = length baseline + LightGBM residual"},
        indent=2))
    return out_dir


def load(model_dir: Path) -> LoadedModel:
    import lightgbm as lgb
    model_dir = Path(model_dir)
    meta = json.loads((model_dir / META_FILE).read_text())
    booster = lgb.Booster(model_file=str(model_dir / MODEL_FILE))
    return LoadedModel(booster, LengthBaseline.from_dict(meta["length_baseline_log10"]),
                       meta["features"], meta["risk_cutoffs"])


def risk_tier(pred: np.ndarray, cutoffs: dict) -> np.ndarray:
    return np.where(pred >= cutoffs["high"], "high",
                    np.where(pred >= cutoffs["medium"], "medium", "low"))


def score_runs(m: LoadedModel, runs: pd.DataFrame) -> pd.DataFrame:
    out = runs.reset_index(drop=True).copy()
    if out.empty:
        return out.assign(predicted_noise=[], risk=[])
    out["predicted_noise"] = m.predict_noise(feat.feature_frame(out))
    out["risk"] = risk_tier(out["predicted_noise"].to_numpy(), m.risk_cutoffs)
    return out


def score_sequence(m: LoadedModel, seq: str, min_len: int = 4) -> pd.DataFrame:
    return score_runs(m, feat.scan_sequence(seq, min_len))
