"""Plots and tables for results/ml/: what the model learned, in a form a panel designer can use."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from winteromics.ml import model

BLUE, ORANGE, GREY = "#2b6cb0", "#dd6b20", "#a0aec0"


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"figure.dpi": 130, "axes.spines.top": False, "axes.spines.right": False,
                         "font.size": 9})
    return plt


def plot_obs_vs_pred(res: model.TrainResult, path: Path) -> None:
    plt = _plt()
    o = res.oof
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharex=True, sharey=True)
    for ax, col, name, color in [(axes[0], "pred_baseline", "baseline_length", GREY),
                                 (axes[1], "pred_lightgbm", "lightgbm", BLUE)]:
        x = o["observed_noise"] + model.PSEUDO
        y = o[col] + model.PSEUDO
        ax.scatter(x, y, s=10, alpha=0.6, color=color, edgecolor="none")
        lim = [min(x.min(), y.min()) * 0.8, max(x.max(), y.max()) * 1.2]
        ax.plot(lim, lim, color="black", lw=0.7, ls="--")
        ax.set_xscale("log"), ax.set_yscale("log")
        m = res.metrics.loc[name]
        ax.set_title(f"{'Length only' if name == 'baseline_length' else 'LightGBM, full context'}\n"
                     f"Spearman {m.spearman:.2f}, R² (log) {m.r2_log:.2f}")
        ax.set_xlabel("observed noise (median indel fraction)")
    axes[0].set_ylabel("predicted, out-of-fold (grouped by amplicon)")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_noise_by_length(table: pd.DataFrame, path: Path) -> None:
    plt = _plt()
    t = table.assign(length_bin=table["length"].clip(upper=8),
                     kind=np.where(table["base"].isin(["A", "T"]), "A/T run", "G/C run"))
    bins = sorted(t["length_bin"].unique())
    fig, ax = plt.subplots(figsize=(6, 3.8))
    for k, (kind, color) in enumerate([("A/T run", ORANGE), ("G/C run", BLUE)]):
        data = [t.loc[(t.length_bin == b) & (t.kind == kind), "noise"] + model.PSEUDO for b in bins]
        pos = np.arange(len(bins)) + (k - 0.5) * 0.35
        bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=True,
                        flierprops={"markersize": 2})
        for patch in bp["boxes"]:
            patch.set_facecolor(color), patch.set_alpha(0.6)
        ax.plot([], [], color=color, lw=6, alpha=0.6, label=kind)
    ax.set_xticks(range(len(bins)), [f"{b}" if b < 8 else "8+" for b in bins])
    ax.set_yscale("log")
    ax.set_xlabel("reference run length, bp")
    ax.set_ylabel("noise (median indel fraction)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def shap_values(res: model.TrainResult) -> np.ndarray:
    import shap
    return shap.TreeExplainer(res.final_model).shap_values(res.X)


def plot_shap(res: model.TrainResult, sv: np.ndarray, out: Path) -> pd.DataFrame:
    import shap
    plt = _plt()
    shap.summary_plot(sv, res.X, max_display=15, show=False, plot_size=(7, 5))
    plt.title("SHAP: how each feature moves predicted noise (log10)")
    plt.tight_layout()
    plt.savefig(out / "shap_summary.png")
    plt.close("all")
    imp = (pd.DataFrame({"feature": res.feature_names,
                         "mean_abs_shap": np.abs(sv).mean(axis=0),
                         "lgbm_gain": res.final_model.booster_.feature_importance("gain")})
           .sort_values("mean_abs_shap", ascending=False))
    imp.to_csv(out / "feature_importance.tsv", sep="\t", index=False, float_format="%.4f")
    top = imp.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.barh(top["feature"], top["mean_abs_shap"], color=BLUE)
    ax.set_xlabel("mean |SHAP| (log10 noise)")
    ax.set_title("Feature importance")
    fig.tight_layout()
    fig.savefig(out / "shap_importance.png")
    plt.close(fig)
    return imp


def context_effects(res: model.TrainResult, table: pd.DataFrame) -> pd.DataFrame:
    """How much noisier than a typical run of the same length, per simple context rule.

    excess = observed / length-baseline prediction (out of fold); >1 means noisier.
    """
    o = res.oof.merge(table[["hp_id", "left_context", "right_context"]], on="hp_id")
    ratio = (o["observed_noise"] + model.PSEUDO) / (o["pred_baseline"] + model.PSEUDO)
    from winteromics.ml import features as feat
    X = feat.feature_frame(table).set_index(table["hp_id"]).loc[o["hp_id"]].reset_index(drop=True)
    rules = {
        "run base A/T": X["base_is_gc"] == 0,
        "run base G/C": X["base_is_gc"] == 1,
        "interrupted run (XXXXYX / XYXXXX)": (X["left2_same"] == 1) | (X["right2_same"] == 1),
        "another run >=3 bp within 10 bp": X["longest_other_run"] >= 3,
        "GC-rich flanks (>=60 %)": X["gc_flank10"] >= 0.6,
        "AT-rich flanks (<=30 %)": X["gc_flank10"] <= 0.3,
        "tandem dinucleotide in flank (>=3 copies)": X["tandem_dinuc"] >= 3,
        "within 20 bp of amplicon end": X["dist_amp_edge"] <= 20,
        "more than 40 bp from amplicon end": X["dist_amp_edge"] > 40,
    }
    rows = []
    for name, mask in rules.items():
        mask = mask.fillna(False).to_numpy()
        if mask.sum() < 5:
            continue
        rows.append({"context": name, "n_sites": int(mask.sum()),
                     "median_excess": float(np.median(ratio[mask])),
                     "median_excess_others": float(np.median(ratio[~mask]))})
    return pd.DataFrame(rows).sort_values("median_excess", ascending=False)


def write_all(res: model.TrainResult, table: pd.DataFrame, out: Path) -> None:
    out = Path(out)
    plot_obs_vs_pred(res, out / "observed_vs_predicted.png")
    plot_noise_by_length(table, out / "noise_by_length.png")
    sv = shap_values(res)
    plot_shap(res, sv, out)
    context_effects(res, table).to_csv(out / "context_effects.tsv", sep="\t", index=False,
                                       float_format="%.2f")
