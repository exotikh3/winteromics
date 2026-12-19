import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import RESULTS_DIR  # noqa: E402

ui.setup_page("ML noise model")
ui.hero("Which sequence context makes homopolymer noise worse",
        "A gradient-boosted model predicts each site's noise from its run length and the bases around it, "
        "and is compared with a length-only baseline.",
        kicker="Bonus · machine learning")
ml = RESULTS_DIR / "ml"
if not (ml / "cv_metrics.tsv").exists():
    st.info(f"`{ml}` not found. Train the model first: `make ml`.", icon=":material/model_training:")
    st.stop()


def tsv(name: str) -> pd.DataFrame | None:
    p = ml / f"{name}.tsv"
    return pd.read_csv(p, sep="\t") if p.exists() else None


metrics = tsv("cv_metrics")
main = metrics[metrics["target"] == "noise"].set_index("model") if "target" in metrics else None
if main is not None and {"baseline_length", "lightgbm"} <= set(main.index):
    b, g = main.loc["baseline_length"], main.loc["lightgbm"]
    ui.kpis([
        ("Spearman · length only", f"{b['spearman']:.2f}", "baseline ranking of sites"),
        ("Spearman · length + context", f"{g['spearman']:.2f}", f"{g['spearman'] - b['spearman']:+.2f} vs baseline"),
        ("Within-length Spearman", f"{g.get('within_length_spearman', float('nan')):.2f}",
         "what context adds at equal length"),
        ("Sites", ui.fmt_int(g.get("n_sites", 0)), "cross-validated, grouped by amplicon"),
    ], accents=[ui.MUTED, ui.TEAL, ui.INDIGO, "#d97706"])

ui.section("Does context help beyond run length?",
           "Cross-validated, grouped by amplicon. baseline_length = noise from run length only; "
           "lightgbm = length + context. spearman: how well sites are ranked by noise.")
st.dataframe(metrics, width="stretch", hide_index=True)

pred = tsv("site_predictions")
if pred is not None and {"observed_noise", "pred_baseline", "pred_lightgbm"} <= set(pred.columns):
    long = pred.melt(id_vars=[c for c in pred.columns if c not in ("pred_baseline", "pred_lightgbm")],
                     value_vars=["pred_baseline", "pred_lightgbm"], var_name="model", value_name="predicted")
    long["model"] = long["model"].map({"pred_baseline": "length only", "pred_lightgbm": "length + context"})
    fig = px.scatter(long, x="predicted", y="observed_noise", facet_col="model", color="model",
                     color_discrete_map={"length only": "#94a3b8", "length + context": ui.TEAL},
                     log_x=True, log_y=True, opacity=0.7,
                     hover_data=[c for c in ("hp_id", "gene") if c in long.columns],
                     labels={"observed_noise": "observed noise", "predicted": "predicted noise"})
    lo = float(np.nanmin(long[["predicted", "observed_noise"]].clip(lower=1e-5).to_numpy()))
    hi = float(np.nanmax(long[["predicted", "observed_noise"]].to_numpy()))
    for i in (1, 2):
        fig.add_shape(type="line", x0=lo, y0=lo, x1=hi, y1=hi, row=1, col=i,
                      line=dict(color=ui.MUTED, dash="dot", width=1))
    fig.update_traces(marker=dict(size=6, line=dict(width=0)))
    fig.update_xaxes(dtick=1, tickformat=".1%")
    fig.update_yaxes(dtick=1, tickformat=".1%")
    fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
    fig.update_layout(showlegend=False)
    ui.section("Observed vs predicted noise", "Points on the dotted line are predicted perfectly.")
    st.plotly_chart(ui.style(fig, 420), width="stretch")
elif (ml / "observed_vs_predicted.png").exists():
    ui.section("Observed vs predicted noise")
    st.image(str(ml / "observed_vs_predicted.png"))

c1, c2 = st.columns(2)
ctx = tsv("context_effects")
with c1:
    ui.section("Context effects")
    if ctx is not None and "median_excess" in ctx.columns:
        label = ctx.columns[0]
        d = ctx.sort_values("median_excess").assign(excess=lambda t: t["median_excess"] - 1)
        fig = px.bar(d, x="excess", y=label, orientation="h", color="median_excess",
                     hover_data={"excess": False, "median_excess": ":.2f", "n_sites": True},
                     color_continuous_scale=["#00875a", "#f1f5f3", "#d97706"], color_continuous_midpoint=1.0,
                     labels={"excess": "noise vs same-length runs", "median_excess": "excess", label: ""})
        fig.update_traces(base=1)
        fig.add_vline(x=1, line=dict(color=ui.MUTED, dash="dot"))
        fig.update_layout(coloraxis_showscale=False)
        fig.update_xaxes(tickformat=".2f")
        st.plotly_chart(ui.style(fig, 380), width="stretch")
    if ctx is not None:
        st.dataframe(ctx, width="stretch", hide_index=True)
    st.caption("median_excess: observed / length-expected noise for sites with this context "
               "(1.10 = 10% noisier than other runs of the same length).")
imp = tsv("feature_importance")
with c2:
    ui.section("Feature importance")
    if imp is not None and imp.shape[1] >= 2:
        feat, val = imp.columns[0], imp.select_dtypes("number").columns[0]
        d = imp.sort_values(val).tail(15)
        fig = px.bar(d, x=val, y=feat, orientation="h", color=val,
                     color_continuous_scale=ui.NOISE_SCALE[1:5], labels={feat: ""})
        fig.update_layout(coloraxis_showscale=False)
        st.plotly_chart(ui.style(fig, 380), width="stretch")
        st.dataframe(imp, width="stretch", hide_index=True)

for png, title in [("noise_by_length.png", "Noise by run length"),
                   ("shap_summary.png", "SHAP: how each feature moves the prediction")]:
    if (ml / png).exists():
        ui.section(title)
        st.image(str(ml / png))

ui.section("Score a new panel")
st.code("make ml-predict BED=new_panel.bed", language="bash")
