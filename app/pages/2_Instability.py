import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import RESULTS_DIR, load  # noqa: E402

ui.setup_page("Instability")
ui.hero("Least stable homopolymers across the cohort",
        "How often reads disagree with the reference length at each run. "
        "High, consistent noise means the sequencer, not the patient.",
        kicker="Step 02 · cohort statistics")
stats = load("region_stats")
counts = load("per_sample_counts")
if stats is not None:
    with st.container(border=True):
        c1, c2 = st.columns(2)
        cohorts = sorted(stats["cohort"].unique())
        cohort = c1.segmented_control("Cohort", cohorts, default="all" if "all" in cohorts else cohorts[0]) \
            or cohorts[0]
        top_n = c2.slider("Show top N", 10, 200, 30)
    sub = stats[stats["cohort"] == cohort]
    top = sub.sort_values("rank").head(top_n)

    ui.kpis([
        ("Sites", ui.fmt_int(len(sub)), f"with enough depth in {cohort}"),
        ("Median indel fraction", f"{sub['median_indel_fraction'].median():.2%}", "typical site"),
        ("Worst site", f"{sub['instability_score'].max():.1%}",
         str(sub.sort_values('rank')['gene'].iloc[0]) if len(sub) else ""),
        ("Samples", ui.fmt_int(sub["n_samples"].max()) if len(sub) else "–", "per site, at most"),
    ], accents=[ui.COHORT_COLORS.get(cohort, ui.TEAL), ui.INDIGO, "#2563eb", "#d97706"])

    c1, c2 = st.columns(2)
    with c1:
        fig = px.box(sub, x="length", y="median_indel_fraction", color="base",
                     color_discrete_map=ui.BASE_COLORS, category_orders={"base": list("ACGT")},
                     points=False, labels={"length": "run length (bp)",
                                           "median_indel_fraction": "median indel fraction"})
        fig.update_yaxes(tickformat=".0%")
        st.plotly_chart(ui.style(fig, 400, "Noise grows with run length"), width="stretch")
    with c2:
        bars = top.head(20).iloc[::-1]
        fig = px.bar(bars, x="instability_score", y="hp_id", orientation="h", color="base",
                     color_discrete_map=ui.BASE_COLORS, hover_data=["gene", "length", "n_samples"],
                     labels={"instability_score": "instability (median indel fraction)", "hp_id": ""})
        fig.update_xaxes(tickformat=".0%")
        fig.update_layout(showlegend=False)
        st.plotly_chart(ui.style(fig, 400, "Top 20 least stable runs"), width="stretch")

    if counts is not None:
        c = counts[counts["cohort"] == cohort] if cohort != "all" else counts
        # Heatmap: rows = homopolymer, cols = sample, value = share of non-reference reads
        ref = c[c["delta"] == 0].set_index(["hp_id", "sample"])["fraction"]
        mat = (1 - ref).unstack("sample").reindex(top["hp_id"])
        ui.section("Per-sample noise at the top sites",
                   "Each cell: share of reads whose run length differs from the reference. "
                   "A single bright cell in an otherwise calm row is worth a look.")
        fig = px.imshow(mat, aspect="auto", color_continuous_scale=ui.NOISE_SCALE,
                        labels={"color": "indel fraction", "x": "sample", "y": "homopolymer"})
        fig.update_layout(coloraxis_colorbar=dict(tickformat=".0%", thickness=12))
        st.plotly_chart(ui.style(fig, max(380, 16 * len(mat) + 120)), width="stretch")

    plot = RESULTS_DIR / "plots" / "error_vs_length.png"
    if plot.exists():
        ui.section("Error rate vs run length (pipeline report)")
        st.image(str(plot))

    ui.section("Ranked sites")
    st.dataframe(
        top, width="stretch", hide_index=True, height=420,
        column_config={
            "instability_score": st.column_config.ProgressColumn(
                "instability", format="percent", min_value=0.0,
                max_value=float(max(sub["instability_score"].max(), 1e-9))),
            "mean_ref_fraction": st.column_config.NumberColumn(format="percent"),
            "mean_indel_fraction": st.column_config.NumberColumn(format="percent"),
            "median_indel_fraction": st.column_config.NumberColumn(format="percent"),
        },
    )
