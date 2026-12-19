import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

import ui  # noqa: E402
from common import load  # noqa: E402

ui.setup_page("Homopolymers")
ui.hero("Homopolymers in the panel",
        "Every run of 4 or more identical bases inside the panel's amplicons, longest first.",
        kicker="Step 01 · warm-up")
df = load("homopolymers")
if df is not None:
    with st.container(border=True):
        c1, c2, c3 = st.columns([1, 1, 2])
        min_len = c1.slider("Minimum length", 4, int(max(df["length"].max(), 5)), 4)
        bases = c2.multiselect("Base", ["A", "C", "G", "T"], default=["A", "C", "G", "T"])
        genes = c3.multiselect("Gene", sorted(df["gene"].dropna().unique()), placeholder="All genes")
    view = df[(df["length"] >= min_len) & df["base"].isin(bases)]
    if genes:
        view = view[view["gene"].isin(genes)]
    view = view.sort_values("length", ascending=False)

    at = view["base"].isin(["A", "T"]).mean() if len(view) else 0
    ui.kpis([
        ("Runs shown", ui.fmt_int(len(view)), f"of {ui.fmt_int(len(df))} in the panel"),
        ("Longest run", f"{int(view['length'].max())} bp" if len(view) else "–", "reference length"),
        ("Genes", ui.fmt_int(view["gene"].nunique()), "with at least one run"),
        ("A/T runs", f"{at:.0%}", "A/T runs are the noisiest"),
    ])

    c1, c2 = st.columns([3, 2])
    with c1:
        by_len = view.groupby(["length", "base"]).size().reset_index(name="runs")
        fig = px.bar(by_len, x="length", y="runs", color="base", color_discrete_map=ui.BASE_COLORS,
                     category_orders={"base": list("ACGT")},
                     labels={"length": "run length (bp)", "runs": "runs", "base": "Base"})
        fig.update_xaxes(dtick=1)
        st.plotly_chart(ui.style(fig, 380, "Run length by base"), width="stretch")
    with c2:
        by_gene = view["gene"].value_counts().head(15).sort_values().reset_index()
        by_gene.columns = ["gene", "runs"]
        fig = px.bar(by_gene, x="runs", y="gene", orientation="h", color="runs",
                     color_continuous_scale=ui.NOISE_SCALE[1:5])
        fig.update_layout(coloraxis_showscale=False, yaxis_title=None)
        st.plotly_chart(ui.style(fig, 380, "Genes with most runs"), width="stretch")

    ui.section("All runs", "Coordinates are 0-based, half-open (BED style), hg19.")
    st.dataframe(
        view, width="stretch", hide_index=True, height=420,
        column_config={
            "length": st.column_config.ProgressColumn("length", format="%d bp", min_value=0,
                                                      max_value=int(df["length"].max())),
            "start": st.column_config.NumberColumn(format="%d"),
            "end": st.column_config.NumberColumn(format="%d"),
        },
    )
