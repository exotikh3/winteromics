import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

from common import load  # noqa: E402

st.header("Least stable homopolymers across the cohort")
stats = load("region_stats")
counts = load("per_sample_counts")
if stats is not None:
    c1, c2 = st.columns(2)
    cohort = c1.selectbox("Cohort", sorted(stats["cohort"].unique()))
    top_n = c2.slider("Show top N", 10, 200, 30)
    top = stats[stats["cohort"] == cohort].sort_values("rank").head(top_n)
    plot = Path(__file__).resolve().parents[2] / "results" / "plots" / "error_vs_length.png"
    st.dataframe(top, width="stretch", hide_index=True)
    if plot.exists():
        st.image(str(plot))
    if counts is not None:
        counts = counts[counts["cohort"] == cohort] if cohort != "all" else counts
        # Heatmap: rows = homopolymer, cols = sample, value = share of non-reference reads
        ref = counts[counts["delta"] == 0].set_index(["hp_id", "sample"])["fraction"]
        mat = (1 - ref).unstack("sample").reindex(top["hp_id"])
        st.plotly_chart(
            px.imshow(mat, aspect="auto", color_continuous_scale="Reds",
                      labels={"color": "indel fraction"}),
            width="stretch",
        )
