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
    top_n = st.slider("Show top N", 10, 200, 30)
    top = stats.sort_values("rank").head(top_n)
    st.dataframe(top, width="stretch", hide_index=True)
    if counts is not None:
        # Heatmap: rows = homopolymer, cols = sample, value = share of non-reference reads
        ref = counts[counts["delta"] == 0].set_index(["hp_id", "sample"])["fraction"]
        mat = (1 - ref).unstack("sample").reindex(top["hp_id"])
        st.plotly_chart(
            px.imshow(mat, aspect="auto", color_continuous_scale="Reds",
                      labels={"color": "indel fraction"}),
            width="stretch",
        )
