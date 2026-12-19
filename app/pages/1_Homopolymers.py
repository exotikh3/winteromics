import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import streamlit as st  # noqa: E402

from common import load  # noqa: E402

st.header("Homopolymers in the panel")
df = load("homopolymers")
if df is not None:
    c1, c2, c3 = st.columns(3)
    min_len = c1.slider("Minimum length", 4, int(max(df["length"].max(), 4)), 4)
    bases = c2.multiselect("Base", ["A", "C", "G", "T"], default=["A", "C", "G", "T"])
    genes = c3.multiselect("Gene", sorted(df["gene"].dropna().unique()))
    view = df[(df["length"] >= min_len) & df["base"].isin(bases)]
    if genes:
        view = view[view["gene"].isin(genes)]
    st.caption(f"{len(view)} of {len(df)} runs")
    st.dataframe(view, width="stretch", hide_index=True)
    st.bar_chart(view.groupby(["length"]).size(), x_label="run length", y_label="count")
