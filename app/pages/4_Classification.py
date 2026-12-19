import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import streamlit as st  # noqa: E402

from common import load  # noqa: E402

st.header("Variant classification")
df = load("variants_classified")
if df is not None:
    classes = st.multiselect("Class", sorted(df["classification"].unique()),
                             default=sorted(df["classification"].unique()))
    view = df[df["classification"].isin(classes)]
    st.bar_chart(view["classification"].value_counts())
    st.dataframe(view, width="stretch", hide_index=True)
    st.download_button("Download CSV", view.to_csv(index=False), "variants_classified.csv")
