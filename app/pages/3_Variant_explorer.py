import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import plotly.express as px  # noqa: E402
import streamlit as st  # noqa: E402

from common import load  # noqa: E402

st.header("Variant explorer")
counts = load("per_sample_counts")
if counts is not None and not counts.empty:
    c1, c2 = st.columns(2)
    hp_id = c1.selectbox("Homopolymer", sorted(counts["hp_id"].unique()))
    site = counts[counts["hp_id"] == hp_id]
    samples = c2.multiselect("Samples", sorted(site["sample"].unique()))
    if samples:
        site = site[site["sample"].isin(samples)]
    st.plotly_chart(
        px.bar(site, x="delta", y="fraction", color="sample", barmode="group",
               labels={"delta": "observed - reference length", "fraction": "share of reads"}),
        width="stretch",
    )
    st.dataframe(site, width="stretch", hide_index=True)
    # TODO (optional): BAM upload -> run counting.count_sample on the fly for one new sample
