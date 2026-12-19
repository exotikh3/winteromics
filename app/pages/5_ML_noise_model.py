import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd  # noqa: E402
import streamlit as st  # noqa: E402

from common import RESULTS_DIR  # noqa: E402

st.header("ML bonus: which sequence context makes homopolymer noise worse")
ml = RESULTS_DIR / "ml"
if not (ml / "cv_metrics.tsv").exists():
    st.info(f"`{ml}` not found. Train the model first: `make ml`.")
    st.stop()


def tsv(name: str) -> pd.DataFrame:
    return pd.read_csv(ml / f"{name}.tsv", sep="\t")


st.subheader("Does context help beyond run length? (cross-validated, grouped by amplicon)")
st.dataframe(tsv("cv_metrics"), width="stretch", hide_index=True)
st.caption("baseline_length = noise predicted from run length only; lightgbm = length + context. "
           "spearman: how well sites are ranked by noise.")

c1, c2 = st.columns(2)
with c1:
    st.subheader("Context effects")
    st.dataframe(tsv("context_effects"), width="stretch", hide_index=True)
    st.caption("median_excess: observed / length-expected noise for sites with this context "
               "(1.10 = 10% noisier than other runs of the same length).")
with c2:
    st.subheader("Feature importance")
    st.dataframe(tsv("feature_importance"), width="stretch", hide_index=True)

for png, title in [("noise_by_length.png", "Noise by run length"),
                   ("observed_vs_predicted.png", "Observed vs predicted noise"),
                   ("shap_summary.png", "SHAP: how each feature moves the prediction")]:
    if (ml / png).exists():
        st.subheader(title)
        st.image(str(ml / png))

st.subheader("Score a new panel")
st.code("make ml-predict BED=new_panel.bed", language="bash")
