"""Streamlit entry point: `make app` (or `streamlit run app/Home.py`)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import streamlit as st  # noqa: E402

from common import RESULTS_DIR  # noqa: E402

st.set_page_config(page_title="Winter Omics: homopolymer QC", layout="wide")
st.title("Signal or noise? Homopolymer artifacts in the cancer panel")
st.markdown(
    f"""
Read-only viewer for pipeline outputs in `{RESULTS_DIR}/`. Use the sidebar:

1. **Homopolymers**: every run of 4+ identical bases in the panel, longest first (warm-up).
2. **Instability**: which homopolymers the sequencer reads least consistently across samples.
3. **Variant explorer**: read-length histogram for one sample at one homopolymer.
4. **Classification**: each variant labelled noise / germline / somatic, with the reason.
"""
)
