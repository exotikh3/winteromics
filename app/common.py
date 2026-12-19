"""Shared helpers for the Streamlit pages: cached, read-only access to results/."""
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import streamlit as st

RESULTS_DIR = Path(os.environ.get("WINTEROMICS_RESULTS", "results"))


@st.cache_data(show_spinner=False)
def _load(path: str, mtime: float) -> pd.DataFrame:  # mtime busts the cache after a re-run
    return pd.read_parquet(path)


def load(name: str) -> pd.DataFrame | None:
    """Load results/<name>.parquet, or show a hint and return None if it isn't there yet."""
    path = RESULTS_DIR / f"{name}.parquet"
    if not path.exists():
        st.info(f"`{path}` not found. Run the pipeline first (see README, `make pipeline`).")
        return None
    return _load(str(path), path.stat().st_mtime)
