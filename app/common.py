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


def peek(name: str) -> pd.DataFrame | None:
    """Load results/<name>.parquet, or None if it isn't there yet (no message)."""
    path = RESULTS_DIR / f"{name}.parquet"
    return _load(str(path), path.stat().st_mtime) if path.exists() else None


def load(name: str) -> pd.DataFrame | None:
    """Load results/<name>.parquet, or show a hint and return None if it isn't there yet."""
    df = peek(name)
    if df is None:
        st.info(f"`{RESULTS_DIR / name}.parquet` not found. Run the pipeline first: `make pipeline`.",
                icon=":material/science:")
    return df
