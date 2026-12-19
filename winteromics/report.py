"""Figures for the interpretation (written next to the Parquet results)."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from winteromics.stats import site_table


def plot_error_vs_length(counts: pd.DataFrame, homopolymers: pd.DataFrame, out_dir: Path,
                         min_depth: int = 100) -> Path:
    """Box plot of the per-sample indel fraction by reference run length, tumour vs blood."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sites = site_table(counts)
    sites = sites[sites["depth"] >= min_depth].merge(
        homopolymers[["hp_id", "length"]], on="hp_id")
    lengths = sorted(sites["length"].unique())
    cohorts = sorted(sites["cohort"].unique(), reverse=True)  # tumor first
    fig, ax = plt.subplots(figsize=(9, 5))
    width = 0.8 / max(len(cohorts), 1)
    for i, cohort in enumerate(cohorts):
        data = [sites[(sites["cohort"] == cohort) & (sites["length"] == n)]["indel_fraction"]
                for n in lengths]
        pos = [k + (i - (len(cohorts) - 1) / 2) * width for k in range(len(lengths))]
        bp = ax.boxplot(data, positions=pos, widths=width * 0.9, patch_artist=True,
                        showfliers=False)
        for box in bp["boxes"]:
            box.set_facecolor(["#4C72B0", "#DD8452"][i % 2])
        ax.plot([], [], color=["#4C72B0", "#DD8452"][i % 2], lw=8, label=cohort)
    ax.set_xticks(range(len(lengths)), [str(n) for n in lengths])
    ax.set_xlabel("reference homopolymer length (bp)")
    ax.set_ylabel("share of reads with a different length")
    ax.set_title("Homopolymer error vs run length (one point per sample and site)")
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / "error_vs_length.png"
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return out
