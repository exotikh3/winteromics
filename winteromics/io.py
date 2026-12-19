"""Small I/O helpers shared by the pipeline stages."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from winteromics import schemas


def read_panel_bed(path: Path) -> pd.DataFrame:
    """Read the panel BED. Columns 4+ are optional; the 4th is used as amplicon name.

    TODO: once the real panel file arrives, check how the gene is encoded
    (separate column vs. inside the name, e.g. "EGFR_ex19") and fill `gene` properly.
    """
    df = pd.read_csv(path, sep="\t", header=None, comment="#")
    df = df.rename(columns={0: "chrom", 1: "start", 2: "end", 3: "amplicon"})
    if "amplicon" not in df.columns:
        df["amplicon"] = df["chrom"] + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
    if "gene" not in df.columns:
        df["gene"] = df["amplicon"].astype(str).str.split(r"[_.:\-]", regex=True).str[0]
    return df[["chrom", "start", "end", "amplicon", "gene"]]


def write_result(df: pd.DataFrame, name: str, results_dir: Path) -> Path:
    results_dir.mkdir(parents=True, exist_ok=True)
    out = results_dir / f"{name}.parquet"
    schemas.validate(name, df).to_parquet(out, index=False)
    return out


def read_result(name: str, results_dir: Path) -> pd.DataFrame:
    return pd.read_parquet(results_dir / f"{name}.parquet")


def discover_samples(fastq_dir: Path) -> dict[str, tuple[Path, Path | None]]:
    """Map sample name -> (R1, R2 or None) from files like S1_R1.fastq.gz / S1_R2.fastq.gz.

    TODO: adjust the pattern to the real file naming (Illumina adds _S1_L001_R1_001).
    """
    samples: dict[str, tuple[Path, Path | None]] = {}
    for r1 in sorted(fastq_dir.glob("*_R1*.f*q*")):
        name = r1.name.split("_R1")[0]
        r2 = r1.with_name(r1.name.replace("_R1", "_R2"))
        samples[name] = (r1, r2 if r2.exists() else None)
    return samples
