"""Small I/O helpers shared by the pipeline stages."""
from __future__ import annotations

import io
from pathlib import Path

import pandas as pd

from winteromics import schemas


def _read_bed(path: Path) -> pd.DataFrame:
    """Read a BED file, skipping `track`/`browser` header lines, `#` comments and blank lines."""
    with open(path) as fh:
        lines = [ln for ln in fh
                 if ln.strip() and not ln.startswith(("track", "browser", "#"))]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", header=None, dtype={0: str})


def read_panel_bed(path: Path) -> pd.DataFrame:
    """Read the panel BED (Ion AmpliSeq "Designed" BED: chrom, start, end, amplicon id, ...).

    The AmpliSeq design BED has no gene names; use `annotate_genes` with the hotspot BED
    for that. Without it, `gene` falls back to the prefix of the amplicon name.
    """
    df = _read_bed(path)
    df = df.rename(columns={0: "chrom", 1: "start", 2: "end", 3: "amplicon"})
    if "amplicon" not in df.columns:
        df["amplicon"] = df["chrom"] + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
    if "gene" not in df.columns:
        df["gene"] = df["amplicon"].astype(str).str.split(r"[_.:\-]", regex=True).str[0]
    return df[["chrom", "start", "end", "amplicon", "gene"]].reset_index(drop=True)


def read_hotspots(path: Path) -> pd.DataFrame:
    """Read the CHPv2 hotspot BED: chrom, start, end, name (COSMIC/rs id), info, gene.

    The gene is the middle part of the last column, e.g. `CHP2_BRAF_2` -> BRAF.
    """
    df = _read_bed(path).rename(columns={0: "chrom", 1: "start", 2: "end", 3: "name",
                                         4: "info", 5: "region"})
    df["gene"] = df["region"].astype(str).str.extract(r"^[^_]+_(.+)_[^_]+$")[0]
    return df[["chrom", "start", "end", "name", "info", "gene"]].reset_index(drop=True)


def read_hotspot_genes(path: Path) -> pd.DataFrame:
    df = read_hotspots(path)
    return df[["chrom", "start", "end", "gene"]].dropna().reset_index(drop=True)


def annotate_genes(panel: pd.DataFrame, hotspots: pd.DataFrame) -> pd.DataFrame:
    """Set panel["gene"] to the most common gene among hotspots inside each amplicon (else None)."""
    genes = []
    for r in panel.itertuples(index=False):
        hit = hotspots[(hotspots["chrom"] == r.chrom) & (hotspots["start"] < r.end)
                       & (hotspots["end"] > r.start)]
        genes.append(hit["gene"].mode().iloc[0] if len(hit) else None)
    return panel.assign(gene=pd.Series(genes, index=panel.index, dtype=object))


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
