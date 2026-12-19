"""Final deliverable: the homopolymers as a hotspot BED, in the organisers' example format.

Format (see data/panel/Homopolymer_Hotspots_Example.bed): a `bedDetail` track line, then for
every homopolymer one line per alternative run length:

    chrom  start  end  id  REF=<run>;OBS=<observed run>;ANCHOR=<base before the run>  name

Coordinates are 0-based, half-open and cover the whole run, like the example. The
alternatives are the ones the example lists for BRAF TTT: the full deletion (OBS empty),
-2, -1, +1 and +2 bases.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

TRACK_HEADER = ('track name="Homopolymer_Hotspots" '
                'description="Homopolymers >=4bp in OncoPanel_Hotspot_210" type=bedDetail')
DELTAS = (-2, -1, 1, 2)


def observed_lengths(ref_len: int) -> list[int]:
    """Full deletion first, then ref-2 .. ref+2 without the reference length itself."""
    lengths = [0] + [ref_len + d for d in DELTAS]
    return sorted({n for n in lengths if n >= 0})


def hotspot_rows(homopolymers: pd.DataFrame) -> list[str]:
    lines = []
    for hp in homopolymers.itertuples(index=False):
        ref = hp.base * int(hp.length)
        anchor = str(hp.left_context)[-1:] or "N"
        name = f"{hp.gene}_{hp.amplicon}"
        for n in observed_lengths(int(hp.length)):
            info = f"REF={ref};OBS={hp.base * n};ANCHOR={anchor}"
            lines.append(f"{hp.chrom}\t{int(hp.start)}\t{int(hp.end)}\t{hp.hp_id}\t{info}\t{name}")
    return lines


def write_hotspot_bed(homopolymers: pd.DataFrame, out: Path) -> Path:
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join([TRACK_HEADER, *hotspot_rows(homopolymers)]) + "\n")
    return out
