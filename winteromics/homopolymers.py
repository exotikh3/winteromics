"""Stage 1 (warm-up): find homopolymer runs (>= 4 identical bases) inside the panel.

Fully implemented: a single pass over each amplicon's reference sequence.
"""
from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from winteromics import schemas
from winteromics.io import annotate_genes, read_hotspot_genes, read_panel_bed

CONTEXT = 10  # flanking bases stored on each side for later sequence-context analysis


@dataclass(frozen=True)
class Run:
    start: int  # 0-based offset within the scanned sequence
    end: int    # exclusive
    base: str

    @property
    def length(self) -> int:
        return self.end - self.start


def find_runs(seq: str, min_len: int = 4) -> Iterator[Run]:
    """Yield maximal runs of one base with length >= min_len. 'N' runs are skipped.

    >>> [(r.start, r.base, r.length) for r in find_runs("ACAAAAGT", 4)]
    [(2, 'A', 4)]
    """
    seq = seq.upper()
    i, n = 0, len(seq)
    while i < n:
        j = i + 1
        while j < n and seq[j] == seq[i]:
            j += 1
        if j - i >= min_len and seq[i] in "ACGT":
            yield Run(i, j, seq[i])
        i = j


def scan_panel(panel_bed: Path, reference: Path, min_len: int = 4,
               hotspots_bed: Path | None = None) -> pd.DataFrame:
    """Return the homopolymers table (see schemas.HOMOPOLYMERS), longest first.

    Runs that straddle an amplicon edge are extended to their full reference length
    (we fetch a little padding), so a run is never reported shorter than it really is.
    Overlapping amplicons can contain the same run; duplicates are dropped by hp_id.
    If `hotspots_bed` is given, gene names come from the hotspots inside each amplicon.
    """
    import pysam  # imported lazily so the pure-Python parts work without it

    panel = read_panel_bed(panel_bed)
    if hotspots_bed is not None and Path(hotspots_bed).exists():
        panel = annotate_genes(panel, read_hotspot_genes(hotspots_bed))
    fasta = pysam.FastaFile(str(reference))
    rows = []
    for region in panel.itertuples(index=False):
        chrom_len = fasta.get_reference_length(region.chrom)
        pad = 50
        lo = max(0, int(region.start) - pad)
        hi = min(chrom_len, int(region.end) + pad)
        seq = fasta.fetch(region.chrom, lo, hi)
        for run in find_runs(seq, min_len):
            start, end = lo + run.start, lo + run.end
            if end <= region.start or start >= region.end:
                continue  # run lies entirely in the padding
            rows.append({
                "hp_id": f"{region.chrom}:{start}-{end}:{run.base}",
                "chrom": region.chrom,
                "start": start,
                "end": end,
                "base": run.base,
                "length": run.length,
                "amplicon": region.amplicon,
                "gene": region.gene,
                "left_context": fasta.fetch(region.chrom, max(0, start - CONTEXT), start).upper(),
                "right_context": fasta.fetch(region.chrom, end, min(chrom_len, end + CONTEXT)).upper(),
            })

    df = pd.DataFrame(rows, columns=schemas.COLUMNS[schemas.HOMOPOLYMERS])
    df = df.drop_duplicates("hp_id")
    return df.sort_values(["length", "chrom", "start"], ascending=[False, True, True]).reset_index(drop=True)
