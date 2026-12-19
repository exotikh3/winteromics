"""Stage 3 (main problem, part 1): per sample, count observed run lengths at each homopolymer.

For each read spanning a homopolymer (plus `flank` bases each side) we reconstruct how many
copies of the base the read actually has there. Reference length -> "matches", +1/-1 -> the
1-base insertion/deletion typical for homopolymer errors, etc.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from winteromics import schemas
from winteromics.config import Thresholds


def observed_run_length(read, hp_start: int, hp_end: int, base: str, flank: int) -> int | None:
    """Return the homopolymer length carried by this read, or None if it doesn't span the site.

    TODO: implement. Suggested approach with pysam.AlignedSegment:
      - require read.reference_start <= hp_start - flank and read.reference_end >= hp_end + flank
      - walk read.get_aligned_pairs() over [hp_start - flank, hp_end + flank)
      - count read bases equal to `base` contiguous with the run (insertions show up as
        (qpos, None) pairs, deletions as (None, rpos) pairs)
      - skip reads with low base quality inside the window (Thresholds.min_base_qual)
    Watch out: aligners may left-align the indel anywhere in the run, so count over the whole
    window, not only at the first position.
    """
    raise NotImplementedError


def count_sample(bam: Path, homopolymers: pd.DataFrame, thresholds: Thresholds) -> pd.DataFrame:
    """Return per_sample_counts rows for one BAM.

    TODO: implement:
      with pysam.AlignmentFile(bam) as aln:
          for hp in homopolymers.itertuples():
              lengths = Counter(
                  observed_run_length(r, hp.start, hp.end, hp.base, thresholds.flank)
                  for r in aln.fetch(hp.chrom, hp.start, hp.end)
                  if not r.is_unmapped and not r.is_secondary and not r.is_supplementary
                  and r.mapping_quality >= thresholds.min_mapq)
              drop None, then emit one row per observed length with reads/depth/fraction
    """
    raise NotImplementedError


def count_all(bams: list[Path], homopolymers: pd.DataFrame, thresholds: Thresholds) -> pd.DataFrame:
    frames = [count_sample(bam, homopolymers, thresholds) for bam in bams]
    if not frames:
        return schemas.empty(schemas.PER_SAMPLE_COUNTS)
    return pd.concat(frames, ignore_index=True)
