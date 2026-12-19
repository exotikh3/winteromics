"""Stage 3 (main problem, part 1): per sample, count observed run lengths at each homopolymer.

For each read spanning a homopolymer (plus `flank` bases each side) we reconstruct how many
copies of the base the read actually has there. Reference length -> "matches", +1/-1 -> the
1-base insertion/deletion typical for homopolymer errors, etc.
"""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import repeat
from pathlib import Path

import pandas as pd

from winteromics import schemas
from winteromics.config import Thresholds


def observed_run_length(read, hp_start: int, hp_end: int, base: str, flank: int) -> int | None:
    """Return the homopolymer length carried by this read, or None if it can't be measured.

    The read must be aligned over the whole run plus `flank` bases on each side, and the two
    reference bases right next to the run (hp_start - 1 and hp_end) must be aligned to read
    bases (not deleted). Everything the read has between those two anchors, including
    insertions wherever the aligner placed them, is the read's version of the run. It counts
    only if it is made of `base` alone; a substitution inside the run returns None.

    Base qualities are not filtered: Ion Torrent gives low qualities exactly at homopolymers,
    so a quality filter would throw away the very reads we want to measure.
    """
    if read.reference_start > hp_start - flank or read.reference_end < hp_end + flank:
        return None
    left = right = None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == hp_start - 1:
            left = qpos
        elif rpos == hp_end:
            right = qpos
            break
    if left is None or right is None:
        return None
    segment = read.query_sequence[left + 1:right].upper()
    if any(b != base for b in segment):
        return None
    return len(segment)


def sample_info(bam: Path, header: dict) -> tuple[str, str]:
    """(sample, cohort) from the BAM read group (SM, LB), else file stem and parent folder."""
    rg = (header.get("RG") or [{}])[0]
    return rg.get("SM", bam.stem), rg.get("LB", bam.parent.name)


def count_sample(bam: Path, homopolymers: pd.DataFrame, thresholds: Thresholds) -> pd.DataFrame:
    """Return per_sample_counts rows for one BAM: a run-length histogram per homopolymer."""
    import pysam

    rows = []
    with pysam.AlignmentFile(str(bam)) as aln:
        sample, cohort = sample_info(bam, aln.header.to_dict())
        for hp in homopolymers.itertuples(index=False):
            lengths: Counter[int] = Counter()
            for r in aln.fetch(hp.chrom, hp.start, hp.end):
                if (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate
                        or r.mapping_quality < thresholds.min_mapq):
                    continue
                n = observed_run_length(r, hp.start, hp.end, hp.base, thresholds.flank)
                if n is not None:
                    lengths[n] += 1
            depth = sum(lengths.values())
            for n, reads in sorted(lengths.items()):
                rows.append({"sample": sample, "cohort": cohort, "hp_id": hp.hp_id,
                             "observed_length": n, "delta": n - int(hp.length),
                             "reads": reads, "depth": depth, "fraction": reads / depth})
    if not rows:
        return schemas.empty(schemas.PER_SAMPLE_COUNTS)
    return pd.DataFrame(rows, columns=schemas.COLUMNS[schemas.PER_SAMPLE_COUNTS])


def count_all(bams: list[Path], homopolymers: pd.DataFrame, thresholds: Thresholds,
              threads: int = 1) -> pd.DataFrame:
    """count_sample over many BAMs, one process per BAM."""
    if threads > 1 and len(bams) > 1:
        with ProcessPoolExecutor(max_workers=threads) as pool:
            frames = list(pool.map(count_sample, bams, repeat(homopolymers), repeat(thresholds)))
    else:
        frames = [count_sample(bam, homopolymers, thresholds) for bam in bams]
    frames = [f for f in frames if not f.empty]
    if not frames:
        return schemas.empty(schemas.PER_SAMPLE_COUNTS)
    return pd.concat(frames, ignore_index=True)
