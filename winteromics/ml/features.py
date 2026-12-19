"""Sequence-context features of one homopolymer run.

Everything is computed from the run itself and up to 10 reference bases on each side, so the
same code scores runs in any new sequence. Position inside an amplicon is optional (NaN when
the caller does not know it); LightGBM handles missing values natively.
"""
from __future__ import annotations

import math
from collections import Counter

import pandas as pd

from winteromics.homopolymers import find_runs

BASES = "ACGT"
CONTEXT = 10
# Ion Torrent (AmpliSeq) reads homopolymers as signal strength in a cyclic nucleotide flow;
# how many flows separate a neighbour from the run base changes how the run is called
FLOW_ORDER = "TACG"


def _flow_gap(a: str, b: str) -> float:
    """Flows from base a to the next flow of base b in the TACG cycle (1..3), NaN if unknown."""
    if a not in FLOW_ORDER or b not in FLOW_ORDER or a == b:
        return float("nan")
    return float((FLOW_ORDER.index(b) - FLOW_ORDER.index(a)) % 4)


def _gc(s: str) -> float:
    s = [b for b in s if b in BASES]
    return sum(b in "GC" for b in s) / len(s) if s else float("nan")


def _longest_run(s: str) -> int:
    best = cur = 0
    prev = ""
    for b in s:
        cur = cur + 1 if b == prev else 1
        prev = b
        best = max(best, cur)
    return best


def _entropy(s: str) -> float:
    s = [b for b in s if b in BASES]
    if not s:
        return float("nan")
    n = len(s)
    return -sum(c / n * math.log2(c / n) for c in Counter(s).values())


def _tandem_dinuc(s: str) -> int:
    """Most consecutive copies of any 2-base unit (e.g. ACACAC -> 3) with two different bases."""
    best = 0
    for off in range(len(s) - 1):
        unit = s[off:off + 2]
        if unit[0] == unit[1]:
            continue
        k = 0
        while s[off + 2 * k: off + 2 * k + 2] == unit:
            k += 1
        best = max(best, k)
    return best


def run_features(left: str, base: str, length: int, right: str,
                 dist_amp_edge: float = float("nan"), amp_len: float = float("nan"),
                 amp_gc: float = float("nan")) -> dict:
    """Feature dict for a run of `length` x `base` between `left` and `right` flanks.

    `left` ends right before the run, `right` starts right after it (up to 10 bases each).
    """
    left, right, base = left.upper()[-CONTEXT:], right.upper()[:CONTEXT], base.upper()
    l5, r5 = left[-5:], right[:5]
    f: dict = {
        "length": length,
        "base_is_gc": int(base in "GC"),
        "base_A": int(base == "A"), "base_C": int(base == "C"),
        "base_G": int(base == "G"), "base_T": int(base == "T"),
    }
    l1 = left[-1:] or "N"
    r1 = right[:1] or "N"
    for b in BASES:
        f[f"left1_{b}"] = int(l1 == b)
        f[f"right1_{b}"] = int(r1 == b)
    # the base right after the neighbour repeats the run base: AAAAGA / AGAAAA ("interrupted" run)
    f["left2_same"] = int(len(left) >= 2 and left[-2] == base)
    f["right2_same"] = int(len(right) >= 2 and right[1] == base)
    f["same_base_flank5"] = l5.count(base) + r5.count(base)
    f["gc_flank5"] = _gc(l5 + r5)
    f["gc_flank10"] = _gc(left + right)
    f["gc_left10"] = _gc(left)
    f["gc_right10"] = _gc(right)
    f["longest_other_run"] = max(_longest_run(left), _longest_run(right))
    f["tandem_dinuc"] = max(_tandem_dinuc(left), _tandem_dinuc(right))
    f["entropy_flank10"] = _entropy(left + right)
    # purine/pyrimidine class of the neighbours vs the run base
    pur = set("AG")
    f["neighbours_same_class"] = int(l1 in BASES and r1 in BASES
                                     and (l1 in pur) == (base in pur) == (r1 in pur))
    f["flow_gap_left"] = _flow_gap(l1, base)
    f["flow_gap_right"] = _flow_gap(base, r1)
    f["amp_gc"] = float(amp_gc)
    f["dist_amp_edge"] = float(dist_amp_edge)
    f["amp_len"] = float(amp_len)
    f["rel_pos_in_amp"] = (float(dist_amp_edge) / float(amp_len)
                           if amp_len == amp_len and dist_amp_edge == dist_amp_edge and amp_len
                           else float("nan"))
    return f


def feature_frame(runs: pd.DataFrame) -> pd.DataFrame:
    """Features for a table with base, length, left_context, right_context
    (and optionally dist_amp_edge, amp_len, amp_gc)."""
    nan = float("nan")
    rows = [run_features(r.left_context, r.base, int(r.length), r.right_context,
                         getattr(r, "dist_amp_edge", nan), getattr(r, "amp_len", nan),
                         getattr(r, "amp_gc", nan))
            for r in runs.itertuples(index=False)]
    return pd.DataFrame(rows, index=runs.index)


def amplicon_gc(panel: pd.DataFrame, reference) -> pd.Series:
    """GC share of each amplicon's reference sequence, indexed by amplicon name."""
    import pysam
    fasta = pysam.FastaFile(str(reference))
    p = panel.drop_duplicates("amplicon")
    return pd.Series([_gc(fasta.fetch(r.chrom, int(r.start), int(r.end)).upper())
                      for r in p.itertuples(index=False)], index=p["amplicon"].to_numpy(), name="amp_gc")


def add_amplicon_position(hps: pd.DataFrame, panel: pd.DataFrame,
                          amp_gc: pd.Series | None = None) -> pd.DataFrame:
    """Add dist_amp_edge (bases from the run to the nearer amplicon end; primers sit there),
    amp_len and optionally amp_gc, using the amplicon named on each homopolymer row."""
    amp = panel.drop_duplicates("amplicon").set_index("amplicon")[["start", "end"]]
    if amp_gc is not None:
        hps = hps.join(amp_gc.rename("amp_gc"), on="amplicon")
    amp = amp.rename(columns={"start": "amp_start", "end": "amp_end"})
    out = hps.join(amp, on="amplicon")
    out["dist_amp_edge"] = (pd.concat([out["start"] - out["amp_start"], out["amp_end"] - out["end"]],
                                      axis=1).min(axis=1).clip(lower=0))
    out["amp_len"] = out["amp_end"] - out["amp_start"]
    return out.drop(columns=["amp_start", "amp_end"])


def scan_sequence(seq: str, min_len: int = 4) -> pd.DataFrame:
    """All runs >= min_len in `seq` with their flanks (columns as in the homopolymers table)."""
    seq = seq.upper()
    rows = [{"start": r.start, "end": r.end, "base": r.base, "length": r.length,
             "left_context": seq[max(0, r.start - CONTEXT):r.start],
             "right_context": seq[r.end:r.end + CONTEXT]}
            for r in find_runs(seq, min_len)]
    return pd.DataFrame(rows, columns=["start", "end", "base", "length",
                                       "left_context", "right_context"])
