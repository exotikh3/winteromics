"""ML bonus CLI.

    python -m winteromics.ml train                       # results/ -> results/ml/
    python -m winteromics.ml predict --seq ACGTTTTTTTGCA  # score runs in a sequence
    python -m winteromics.ml predict --fasta my.fa        # every record of a FASTA
    python -m winteromics.ml predict --bed new_panel.bed --ref data/reference/hg19.fasta

`predict` prints a TSV (or writes --out): one row per homopolymer >= 4 bp with its predicted
noise (median share of reads with a wrong run length) and a low/medium/high risk tier.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from winteromics.ml import features as feat
from winteromics.ml import model, report, target

DEFAULT_MODEL = Path("results/ml")


def cmd_train(a: argparse.Namespace) -> None:
    from winteromics.io import read_panel_bed
    res_dir = Path(a.results)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    hps = pd.read_parquet(res_dir / "homopolymers.parquet")
    counts = pd.read_parquet(res_dir / "per_sample_counts.parquet")
    noise = target.site_noise(counts, min_depth=a.min_depth, min_samples=a.min_samples)
    panel = read_panel_bed(Path(a.panel))
    hps = feat.add_amplicon_position(hps, panel, feat.amplicon_gc(panel, a.ref))
    table = hps.merge(noise, on="hp_id")
    # sites where most samples carry a germline length are polymorphisms, not noise
    poly = table["germline_share"] > 0.5
    table[poly].to_csv(out / "polymorphic_sites.tsv", sep="\t", index=False)
    table = table[~poly].reset_index(drop=True)

    rows, results = [], {}
    for tgt in ("noise", "noise_blood", "noise_tumor"):
        r = model.train_and_evaluate(table, target=tgt, n_splits=a.folds, seed=a.seed)
        results[tgt] = r
        for name, m in r.metrics.iterrows():
            rows.append({"target": tgt, "model": name, "n_sites": len(r.oof), **m.to_dict()})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out / "cv_metrics.tsv", sep="\t", index=False, float_format="%.3f")
    main = results["noise"]
    model.save(main, out)
    oof = main.oof.merge(table[["hp_id", "gene", "left_context", "right_context",
                                "dist_amp_edge", "n_samples", "n_germline"]], on="hp_id")
    oof.to_csv(out / "site_predictions.tsv", sep="\t", index=False, float_format="%.5f")
    report.write_all(main, table, out)
    print(metrics.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"train: {len(table)} sites ({int(poly.sum())} polymorphic left out) -> {out}")


MIN_AMPLICON = 60  # shorter BED regions are hotspot points, not amplicons: no position features


def _runs_from_bed(bed: Path, ref: Path, min_len: int, pad: int = 50) -> pd.DataFrame:
    """Runs overlapping each BED region, extended to their full reference length.

    Regions of at least MIN_AMPLICON bp are treated as amplicons (distance to their ends and
    their GC feed the model); shorter ones (point hotspots) leave those features unknown.
    """
    import pysam
    from winteromics.io import read_panel_bed
    fasta = pysam.FastaFile(str(ref))
    rows = []
    for r in read_panel_bed(bed).itertuples(index=False):
        start, end = int(r.start), int(r.end)
        clen = fasta.get_reference_length(r.chrom)
        lo, hi = max(0, start - pad - feat.CONTEXT), min(clen, end + pad + feat.CONTEXT)
        window = fasta.fetch(r.chrom, lo, hi).upper()
        is_amp = end - start >= MIN_AMPLICON
        nan = float("nan")
        region_gc = feat._gc(fasta.fetch(r.chrom, start, end).upper()) if is_amp else nan
        for run in feat.scan_sequence(window, min_len).itertuples(index=False):
            s, e = lo + run.start, lo + run.end
            if e <= start or s >= end:
                continue
            rows.append({"chrom": r.chrom, "start": s, "end": e, "base": run.base,
                         "length": run.length, "region": r.amplicon,
                         "left_context": fasta.fetch(r.chrom, max(0, s - feat.CONTEXT), s).upper(),
                         "right_context": fasta.fetch(r.chrom, e, min(clen, e + feat.CONTEXT)).upper(),
                         "dist_amp_edge": max(0, min(s - start, end - e)) if is_amp else nan,
                         "amp_len": end - start if is_amp else nan, "amp_gc": region_gc})
    df = pd.DataFrame(rows)
    return df.drop_duplicates(["chrom", "start", "end"]) if not df.empty else df


def _runs_from_fasta(path: Path, min_len: int) -> pd.DataFrame:
    frames, name, chunks = [], None, []

    def flush():
        if name is not None:
            runs = feat.scan_sequence("".join(chunks), min_len)
            runs.insert(0, "record", name)
            frames.append(runs)

    for line in Path(path).read_text().splitlines():
        if line.startswith(">"):
            flush()
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    flush()
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def cmd_predict(a: argparse.Namespace) -> None:
    m = model.load(Path(a.model))
    if a.seq:
        runs = feat.scan_sequence(a.seq, a.min_len).assign(amp_gc=feat._gc(a.seq.upper()))
    elif a.fasta:
        runs = _runs_from_fasta(Path(a.fasta), a.min_len)
    else:
        if not a.ref:
            raise SystemExit("predict --bed needs --ref")
        runs = _runs_from_bed(Path(a.bed), Path(a.ref), a.min_len)
    scored = model.score_runs(m, runs)
    if not scored.empty:
        scored = scored.sort_values("predicted_noise", ascending=False)
    if a.out:
        scored.to_csv(a.out, sep="\t", index=False, float_format="%.5f")
        print(f"predict: {len(scored)} runs -> {a.out}", file=sys.stderr)
    else:
        scored.to_csv(sys.stdout, sep="\t", index=False, float_format="%.5f")


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(prog="python -m winteromics.ml", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("train", help="fit the noise model on results/ and write results/ml/")
    t.add_argument("--results", default="results")
    t.add_argument("--panel", default="data/panel/OncoPanel_Hotspot_210_Designed.bed")
    t.add_argument("--ref", default="data/reference/hg19.fasta")
    t.add_argument("--out", default=str(DEFAULT_MODEL))
    t.add_argument("--min-depth", type=int, default=100)
    t.add_argument("--min-samples", type=int, default=5)
    t.add_argument("--folds", type=int, default=5)
    t.add_argument("--seed", type=int, default=0)
    t.set_defaults(func=cmd_train)
    q = sub.add_parser("predict", help="score homopolymers in a sequence, FASTA or BED")
    src = q.add_mutually_exclusive_group(required=True)
    src.add_argument("--seq")
    src.add_argument("--fasta")
    src.add_argument("--bed")
    q.add_argument("--ref", help="reference FASTA (with .fai) for --bed")
    q.add_argument("--model", default=str(DEFAULT_MODEL))
    q.add_argument("--min-len", type=int, default=4)
    q.add_argument("--out")
    q.set_defaults(func=cmd_predict)
    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
