"""Population frequency (gnomAD) and known-variant annotation via the Ensembl VEP REST API.

Only the few variants that are not called noise are looked up. hg19 -> the GRCh37 server.
Answers are cached in results/vep_cache.json so a re-run works offline; with no network the
columns simply stay empty.
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

VEP_URL = "https://grch37.rest.ensembl.org/vep/homo_sapiens/region"
BATCH = 200


def vcf_string(chrom: str, start: int, anchor: str, base: str, delta: int) -> str:
    """VEP input for a run-length change, left-anchored on the base before the run.

    `start` is the 0-based start of the run, i.e. the 1-based position of the anchor base.
    """
    c = chrom.removeprefix("chr")
    if delta > 0:
        ref, alt = anchor, anchor + base * delta
    else:
        ref, alt = anchor + base * (-delta), anchor
    return f"{c} {start} . {ref} {alt} . . ."


def _af(freqs: dict, alleles: list[str]) -> float:
    for a in alleles:
        f = freqs.get(a)
        if f:
            for key in ("gnomade", "gnomadg", "af"):
                if key in f:
                    return float(f[key])
    return np.nan


def parse_vep(response: list[dict], keys: dict[str, tuple[str, int, int]]) -> pd.DataFrame:
    """keys: VEP input string -> (base, ref length, delta). Returns one row per input."""
    rows = []
    for v in response:
        inp = v.get("input")
        if inp not in keys:
            continue
        base, length, delta = keys[inp]
        alt_run = base * (length + delta)
        minimal = base * delta if delta > 0 else "-"
        ids, sigs, af = [], set(), np.nan
        for cv in v.get("colocated_variants", []):
            ids.append(cv.get("id", ""))
            sigs.update(cv.get("clin_sig", []) or [])
            if np.isnan(af):
                af = _af(cv.get("frequencies") or {}, [alt_run, minimal])
        rows.append({"vep_input": inp, "population_af": af,
                     "dbsnp_id": ",".join(i for i in ids if i),
                     "clin_sig": ",".join(sorted(sigs)),
                     "consequence": v.get("most_severe_consequence", "")})
    return pd.DataFrame(rows, columns=["vep_input", "population_af", "dbsnp_id", "clin_sig",
                                       "consequence"])


def _post(variants: list[str], timeout: int = 60) -> list[dict]:
    req = urllib.request.Request(
        VEP_URL, data=json.dumps({"variants": variants}).encode(),
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def annotate(calls: pd.DataFrame, homopolymers: pd.DataFrame, cache: Path) -> pd.DataFrame:
    """Add population_af, dbsnp_id, clin_sig, consequence to `calls` (rows to look up)."""
    hp = homopolymers.set_index("hp_id")
    keys = {}
    inputs = []
    for r in calls.itertuples(index=False):
        anchor = str(hp.loc[r.hp_id, "left_context"])[-1:]
        s = vcf_string(r.chrom, int(r.start), anchor, r.base, int(r.delta))
        keys[s] = (r.base, int(r.length), int(r.delta))
        inputs.append(s)
    cached: dict[str, dict] = json.loads(cache.read_text()) if cache.exists() else {}
    todo = sorted(set(inputs) - set(cached))
    try:
        for i in range(0, len(todo), BATCH):
            for v in _post(todo[i:i + BATCH]):
                cached[v.get("input")] = v
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(cached))
    except OSError as e:  # no network: keep what we have
        print(f"popfreq: VEP lookup failed ({e}); population AF left empty")
    ann = parse_vep(list(cached.values()), keys).set_index("vep_input")
    out = calls.copy()
    vep = pd.Series(inputs, index=calls.index)
    for col in ["population_af", "dbsnp_id", "clin_sig", "consequence"]:
        out[col] = vep.map(ann[col]) if col in ann else np.nan
    for col in ["dbsnp_id", "clin_sig", "consequence"]:
        out[col] = out[col].fillna("")
    return out
