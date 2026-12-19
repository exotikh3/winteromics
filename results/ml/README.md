# ML bonus: which sequence context makes homopolymer noise worse

`make ml` trains it, `make ml-predict BED=new_panel.bed` scores a new design.
Code: [`winteromics/ml/`](../../winteromics/ml), tests: [`tests/test_ml.py`](../../tests/test_ml.py).

## What is predicted

For each homopolymer site and sample we take the **indel fraction**: the share of reads whose
run length differs from the reference. A sample is left out for a site when one wrong length
carries a germline-like share of reads (at least 30 % and at least twice all other wrong lengths
together), so real het/hom variants do not count as noise. Long runs that smear reads over
several lengths are kept: that is noise. The site's **noise level** is the median over the
remaining samples (also per cohort: blood, tumor). Two sites where most samples carry a germline
length are polymorphisms, not noise, and are left out (`polymorphic_sites.tsv` is written locally).

390 sites, 67 samples (38 tumor, 29 blood), depth >= 100, at least 5 usable samples per site.

## Model

* **Baseline:** median log-noise per run length. Length alone explains most of the noise.
* **Model:** the baseline plus a small LightGBM (L1 loss, 4 leaves, 200 trees) trained on what
  the baseline misses. Features (`winteromics/ml/features.py`): run length and base, the 10 bp
  flanks on each side (GC share, a second run nearby, how many copies of the run base, whether
  the run is interrupted like `AAAAGA`), Ion Torrent flow gaps (how many TACG flows separate the
  neighbours from the run base), amplicon GC and the distance to the nearer amplicon end.
* **Validation:** 5-fold cross-validation **grouped by amplicon**, so runs from the same PCR
  product never sit on both sides of a split. All numbers below are out-of-fold.

| target | model | Spearman | R² (log) | MAE (log10) | Spearman within the same length |
|---|---|---|---|---|---|
| all samples | length only | 0.52 | 0.57 | 0.161 | 0 |
| all samples | LightGBM | **0.59** | 0.56 | 0.163 | 0.10 |
| blood | length only | 0.40 | 0.41 | 0.190 | 0 |
| blood | LightGBM | **0.61** | **0.46** | 0.187 | **0.28** |
| tumor | length only | 0.53 | 0.57 | 0.166 | 0 |
| tumor | LightGBM | **0.57** | 0.55 | 0.171 | 0.04 |

In plain words: **run length is the main driver** (each extra base multiplies noise by about 2 to 2.5x for 4 to 6 bp runs, see
`noise_by_length.png`). The context adds a **modest, real gain in ranking** which sites are worse,
clearest in blood, where tumor-specific events do not blur the signal. It does not improve the
absolute error much: with ~400 sites the context effects are small next to length.

## What the context tells a panel designer

From `shap_summary.png` and `context_effects.tsv` (noise relative to a typical run of the same
length):

1. **Near an amplicon end it is noisier.** Runs within 20 bp of an amplicon end are about 6 %
   noisier than same-length runs, those more than 40 bp inside are slightly cleaner. Keep long
   runs out of the primer zone where you can.
2. **GC-rich surroundings are noisier.** Flanks with at least 60 % GC give about +10 %; a few
   high-GC amplicons are the strongest single effect in the SHAP plot.
3. **C runs are noisier than G runs** of the same length (strand and flow effects of the
   chemistry), A and T runs are about neutral once length is known.
4. **Tandem dinucleotide repeats next to the run** (`ACACAC`) add about +9 %.
5. Surprisingly, a run whose flanks already contain the same base, or another short run, is
   *slightly cleaner* than an isolated run of the same length. Treat this as a hint, not a rule:
   it is a small effect on a small set.

## Files

| file | what |
|---|---|
| `cv_metrics.tsv` | the table above |
| `observed_vs_predicted.png` | out-of-fold predictions, baseline vs model |
| `noise_by_length.png` | noise by run length, A/T vs G/C runs |
| `shap_summary.png`, `shap_importance.png`, `feature_importance.tsv` | what the model uses (SHAP on the residual model, so length shows little there: the baseline already holds it) |
| `context_effects.tsv` | simple context rules and their excess noise |
| `noise_model.txt`, `noise_model.json` | the trained model, used by `predict` |
| `site_predictions.tsv` | per-site observed vs predicted noise (local only, not committed) |

## Scoring new sequences

```bash
python -m winteromics.ml predict --seq ACCTGAAAAAAAAGCTTGGGGCAT
python -m winteromics.ml predict --fasta my_amplicons.fa
python -m winteromics.ml predict --bed new_panel.bed --ref data/reference/hg19.fasta --out risk.tsv
```

Each homopolymer of at least 4 bp gets a `predicted_noise` (expected median share of reads with
a wrong length) and a `risk` tier: `high` is the top 20 % of the training panel (>= 4.3 %),
`low` is below the median (< 1.8 %). BED regions of at least 60 bp are treated as amplicons, so
their GC and the distance to their ends are used; shorter regions (point hotspots) and raw
sequences leave those features unknown.

Limits: one panel, one chemistry (Ion AmpliSeq), 390 sites. The model ranks well within this
panel's design style; check it on a second run before trusting it on a different chemistry.
