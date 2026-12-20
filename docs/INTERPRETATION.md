# Interpretation

Data: 67 Ion Torrent samples (38 tumour `B*`, 29 blood `VP_*`) on the 210-amplicon panel,
pre-aligned to hg19. Reproduce everything with `make all THREADS=8` (about 6 minutes).
The tables are in `results/` (`region_stats.csv`, `variants_classified.csv`,
`homopolymer_hotspots.bed`).

## 1. Where the panel is least stable

There are 448 homopolymers of 4 bp or more in the panel. 392 have enough reads (100 or more
spanning the run with 3 bp flanks) in at least one sample; the other 56 are mostly 4-mers
under primers or at amplicon edges.

![error vs length](error_vs_length.png)

The share of reads with the wrong run length rises steeply with length (median per sample
and site):

| run length | 4 | 5 | 6 | 7 | 8 | 14 |
|---|---|---|---|---|---|---|
| tumour | 1.4% | 3.8% | 9.1% | 18% | 33% | 96% |
| blood  | 2.8% | 5.9% | 13% | 21% | 32% | 95% |

* Deletions dominate: on average a run is read one base short twice as often as one base
  long (3.1% vs 1.7% of reads), the known Ion Torrent bias.
* 311 sites have a median error under 5% and can be trusted; 14 have over 20%. The worst:
  ERBB4 A14 (chr2:212578379, read correctly in only 4% of reads), ATM T8 x2, PTEN T8 x2,
  KDR A7, STK11 G7 and SMAD4 A6/T7.
* Some 4-mers are as bad as 8-mers: PDGFRA G4 (chr4:55144123) loses a base in ~40% of reads
  in nearly every sample, and TP53 G4 (chr17:7579409), STK11 G4 and KDR G4 ~20%. These are
  systematic, sequence-context artefacts, not biology (same level everywhere, tight spread).
* Blood is noisier than tumour at short runs (about 2x at 4-5 bp). It was sequenced in a
  separate run, so the noise background must be learned per cohort, which we do.

Full ranking per cohort: `results/region_stats.csv` (median, mean, IQR, SD, CV of the error,
the -1/+1/-2/+2 shares, depth, number of samples, rank).

## 2. Noise, germline or somatic

For every sample, site and alternative length we compare the share of reads with that length
(VAF) with the same share in the other samples of the same cohort (leave-one-out median),
using a beta-binomial test (it allows for sample-to-sample noise variation), BH-adjusted.
Rules: low depth -> `low_depth`; not above background -> `noise`; very long run (10 bp+) or
background over 15% -> `low_confidence`; VAF 40-60% -> `germline_het`, 85%+ ->
`germline_hom`; 5-40% in tumour -> `somatic`, in blood -> `low_confidence`. There is no
separate 35% cut. One call was set by hand after review (`reviewed_calls` in
`winteromics/config.py`, see below). Non-noise calls
are looked up in gnomAD / dbSNP / ClinVar through Ensembl VEP (GRCh37), and the COSMIC
hotspots of the panel are flagged.

Of 55,244 sample x site x length combinations, 98.3% are noise and 1.6% low depth. The rest:

* **Germline, VP_4251, PTEN A6 +1 (chr10:89720811), VAF 50%.** Background 2.7%. This is the
  known frameshift rs121913291 (PTEN p.T321fs), ClinVar *pathogenic*, no gnomAD frequency reported, and
  a COSMIC hotspot. A heterozygous pathogenic PTEN variant in blood points to a hereditary
  PTEN hamartoma (Cowden) syndrome; worth reporting.
* **Somatic (reviewed), blood VP_3434, EGFR C7 -1, VAF 37%** (rs770889681, uncertain
  significance; 7 bp run, 14% background). At 37% it sits much closer to the somatic calls
  (8-31%) than to the 50% of a heterozygote, and VP_3434 shares three exact changes with
  tumour B340 (below), so we read it as tumour DNA in this blood sample, not germline.
  The rules alone would call it `low_confidence` (a blood sample); the label is set by hand.
* **Somatic: 19 calls in 4 tumours, 16 of them in B340.** B340 carries frameshifts at
  homopolymers in many unrelated genes (ATM, PIK3CA x2, MET x2, JAK3 x2, NOTCH1, APC, SMAD4,
  GNAQ, FLT3, ALK, VHL, FGFR3, PTEN) at 8-30% VAF, against backgrounds of 1-5%. Short-run
  indels spread across the genome are the signature of **mismatch-repair deficiency
  (microsatellite instability, MSI-high)**; B340 should be tested for MSI. Single somatic
  calls: B356 MET T4 +1 (15%), B348 CSF1R C4 -1 (8%), B309 ATM T4 -1 (8%).
* **Worth checking: B340 and blood VP_3434 share three of these exact changes** (ATM T4 -1,
  NOTCH1 G4 +1, SMAD4 A5 -1, plus +1 at a neighbouring JAK3 C-run), all clearly above the
  blood background. Either VP_3434 is the
  same patient's blood with tumour DNA in it, or there is cross-sample contamination. A
  tumour/blood pairing table from the organisers would settle it.

Limits: no matched tumour/blood pairs, so "somatic" means "tumour-only signal far above the
cohort noise", not proven absent from the patient's blood; thresholds are in
`winteromics/config.py`.

## 3. For panel design

Avoid or flag homopolymers of 7 bp and more, plus the specific 4-6 bp runs listed above
(PDGFRA, TP53, STK11, KDR G-runs); call indels there only with a per-site, per-run
background like the one in `results/region_stats.csv`.
