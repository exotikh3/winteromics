"""ML bonus: learn which sequence context makes homopolymer noise worse.

    target.py    per-site noise level from the per-sample run-length histograms
    features.py  sequence-context features of a run (also for any new sequence)
    model.py     LightGBM vs a length-only baseline, grouped CV by amplicon, save/load, scoring
    __main__.py  `python -m winteromics.ml train|predict`
"""
