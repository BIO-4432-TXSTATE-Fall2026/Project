"""The classifier's settings, fixed before any classifier output was seen.

This module is the one source of truth. The library and CLI defaults read it, and
``nextflow.config`` carries the same values as ``classify_*`` params; a test checks that they
agree. ``docs/pipeline/classify.md`` records how they were chosen.
"""

from __future__ import annotations

#: Seed of every stochastic step (the boosting subsample, the isolation forest, the
#: bootstrap, the stutter null) when the command line does not give one.
SEED = 1
#: Fewest training rows in each class for the gradient-boosting model to be the headline.
#: Below it the isolation forest is.
MIN_ROWS_PER_CLASS = 50
#: Fewest genera in each class for the gradient-boosting model to be the headline. Below it
#: the isolation forest is.
MIN_GENERA_PER_CLASS = 3
#: The locus set the classifier trains, cross-validates and calls on: ``polymorphic`` (loci
#: whose panel ``poly_status`` is ``polymorphic``) or ``all``. Loci never tested for
#: polymorphism cannot show host-to-host diversity in either class. ``polymorphic`` also
#: trains on the *S. bongori* clone rows as label 1.
LOCI = "polymorphic"
LOCI_CHOICES = ("polymorphic", "all")
#: Bootstrap resamples of genera for the cross-validated AUROC and AUPRC intervals.
N_BOOT = 1000
#: Clones per stutter-null cell when ``within_excess`` is computed (the entropy default).
N_SIM = 200
#: ``decontam::isContaminant`` threshold: its default.
DECONTAM_THRESHOLD = 0.1

#: LightGBM settings: shallow trees and few rounds because there are few genera, with no
#: tuning. One thread and a deterministic histogram build make equal seeds give equal scores.
GB_PARAMS: dict[str, object] = {
    "n_estimators": 100,
    "max_depth": 3,
    "num_leaves": 7,
    "learning_rate": 0.05,
    "min_child_samples": 5,
    "subsample": 0.8,
    "subsample_freq": 1,
    "colsample_bytree": 0.8,
    "class_weight": "balanced",
    "deterministic": True,
    "force_row_wise": True,
    "n_jobs": 1,
    "verbose": -1,
}
