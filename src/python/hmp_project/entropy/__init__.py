"""Entropy of tandem-repeat allele distributions, and the hypotheses tested with it.

- :mod:`~hmp_project.entropy.estimators`: plug-in, Miller-Madow and Chao-Shen Shannon
  entropy in nats, and a bootstrap standard error.
- :mod:`~hmp_project.entropy.decompose`: per locus, within-sample entropy and the
  between-sample Jensen-Shannon divergence calibrated against a permutation null.
- :mod:`~hmp_project.entropy.depth`: binomial thinning, to simulate shallower sequencing.
- :mod:`~hmp_project.entropy.tables`: the per-locus and per-sample-locus tables.
- :mod:`~hmp_project.entropy.hypotheses`: H1 (genuine versus contaminant entropy) and H2
  (contaminants cluster by kit, genuine taxa do not cluster by center).
"""
