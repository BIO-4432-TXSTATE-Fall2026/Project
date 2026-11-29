"""The entropy stage's thresholds, fixed before any tongue, stool or Salter result was seen.

This module is the one source of truth. The library and CLI defaults read it, and
``nextflow.config`` carries the same values as ``entropy_*`` params; a test checks that they
agree. ``docs/pipeline/entropy.md`` records how they were chosen.
"""

from __future__ import annotations

#: Fewest spanning fragments for a sample to count at a locus.
MIN_READS = 3
#: Fewest eligible samples for a locus to get between-sample metrics.
MIN_SAMPLES = 5
#: Samples drawn per replicate, so that cohorts of different size are compared alike.
N_MATCH = 5
#: Replicate draws of ``N_MATCH`` samples, averaged.
N_REP = 20
#: Fragment shuffles of the permutation null.
N_PERM = 200
#: Binomial thinning fractions of the depth titration.
THIN_FRACTIONS = (1.0, 0.5, 0.25, 0.1, 0.05, 0.01)

#: A Salter kit genus is measurable with at least this many loci, each with at least
#: ``SALTER_MIN_FRAGMENTS`` spanning fragments in at least ``SALTER_MIN_RUNS`` runs of one kit.
SALTER_MIN_LOCI = 20
SALTER_MIN_FRAGMENTS = 3
SALTER_MIN_RUNS = 5

#: The sensitivity grid: every pair of these is rerun.
SENSITIVITY_MIN_READS = (2, 3, 5)
SENSITIVITY_MIN_SAMPLES = (3, 5, 10)

#: Fewest informative locus-samples (a locus in a sample with at least ``MIN_READS`` spanning
#: fragments) the *S. bongori* high-template runs must give for the stutter profile to count as
#: measured. Below it the profile comes from the spike-ins and is flagged "stutter unmeasured".
STUTTER_MIN_LOCUS_SAMPLES = 50

#: Seed of the stochastic steps (subsampling, shuffles, thinning, the stutter null) when the
#: command line does not give one.
SEED = 1
