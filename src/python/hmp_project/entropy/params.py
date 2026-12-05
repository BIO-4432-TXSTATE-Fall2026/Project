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

#: The premise gate's values, fixed in ``docs/pipeline/premise.md`` before its data were read.
#: ``nextflow.config`` carries them as ``premise_*`` params. Loci per sample and fragment draws.
PREMISE_L = 20
PREMISE_R = 200
#: Eligible samples a cohort, and the control, needs to be evaluable.
PREMISE_MIN_SAMPLES = 5
#: Label permutations of the p value and bootstrap resamples of the effect interval.
PREMISE_N_PERM = 10_000
PREMISE_N_BOOT = 2_000
PREMISE_SEED = 1
#: Significance of the Benjamini-Hochberg q, the evaluable cohorts needed, and the share of
#: them that must be significant to pass.
PREMISE_ALPHA = 0.05
PREMISE_MIN_COHORTS = 3
PREMISE_PASS_SHARE = 0.5

#: Subject-label shuffles of the HMP within- against between-subject test's p value
#: (``entropy subjects``). ``nextflow.config`` carries it as ``entropy_subjects_n_perm``.
SUBJECT_N_PERM = 1_000

#: The real-read mixing ladder (``entropy tables --genome-taxa`` and ``entropy ladder``): the
#: species whose panel loci every ladder cohort is scored on, and the bootstrap resamples of
#: the contrast AUC interval. ``nextflow.config`` carries them as ``ladder_*`` params.
LADDER_SPECIES = "Streptococcus pyogenes"
LADDER_N_BOOT = 2_000
#: Fewest informative loci (``jsd_obs > 0``) both ``per_host`` and ``shared_mix`` need at a
#: depth for it to set the candidate detection limit, so a 3-locus result cannot set it
#: (adopted 2026-12-04 for the freeze, not yet frozen).
LADDER_MIN_INFORMATIVE = 10
#: Smallest median JSD excess over the informative loci for an arm to count as rejected, so a
#: significant but negligible excess does not (adopted 2026-12-04 for the freeze, not yet
#: frozen).
LADDER_MIN_EXCESS = 0.05

#: Upper bounds (bp, inclusive) of the modal-allele length bins of the stutter profile, and
#: their labels; the last bin is open. Here rather than in ``stutter`` so that readers of
#: the tables (``figures``, ``explore``) need no numpy or scipy to name the bins.
LENGTH_BIN_EDGES = (24, 36, 60)
LENGTH_BINS = ("<=24", "25-36", "37-60", ">60")
