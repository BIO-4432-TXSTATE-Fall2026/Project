"""Binomial thinning of fragment counts, to simulate shallower sequencing.

Keeping each fragment independently with probability ``fraction`` turns a count ``k`` into
``Binomial(k, fraction)``. A thinned sample looks like the same library sequenced to
``fraction`` of the depth, which is what the depth titration needs. It is not rarefaction
for estimation: the thinned counts are noisier and carry no correction for the lost depth.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping

import numpy as np

FRACTIONS = (1.0, 0.5, 0.25, 0.1, 0.05, 0.01)


def thin(counts: Mapping[int, int], fraction: float, rng: np.random.Generator) -> Counter[int]:
    """``counts`` with every fragment kept with probability ``fraction``; empty alleles drop."""
    if not 0 < fraction <= 1:
        raise ValueError(f"fraction must be in (0, 1], got {fraction}")
    if fraction == 1:
        return Counter({allele: n for allele, n in counts.items() if n > 0})
    alleles = list(counts)
    kept = rng.binomial([counts[a] for a in alleles], fraction)
    return Counter({a: int(k) for a, k in zip(alleles, kept, strict=True) if k > 0})


def thin_many(
    loci: Mapping[str, Mapping[int, int]], fraction: float, rng: np.random.Generator
) -> dict[str, Counter[int]]:
    """:func:`thin` applied to each locus of one sample; loci left empty drop."""
    thinned = {locus: thin(counts, fraction, rng) for locus, counts in loci.items()}
    return {locus: counts for locus, counts in thinned.items() if counts}
