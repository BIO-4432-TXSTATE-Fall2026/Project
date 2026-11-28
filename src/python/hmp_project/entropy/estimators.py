"""Shannon entropy estimators over allele counts, all in nats.

Each takes the read count of every observed allele. Zero counts are ignored, and fewer
than two reads give 0.

- :func:`plugin`: the maximum-likelihood entropy, biased low for small samples.
- :func:`miller_madow`: plug-in plus ``(m - 1) / (2 n)`` for ``m`` observed alleles.
- :func:`chao_shen`: Good-Turing coverage ``C = 1 - f1 / n`` (``f1`` singleton alleles,
  taken as ``n - 1`` when every allele is a singleton) scales the frequencies, and a
  Horvitz-Thompson term corrects for alleles missed by the sample.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

import numpy as np
from numpy.typing import ArrayLike

Estimator = Callable[[ArrayLike], float]


def _positive(counts: ArrayLike) -> np.ndarray:
    values = np.asarray(counts, dtype=float).ravel()
    if np.any(values < 0):
        raise ValueError("counts must not be negative")
    return values[values > 0]


def plugin(counts: ArrayLike) -> float:
    """Maximum-likelihood Shannon entropy of the observed frequencies."""
    values = _positive(counts)
    total = values.sum()
    if total <= 1:
        return 0.0
    p = values / total
    return float(-(p * np.log(p)).sum())


def miller_madow(counts: ArrayLike) -> float:
    """Plug-in entropy plus the Miller-Madow bias correction ``(m - 1) / (2 n)``."""
    values = _positive(counts)
    total = values.sum()
    if total <= 1:
        return 0.0
    return plugin(values) + (len(values) - 1) / (2 * total)


def chao_shen(counts: ArrayLike) -> float:
    """Chao-Shen coverage-adjusted entropy."""
    values = _positive(counts)
    total = values.sum()
    if total <= 1:
        return 0.0
    singletons = float((values == 1).sum())
    if singletons == total:
        singletons = total - 1
    coverage = 1.0 - singletons / total
    pa = coverage * values / total
    return float(-(pa * np.log(pa) / (1.0 - (1.0 - pa) ** total)).sum())


def bootstrap_se(
    counts: ArrayLike,
    estimator: Estimator = chao_shen,
    *,
    n_boot: int = 200,
    rng: np.random.Generator | None = None,
) -> float:
    """Standard deviation of ``estimator`` over multinomial resamples of the same depth."""
    values = _positive(counts)
    total = int(values.sum())
    if total <= 1 or len(values) == 1:
        return 0.0
    rng = rng if rng is not None else np.random.default_rng()
    draws = rng.multinomial(total, values / values.sum(), size=n_boot)
    return float(np.std([estimator(row) for row in draws], ddof=1))


def estimate_all(counts: Sequence[int]) -> dict[str, float]:
    """The three estimates of one count vector."""
    return {
        "plugin": plugin(counts),
        "miller_madow": miller_madow(counts),
        "chao_shen": chao_shen(counts),
    }
