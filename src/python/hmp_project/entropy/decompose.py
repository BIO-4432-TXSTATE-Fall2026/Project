"""One locus's entropy across samples, split into within-sample and between-sample parts.

A locus is ``{sample: {allele_bp: fragments}}``. Samples with fewer than ``min_reads``
fragments at it are set aside.

- **Within**: the Chao-Shen entropy of each sample's alleles.
- **Between, primary**: the generalized Jensen-Shannon divergence with equal sample
  weights, ``JSD = H(mean_s p_s) - mean_s H(p_s)`` with plug-in ``H``. Low depth inflates
  it even for a clone, because each sample's own noise looks like disagreement. The
  permutation null removes that: fragments are shuffled across samples, each sample keeping
  its depth, ``n_perm`` times. ``jsd_excess`` is the observed value minus the null mean and
  ``p_perm`` is ``(1 + #{null >= observed}) / (1 + n_perm)``. When several draws are made
  (below), the observed value is the mean over draws, and the k-th null value is the mean
  over draws of each draw's k-th shuffle, so ``p_perm`` is one permutation p-value for the
  averaged statistic.
- **Between, secondary**: the Chao-Shen entropy of the samples' modal alleles.

JSD and modal entropy grow with the number of samples, and cohorts differ in size (about
130 HMP samples per site, at most 10 per Salter kit), so the between metrics are computed
on ``n_match`` samples drawn at random, ``n_rep`` times, and averaged. A locus with
fewer than ``min_samples`` eligible samples has no between metrics.

``bin_stutter`` merges, within each sample, alleles within one motif unit of its modal
allele into that allele, which discounts polymerase slippage.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping

import numpy as np
from scipy.special import xlogy

from hmp_project.entropy import params
from hmp_project.entropy.estimators import chao_shen

TOLERANCE = 1e-12
CHUNK_CELLS = 2_000_000
NAN = float("nan")

METRIC_COLUMNS = (
    "n_samples",
    "reads",
    "within_mean",
    "within_median",
    "n_match",
    "jsd_obs",
    "jsd_null_mean",
    "jsd_excess",
    "p_perm",
    "modal_entropy",
)


def bin_alleles(counts: Mapping[int, int], motif_length: int) -> Counter[int]:
    """Merge alleles within ``motif_length`` bp of the modal allele into it (shorter on a tie)."""
    if not counts:
        return Counter()
    mode = min(counts, key=lambda allele: (-counts[allele], allele))
    merged: Counter[int] = Counter()
    for allele, reads in counts.items():
        merged[mode if abs(allele - mode) <= motif_length else allele] += reads
    return merged


def modal_allele(counts: Mapping[int, int]) -> int:
    """The most-supported allele, the shorter on a tie."""
    return min(counts, key=lambda allele: (-counts[allele], allele))


def _entropy(p: np.ndarray) -> np.ndarray:
    return -xlogy(p, p).sum(axis=-1)


def jsd(matrix: np.ndarray) -> np.ndarray:
    """Equal-weight generalized JSD of the rows of ``matrix`` (``(..., samples, alleles)``)."""
    totals = matrix.sum(axis=-1, keepdims=True)
    p = np.divide(matrix, totals, out=np.zeros(matrix.shape, dtype=float), where=totals > 0)
    return _entropy(p.mean(axis=-2)) - _entropy(p).mean(axis=-1)


def permutation_jsd(matrix: np.ndarray, n_perm: int, rng: np.random.Generator) -> np.ndarray:
    """JSD of ``n_perm`` shuffles of the fragments across samples, depths kept."""
    depths = matrix.sum(axis=1).astype(int)
    pool = np.repeat(np.arange(matrix.shape[1]), matrix.sum(axis=0).astype(int))
    edges = np.concatenate([[0], np.cumsum(depths)])
    chunk = max(1, CHUNK_CELLS // max(1, len(pool)))
    values = []
    for start in range(0, n_perm, chunk):
        size = min(chunk, n_perm - start)
        shuffled = rng.permuted(np.tile(pool, (size, 1)), axis=1)
        counts = np.zeros((size, matrix.shape[0], matrix.shape[1]))
        for s in range(matrix.shape[0]):
            segment = shuffled[:, edges[s] : edges[s + 1]]
            for a in range(matrix.shape[1]):
                counts[:, s, a] = (segment == a).sum(axis=1)
        values.append(jsd(counts))
    return np.concatenate(values)


def between(matrix: np.ndarray, n_perm: int, rng: np.random.Generator) -> tuple[float, np.ndarray]:
    """``(jsd_obs, null)`` of one set of samples: the observed JSD and ``n_perm`` null JSDs.

    A matrix with a single allele has no divergence, so its observed value and null are 0.
    """
    observed = float(jsd(matrix))
    if matrix.shape[1] == 1:
        return observed, np.zeros(n_perm)
    return observed, permutation_jsd(matrix, n_perm, rng)


def modal_entropy(modes: list[int]) -> float:
    """Chao-Shen entropy of the samples' modal alleles."""
    return chao_shen(list(Counter(modes).values()))


def to_matrix(samples: list[Mapping[int, int]]) -> np.ndarray:
    alleles = sorted({allele for counts in samples for allele in counts})
    index = {allele: i for i, allele in enumerate(alleles)}
    matrix = np.zeros((len(samples), len(alleles)))
    for row, counts in enumerate(samples):
        for allele, reads in counts.items():
            matrix[row, index[allele]] = reads
    return matrix


def locus_metrics(
    samples: Mapping[str, Mapping[int, int]],
    *,
    motif_length: int | None = None,
    bin_stutter: bool = False,
    min_reads: int = params.MIN_READS,
    min_samples: int = params.MIN_SAMPLES,
    n_match: int = params.N_MATCH,
    n_rep: int = params.N_REP,
    n_perm: int = params.N_PERM,
    rng: np.random.Generator | None = None,
) -> dict[str, float]:
    """The within and between metrics of one locus; :data:`METRIC_COLUMNS` are the keys."""
    rng = rng if rng is not None else np.random.default_rng()
    if bin_stutter:
        if motif_length is None:
            raise ValueError("bin_stutter needs motif_length")
        samples = {name: bin_alleles(counts, motif_length) for name, counts in samples.items()}
    eligible = [counts for counts in samples.values() if sum(counts.values()) >= min_reads]
    result = dict.fromkeys(METRIC_COLUMNS, NAN)
    result["n_samples"] = len(eligible)
    result["reads"] = sum(sum(counts.values()) for counts in eligible)
    if not eligible:
        return result
    within = [chao_shen(list(counts.values())) for counts in eligible]
    result["within_mean"] = float(np.mean(within))
    result["within_median"] = float(np.median(within))
    if len(eligible) < min_samples:
        return result
    size = min(n_match, len(eligible))
    reps = 1 if len(eligible) <= size else n_rep
    observed, nulls, modal = [], [], []
    for _ in range(reps):
        chosen = rng.choice(len(eligible), size=size, replace=False)
        subset = [eligible[i] for i in chosen]
        draw_observed, draw_null = between(to_matrix(subset), n_perm, rng)
        observed.append(draw_observed)
        nulls.append(draw_null)
        modal.append(modal_entropy([modal_allele(c) for c in subset]))
    obs = float(np.mean(observed))
    null = np.mean(nulls, axis=0)
    p = (1 + int((null >= obs - TOLERANCE).sum())) / (1 + n_perm)
    result.update(
        n_match=size,
        jsd_obs=obs,
        jsd_null_mean=float(null.mean()),
        jsd_excess=obs - float(null.mean()),
        p_perm=p,
        modal_entropy=float(np.mean(modal)),
    )
    return result
