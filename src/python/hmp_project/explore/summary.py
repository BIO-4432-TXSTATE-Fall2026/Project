"""Contrasts and mutual information for ``explore``. Exploratory and confounded; see
:mod:`hmp_project.explore`.

**Contrasts** (``explore-contrasts.tsv``). For each source and feature, the AUC is
``P(contaminant > genuine)``, ties counting half. Swapping the classes gives ``1 - AUC``.
The positive side of a source is its contaminant rows, or its isolate rows for the
``isolate`` source (a real clone, the counterpart of a shared contaminant); the genuine side
is the panel's target loci for the ``panel`` source and the ``hmp`` rows for the others, so
a point source is compared with HMP, not pooled with it. ``stratum`` is ``all`` or a
:data:`hmp_project.entropy.params.LENGTH_BINS` bin of ``rep_length`` (the modal allele for
points), the bins of the stutter null. The interval is a cluster bootstrap: in each class
the genera are resampled with replacement and all of a drawn genus's rows come with it, so
loci of one genus do not count as independent. With one genus in each class every resample
is the same, and the interval is a point. ``n_genera_c`` and ``n_genera_g`` say how many
genera stand behind it.

Columns: ``source``, ``feature``, ``stratum``, ``n_contaminant``, ``n_genuine``,
``n_genera_c``, ``n_genera_g``, ``auc``, ``auc_lo``, ``auc_hi``.

**Mutual information** (``explore-mi.tsv``). Each feature is cut into quantile bins
(``n_bins``, fewer where ties collapse an edge). For a pair, ``nmi = I(A;B) / sqrt(H(A)
H(B))`` over the rows where both are finite, which is 1 for a feature with itself and about
0 for independent features (the plug-in estimate is biased up by about ``(bins-1)^2 / 2n``
nats, so small ``n`` reads above 0); it is ``NA`` when either feature is constant. Rows are
per source and class, and ``all`` pools the classes of a source. The conditional rows have
``class = conditional_on_length_bin``, ``feature_b = class`` and ``feature_a`` an entropy
feature (``chao_shen_units`` or ``within_excess``): ``nmi`` there is not normalised but the
conditional mutual information ``I(feature; class | length bin)`` in bits, the bin-weighted
mean of the mutual information inside each tract-length bin, between the contrast's two
classes.

Columns: ``source``, ``class``, ``feature_a``, ``feature_b``, ``nmi``, ``n``.
"""

from __future__ import annotations

import itertools
import math
from collections import defaultdict
from collections.abc import Mapping, Sequence

import numpy as np
from scipy.stats import rankdata

from hmp_project.entropy.params import LENGTH_BINS
from hmp_project.entropy.stutter import length_bin
from hmp_project.explore import CONDITIONAL

NAN = float("nan")
ALL = "all"
ENTROPY_FEATURES = ("chao_shen_units", "within_excess")
CONTRAST_COLUMNS = (
    "source",
    "feature",
    "stratum",
    "n_contaminant",
    "n_genuine",
    "n_genera_c",
    "n_genera_g",
    "auc",
    "auc_lo",
    "auc_hi",
)
MI_COLUMNS = ("source", "class", "feature_a", "feature_b", "nmi", "n")


def auc(positive: np.ndarray, negative: np.ndarray) -> float:
    """``P(positive > negative)``, ties counting half, from ranks."""
    n, m = len(positive), len(negative)
    ranks = rankdata(np.concatenate([positive, negative]))
    return float((ranks[:n].sum() - n * (n + 1) / 2) / (n * m))


def _by_genus(rows: Sequence[Mapping], feature: str) -> list[np.ndarray]:
    groups: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        value = float(row[feature])
        if math.isfinite(value):
            groups[row["genus"]].append(value)
    return [np.array(groups[genus]) for genus in sorted(groups)]


def cluster_bootstrap(
    positive: Sequence[np.ndarray],
    negative: Sequence[np.ndarray],
    n_boot: int,
    rng: np.random.Generator,
) -> tuple[float, float]:
    """The 95% percentile interval of the AUC, resampling genera (the arrays, one per genus)
    with replacement within each class."""
    values = []
    for _ in range(n_boot):
        p = rng.integers(0, len(positive), len(positive))
        q = rng.integers(0, len(negative), len(negative))
        values.append(
            auc(
                np.concatenate([positive[i] for i in p]),
                np.concatenate([negative[i] for i in q]),
            )
        )
    lo, hi = np.percentile(values, [2.5, 97.5])
    return float(lo), float(hi)


def _bin_of(row: Mapping, length_field: str) -> str | None:
    length = float(row[length_field])
    return length_bin(round(length)) if math.isfinite(length) else None


def _stratum(rows: Sequence[Mapping], length_field: str, stratum: str) -> list[Mapping]:
    if stratum == ALL:
        return list(rows)
    return [r for r in rows if _bin_of(r, length_field) == stratum]


def contrast_rows(
    source: str,
    positive: Sequence[Mapping],
    negative: Sequence[Mapping],
    features: Sequence[str],
    length_field: str,
    *,
    n_boot: int,
    rng: np.random.Generator,
) -> list[dict]:
    """One row per feature and stratum with finite values in both classes."""
    out = []
    for feature in features:
        for stratum in (ALL, *LENGTH_BINS):
            pos = _by_genus(_stratum(positive, length_field, stratum), feature)
            neg = _by_genus(_stratum(negative, length_field, stratum), feature)
            if not pos or not neg:
                continue
            lo, hi = cluster_bootstrap(pos, neg, n_boot, rng)
            out.append(
                {
                    "source": source,
                    "feature": feature,
                    "stratum": stratum,
                    "n_contaminant": sum(len(g) for g in pos),
                    "n_genuine": sum(len(g) for g in neg),
                    "n_genera_c": len(pos),
                    "n_genera_g": len(neg),
                    "auc": auc(np.concatenate(pos), np.concatenate(neg)),
                    "auc_lo": lo,
                    "auc_hi": hi,
                }
            )
    return out


def quantile_codes(values: np.ndarray, n_bins: int) -> np.ndarray:
    """Integer bin codes of ``values`` on their quantiles; tied edges merge."""
    edges = np.unique(np.quantile(values, np.linspace(0, 1, n_bins + 1)[1:-1]))
    return np.searchsorted(edges, values, side="right")


def _entropy_bits(counts: np.ndarray) -> float:
    p = counts[counts > 0] / counts.sum()
    return float(-(p * np.log2(p)).sum())


def mutual_information(a: np.ndarray, b: np.ndarray) -> float:
    """``I(A;B)`` in bits of two integer code arrays."""
    width = b.max() + 1
    joint = np.bincount(a * width + b, minlength=(a.max() + 1) * width)
    marginal_a = joint.reshape(-1, width).sum(1)
    marginal_b = joint.reshape(-1, width).sum(0)
    return max(0.0, _entropy_bits(marginal_a) + _entropy_bits(marginal_b) - _entropy_bits(joint))


def nmi(a: np.ndarray, b: np.ndarray, n_bins: int) -> tuple[float, int]:
    """``I / sqrt(H_a H_b)`` over the pairs where both are finite, and how many there are."""
    keep = np.isfinite(a) & np.isfinite(b)
    n = int(keep.sum())
    if n < 2:
        return NAN, n
    ca, cb = quantile_codes(a[keep], n_bins), quantile_codes(b[keep], n_bins)
    ha, hb = _entropy_bits(np.bincount(ca)), _entropy_bits(np.bincount(cb))
    if ha == 0 or hb == 0:
        return NAN, n
    return min(1.0, mutual_information(ca, cb) / math.sqrt(ha * hb)), n


def conditional_mi(
    values: np.ndarray, labels: np.ndarray, strata: np.ndarray, n_bins: int
) -> float:
    """``I(values; labels | strata)`` in bits; ``values`` are binned on their quantiles
    overall and the finite ones only are used."""
    keep = np.isfinite(values)
    values, labels, strata = values[keep], labels[keep], strata[keep]
    if len(values) == 0:
        return NAN
    codes = quantile_codes(values, n_bins)
    total = 0.0
    for stratum in np.unique(strata):
        inside = strata == stratum
        total += inside.mean() * mutual_information(codes[inside], labels[inside])
    return float(total)


def _column(rows: Sequence[Mapping], name: str) -> np.ndarray:
    return np.array([float(r[name]) for r in rows])


def mi_rows(
    source: str, rows: Sequence[Mapping], features: Sequence[str], *, n_bins: int
) -> list[dict]:
    """The pairwise NMI rows of a source, per class and pooled (``all``)."""
    groups = {ALL: list(rows)}
    for kind in sorted({r["class"] for r in rows}):
        groups[kind] = [r for r in rows if r["class"] == kind]
    out = []
    for kind, group in groups.items():
        columns = {f: _column(group, f) for f in features}
        for a, b in itertools.combinations(features, 2):
            value, n = nmi(columns[a], columns[b], n_bins)
            out.append(
                {
                    "source": source,
                    "class": kind,
                    "feature_a": a,
                    "feature_b": b,
                    "nmi": value,
                    "n": n,
                }
            )
    return out


def conditional_rows(
    source: str,
    positive: Sequence[Mapping],
    negative: Sequence[Mapping],
    length_field: str,
    *,
    n_bins: int,
) -> list[dict]:
    """``I(entropy feature; class | length bin)`` in bits (see the module docstring)."""
    rows = [*positive, *negative]
    labels = np.array([1] * len(positive) + [0] * len(negative))
    strata = np.array([str(_bin_of(r, length_field)) for r in rows])
    out = []
    for feature in ENTROPY_FEATURES:
        values = _column(rows, feature)
        keep = np.isfinite(values)
        if not keep.any() or len(set(labels[keep])) < 2:
            continue
        out.append(
            {
                "source": source,
                "class": CONDITIONAL,
                "feature_a": feature,
                "feature_b": "class",
                "nmi": conditional_mi(values, labels, strata, n_bins),
                "n": int(keep.sum()),
            }
        )
    return out
