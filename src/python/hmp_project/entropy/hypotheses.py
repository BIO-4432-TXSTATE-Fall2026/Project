"""The two hypotheses, tested on the per-locus table and the allele counts.

**H1**: contaminant loci (clonal) have lower entropy than genuine taxa, and the gap
survives falling depth. The unit is the genus, because loci within a genus are not
independent. Classes come from :func:`classify`: ``genuine`` is a ``role=target`` locus in
an HMP cohort, ``contaminant`` is a ``role=kit`` locus in a spike cohort or a per-kit Salter
cohort, ``control`` is a ``role=bongori`` locus in ``salter:all`` (so no locus is
counted twice), and ``isolate`` is a ``role=target`` locus in a ``clone:<site>`` cohort, a
real clone of a panel species. Groups that span genera (``shared``) are left out.

- :func:`headline`: genus medians of one metric, compared by an exact or permutation
  Mann-Whitney (the normal approximation is invalid with ties and few genera), with the AUC
  ``P(genuine > contaminant)`` and a bootstrap-over-genera confidence interval.
  :func:`only_tier` restricts the contaminants to one spike tier first.
- :func:`mixed_model`: ``metric ~ class + log(fragments) + motif_length + (1 | genus)``
  over loci, when statsmodels is installed. Each locus is collapsed to one row per class
  (the median over its cohort rows), so a locus in many cohorts is not counted many times.
  ``fragments`` is the mean number of fragments per eligible sample at the locus
  (``reads / n_samples``), a quantity measured the same way for every class.
- :func:`titration`: the headline AUC as the samples are thinned.

**H2**: contaminants cluster by kit and genuine taxa do not cluster by center.
:func:`permanova` is a pseudo-F test on a sample distance matrix, permuting group labels
(within strata when given). :func:`sample_distances` builds that matrix as the mean
Jensen-Shannon distance (the square root of the JSD, a metric) between two samples' allele
distributions over the loci they share, using only loci seen in at least two groups so
presence or absence cannot decide the result. Pairs sharing no locus are not imputed:
samples are dropped until every pair has a distance. :func:`pcoa` ordinates the same matrix
(classical metric MDS) so the grouping can be drawn: the mean over pairwise-shared loci need
not be Euclidean, so only the axes with positive eigenvalues are kept.

Limits: Salter has a single center, and WUGSC and BI make up 91% of HMP runs, so the
center test has little power to separate sequencing sites.
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Callable, Mapping, Sequence

import numpy as np
from scipy import stats

from hmp_project.entropy import params
from hmp_project.entropy.decompose import jsd, to_matrix

NAN = float("nan")


def classify(row: Mapping) -> str | None:
    """``genuine``, ``contaminant``, ``control`` or ``isolate`` for a locus-table row; ``None``
    if unused."""
    if str(row["shared"]).lower() == "true" or not row["genus"]:
        return None
    cohort, role = str(row["cohort"]), row["role"]
    if cohort.startswith("hmp:") and role == "target":
        return "genuine"
    if role == "kit" and (
        cohort.startswith("spike:") or (cohort.startswith("salter:") and cohort != "salter:all")
    ):
        return "contaminant"
    if cohort == "salter:all" and role == "bongori":
        return "control"
    if cohort.startswith("clone:") and role == "target":
        return "isolate"
    return None


def genus_medians(rows: Sequence[Mapping], metric: str, label: str) -> dict[str, float]:
    """Median of ``metric`` per genus over the finite rows of class ``label``."""
    by_genus: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        value = float(row[metric])
        if classify(row) == label and math.isfinite(value):
            by_genus[row["genus"]].append(value)
    return {genus: float(np.median(values)) for genus, values in by_genus.items()}


def auc(genuine: np.ndarray, other: np.ndarray) -> float:
    """``P(genuine > other)``, ties counting half."""
    greater = (genuine[:, None] > other[None, :]).sum()
    ties = (genuine[:, None] == other[None, :]).sum()
    return float((greater + 0.5 * ties) / (len(genuine) * len(other)))


def only_tier(rows: Sequence[Mapping], tier: str) -> list[Mapping]:
    """``rows`` without the contaminant rows whose ``tier`` is not ``tier``.

    Genuine and control rows stay, and so do all rows of other classes, so :func:`headline`
    on the result compares genuine loci with the contaminants of that tier only. Salter
    contaminant rows have no tier and drop out.
    """
    return [r for r in rows if classify(r) != "contaminant" or r.get("tier") == tier]


def headline(
    rows: Sequence[Mapping],
    metric: str,
    *,
    other: str = "contaminant",
    n_boot: int = 2000,
    rng: np.random.Generator | None = None,
) -> dict[str, float]:
    """Genus-median comparison of genuine against ``other`` (``contaminant``, ``control`` or
    ``isolate``).

    ``p`` is a two-sided permutation p-value (exact when the label permutations can be
    enumerated). With fewer than two genera on either side, or when every value is the same,
    ``u``, ``p``, ``auc_lo`` and ``auc_hi`` stay NaN.
    """
    rng = rng if rng is not None else np.random.default_rng()
    a = np.array(list(genus_medians(rows, metric, "genuine").values()))
    b = np.array(list(genus_medians(rows, metric, other).values()))
    out = {
        "metric": metric,
        "other": other,
        "n_genuine": len(a),
        "n_other": len(b),
        "median_genuine": NAN,
        "median_other": NAN,
        "u": NAN,
        "p": NAN,
        "auc": NAN,
        "auc_lo": NAN,
        "auc_hi": NAN,
    }
    if len(a) == 0 or len(b) == 0:
        return out
    out["median_genuine"], out["median_other"] = float(np.median(a)), float(np.median(b))
    out["auc"] = auc(a, b)
    if len(a) > 1 and len(b) > 1 and len(np.unique(np.concatenate([a, b]))) > 1:
        test = stats.mannwhitneyu(
            a, b, alternative="two-sided", method=stats.PermutationMethod(rng=rng)
        )
        out["u"], out["p"] = float(test.statistic), float(test.pvalue)
        boot = [auc(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(n_boot)]
        out["auc_lo"], out["auc_hi"] = (float(x) for x in np.percentile(boot, [2.5, 97.5]))
    return out


def mixed_model(rows: Sequence[Mapping], metric: str) -> dict[str, float | str] | None:
    """The class coefficient of the mixed model over loci, or ``None`` without statsmodels.

    The fit is ``metric ~ class + log(fragments) + motif_length + (1 | genus)`` with
    ``fragments = reads / n_samples``, the mean fragments per eligible sample at the locus.
    Rows are first collapsed to one per class and locus: the median metric and median
    ``log(fragments)`` over that locus's rows of the class (``motif_length`` is a locus
    property), and ``n_loci`` counts the collapsed rows. Rows with no samples, no reads or a
    non-finite metric are left out.
    """
    try:
        import statsmodels.api as sm
    except ImportError:
        return None
    groups: dict[tuple[str, str], list[Mapping]] = defaultdict(list)
    for r in rows:
        label = classify(r)
        if (
            label in ("genuine", "contaminant")
            and math.isfinite(float(r[metric]))
            and float(r["n_samples"]) > 0
            and float(r["reads"]) > 0
        ):
            groups[(label, r["locus_id"])].append(r)
    keep = [
        {
            "class": label,
            "genus": members[0]["genus"],
            "motif_length": float(members[0]["motif_length"]),
            "metric": float(np.median([float(m[metric]) for m in members])),
            "log_fragments": float(
                np.median([math.log(float(m["reads"]) / float(m["n_samples"])) for m in members])
            ),
        }
        for (label, _locus), members in sorted(groups.items())
    ]
    result: dict[str, float | str] = {"metric": metric, "n_loci": len(keep)}
    genera = [r["genus"] for r in keep]
    if len(set(genera)) < 2 or len({r["class"] for r in keep}) < 2:
        return {**result, "status": "too few genera or classes"}
    y = np.array([r["metric"] for r in keep])
    x = np.column_stack(
        [
            np.ones(len(keep)),
            [r["class"] == "contaminant" for r in keep],
            [r["log_fragments"] for r in keep],
            [r["motif_length"] for r in keep],
        ]
    ).astype(float)
    try:
        fit = sm.MixedLM(y, x, groups=np.array(genera)).fit(reml=True)
    except Exception as error:  # statsmodels raises LinAlgError, ValueError, ConvergenceWarning
        return {**result, "status": f"failed: {type(error).__name__}"}
    names = ("intercept", "contaminant", "log_fragments", "motif_length")
    for i, name in enumerate(names):
        result[f"coef_{name}"] = float(fit.params[i])
        result[f"p_{name}"] = float(fit.pvalues[i])
    result["status"] = "ok" if fit.converged else "not converged"
    return result


def titration(
    rows_for: Callable[[float], list[dict]],
    fractions: Sequence[float],
    metric: str,
    *,
    other: str = "contaminant",
    rng: np.random.Generator | None = None,
    n_boot: int = 500,
) -> list[dict[str, float]]:
    """The headline per thinning fraction; ``rows_for(f)`` is the locus table at fraction ``f``.

    ``median_depth`` is the median ``median_depth`` of the genuine rows, the thinned HMP
    samples, and is the x axis of the titration.
    """
    out = []
    for fraction in fractions:
        rows = rows_for(fraction)
        depths = [float(r["median_depth"]) for r in rows if classify(r) == "genuine"]
        out.append(
            {
                "fraction": fraction,
                "median_depth": float(np.median(depths)) if depths else NAN,
                **headline(rows, metric, other=other, n_boot=n_boot, rng=rng),
            }
        )
    return out


def permanova(
    distances: np.ndarray,
    groups: Sequence[str],
    *,
    strata: Sequence[str] | None = None,
    n_perm: int = 999,
    rng: np.random.Generator | None = None,
) -> dict[str, float]:
    """One-way PERMANOVA of a square distance matrix.

    ``pseudo_f = (SS_between / (g - 1)) / (SS_within / (n - g))``, ``r2 = SS_between /
    SS_total``, and ``p`` the share of label permutations (within each stratum) whose
    pseudo-F reaches the observed one. ``within_mean`` and ``between_mean`` are the mean
    distances inside and across groups and ``gap`` their difference. With fewer than two
    groups, ``n <= g``, or no variation at all (``SS_total`` of 0, as with no loci) every
    statistic is NaN.
    """
    rng = rng if rng is not None else np.random.default_rng()
    d = np.asarray(distances, dtype=float)
    n = len(groups)
    labels = np.unique(np.asarray(groups), return_inverse=True)[1]
    g = labels.max() + 1 if n else 0
    out = dict.fromkeys(
        ("n", "n_groups", "pseudo_f", "r2", "p", "within_mean", "between_mean", "gap"), NAN
    )
    out["n"], out["n_groups"] = n, int(g)
    if g < 2 or n <= g:
        return out
    ss_total = (d**2).sum() / (2 * n)
    if not ss_total > 0:
        return out

    def within(lab: np.ndarray) -> float:
        return float(
            sum(
                (d[np.ix_(lab == k, lab == k)] ** 2).sum() / (2 * (lab == k).sum())
                for k in range(g)
            )
        )

    def statistic(lab: np.ndarray) -> float:
        ss_within = within(lab)
        if ss_within <= 0:
            return math.inf
        return ((ss_total - ss_within) / (g - 1)) / (ss_within / (n - g))

    observed = statistic(labels)
    same = labels[:, None] == labels[None, :]
    pairs = ~np.eye(n, dtype=bool)
    out["pseudo_f"] = float(observed)
    out["r2"] = float(1 - within(labels) / ss_total)
    out["within_mean"] = float(d[same & pairs].mean()) if (same & pairs).any() else NAN
    out["between_mean"] = float(d[~same].mean())
    out["gap"] = out["between_mean"] - out["within_mean"]
    blocks = (
        [np.arange(n)]
        if strata is None
        else [np.flatnonzero(np.asarray(strata) == s) for s in np.unique(np.asarray(strata))]
    )
    hits = 0
    for _ in range(n_perm):
        shuffled = labels.copy()
        for block in blocks:
            shuffled[block] = labels[rng.permutation(block)]
        hits += statistic(shuffled) >= observed - 1e-12
    out["p"] = (1 + hits) / (1 + n_perm)
    return out


def sample_distances(
    samples: Mapping[str, Mapping[str, Mapping[int, int]]],
    groups: Mapping[str, str],
    *,
    min_reads: int = params.MIN_READS,
    min_groups: int = 2,
) -> tuple[list[str], np.ndarray, dict[str, int]]:
    """``(names, distance matrix, info)`` for ``samples = {sample: {locus: counts}}``.

    The distance is the mean over loci both samples have at least ``min_reads`` fragments at
    of the Jensen-Shannon distance (square root of the plug-in JSD) between their allele
    distributions, over loci seen in at least ``min_groups`` groups. Pairs sharing no locus
    are not imputed: the sample with the most such pairs (ties broken by name) is dropped,
    repeatedly, until the matrix is complete. ``names`` are the samples kept and ``info``
    counts the loci used and the samples dropped (``n_dropped``).
    """
    names = sorted(samples)
    index = {name: i for i, name in enumerate(names)}
    by_locus: dict[str, dict[str, Mapping[int, int]]] = defaultdict(dict)
    for name in names:
        for locus, counts in samples[name].items():
            if sum(counts.values()) >= min_reads:
                by_locus[locus][name] = counts
    total = np.zeros((len(names), len(names)))
    shared = np.zeros_like(total)
    used = 0
    for by_sample in by_locus.values():
        if len({groups[name] for name in by_sample}) < min_groups or len(by_sample) < 2:
            continue
        used += 1
        members = sorted(by_sample)
        matrix = to_matrix([by_sample[m] for m in members])
        p = matrix / matrix.sum(axis=1, keepdims=True)
        k = len(members)
        pair = jsd(np.stack([np.stack([p[i], p[j]]) for i in range(k) for j in range(k)])).reshape(
            k, k
        )
        ids = [index[m] for m in members]
        total[np.ix_(ids, ids)] += np.sqrt(np.clip(pair, 0.0, None))
        shared[np.ix_(ids, ids)] += 1
    with np.errstate(invalid="ignore", divide="ignore"):
        d = total / shared
    np.fill_diagonal(d, 0.0)
    keep = np.arange(len(names))
    while True:
        missing = np.isnan(d[np.ix_(keep, keep)])
        if not missing.any():
            break
        keep = np.delete(keep, int(missing.sum(axis=1).argmax()))
    dropped = len(names) - len(keep)
    d = d[np.ix_(keep, keep)]
    names = [names[i] for i in keep]
    return names, d, {"loci": used, "n_dropped": dropped}


def pcoa(distances: np.ndarray, n_axes: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """``(coordinates, share)`` of a principal coordinates analysis of a distance matrix.

    The matrix ``-d**2 / 2`` is double-centred and eigendecomposed. Only positive eigenvalues
    are kept (the matrix need not be Euclidean); ``coordinates`` are the eigenvectors scaled
    by the root of their eigenvalue, one column per axis, and ``share`` each axis's eigenvalue
    over the sum of the positive ones. Each axis's sign is fixed so its largest-magnitude
    coordinate is positive. Axes missing because fewer than ``n_axes`` eigenvalues are
    positive are NaN columns.
    """
    d = np.asarray(distances, dtype=float)
    n = len(d)
    coords = np.full((n, n_axes), NAN)
    share = np.full(n_axes, NAN)
    if n == 0:
        return coords, share
    centre = np.eye(n) - 1.0 / n
    values, vectors = np.linalg.eigh(centre @ (-0.5 * d**2) @ centre)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    positive = values > 1e-12 * max(values[0], 1e-300)
    values, vectors = values[positive], vectors[:, positive]
    k = min(n_axes, len(values))
    for axis in range(k):
        vector = vectors[:, axis]
        if vector[np.abs(vector).argmax()] < 0:
            vector = -vector
        coords[:, axis] = vector * math.sqrt(values[axis])
    share[:k] = values[:k] / values.sum()
    return coords, share


def h2(
    samples: Mapping[str, Mapping[str, Mapping[int, int]]],
    groups: Mapping[str, str],
    *,
    strata: Mapping[str, str] | None = None,
    min_reads: int = params.MIN_READS,
    n_perm: int = 999,
    rng: np.random.Generator | None = None,
) -> tuple[dict[str, float], list[dict]]:
    """``(stats, ordination)``: PERMANOVA of ``groups`` over :func:`sample_distances`,
    permuting within ``strata``, and the :func:`pcoa` of the same matrix.

    ``n`` is the number of samples tested and ``n_dropped`` the samples removed to complete
    the distance matrix. The ordination has one row per sample kept: ``sample``, ``group``,
    ``stratum`` (empty without strata), ``pc1``, ``pc2`` and the axes' ``pc1_share`` and
    ``pc2_share``.
    """
    names, d, info = sample_distances(samples, groups, min_reads=min_reads)
    result = permanova(
        d,
        [groups[n] for n in names],
        strata=None if strata is None else [strata[n] for n in names],
        n_perm=n_perm,
        rng=rng,
    )
    coords, share = pcoa(d)
    rows = [
        {
            "sample": name,
            "group": groups[name],
            "stratum": "" if strata is None else strata[name],
            "pc1": float(coords[i, 0]),
            "pc2": float(coords[i, 1]),
            "pc1_share": float(share[0]),
            "pc2_share": float(share[1]),
        }
        for i, name in enumerate(names)
    ]
    return {**result, "loci": info["loci"], "n_dropped": info["n_dropped"]}, rows
