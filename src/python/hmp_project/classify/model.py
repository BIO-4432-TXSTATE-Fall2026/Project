"""Gradient boosting and an isolation forest over the feature table, validated by genus.

Training rows are the ``split == "train"`` rows of :mod:`hmp_project.classify.features`:
``label`` 1 for spike-in kit loci and ``clone:*`` isolate target loci, 0 for HMP target
loci. With the ``polymorphic`` locus set the ``salter_bongori`` rows (a real clone) are
trained on as label 1 too. Scores run from genuine (low) to contaminant-like (high). Every
other row, including the real kit contaminants (``salter_kit``), is scored by the final model
and appears in ``scores.tsv`` and ``genus-calls.tsv``.

``LOCI`` (:data:`params.LOCI_CHOICES`) restricts every row, trained or only scored, to the
loci whose panel ``poly_status`` is ``polymorphic``, or keeps them all.

- Gradient boosting (LightGBM, :data:`params.GB_PARAMS`) on the allele-diversity
  features, cross-validated leaving one genus out so no genus is in both training and test.
  Kit and target genera are disjoint, so a held-out genus has one class: the per-genus rows
  report its mean score, and AUROC and AUPRC are pooled over the out-of-fold scores with
  bootstrap intervals over genera. SHAP values come from the model fitted on every training row.
- An isolation forest fitted on the label-0 rows only (missing values filled with their
  medians), also cross-validated by genus. It is the headline model when a class has fewer than
  ``MIN_ROWS_PER_CLASS`` rows or ``MIN_GENERA_PER_CLASS`` genera.
- Per-source AUROC: the out-of-fold AUROC of the genuine rows against each label-1 source
  (``spike``, ``isolate``, ``salter_bongori``, see :func:`features.source_of`) on its own,
  as ``unit == "source"`` rows of ``cv.tsv``, so real clones can be told from simulated ones.
- An ablation: the same boosting cross-validation with the intrinsic features added, which
  shows how much genus identity inflates the score.

Training rows are scored out of fold; every other row is scored by the model fitted on all
training rows. Genus calls take the median score of a cohort's loci in a genus and flag it
above the Youden's J threshold of the headline model's out-of-fold scores.
"""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from sklearn.ensemble import IsolationForest
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

from hmp_project.classify import features, params

NAN = float("nan")
GB = "gb"
ISOLATION_FOREST = "isolation_forest"

STAT_COLUMNS = ("auroc", "auroc_lo", "auroc_hi", "auprc", "auprc_lo", "auprc_hi")
CV_COLUMNS = (
    "model",
    "unit",
    "source",
    "genus",
    "label",
    "n_rows",
    "n_genera",
    "mean_score",
    *STAT_COLUMNS,
    "headline",
    "note",
)
ABLATION_COLUMNS = (
    "variant",
    "features",
    "n_rows",
    "n_genera",
    *STAT_COLUMNS,
    "auroc_gap",
    "auprc_gap",
)
SCORE_COLUMNS = (
    "cohort",
    "locus_id",
    "genus",
    "role",
    "split",
    "label",
    "score_gb",
    "score_if",
    "score",
    "score_kind",
)
SHAP_SUMMARY_COLUMNS = ("feature", "mean_abs_shap", "rank")
CALL_COLUMNS = (
    "cohort",
    "genus",
    "role",
    "split",
    "n_loci",
    "median_score",
    "threshold",
    "flagged",
    "model",
)


def shap_columns(columns: Sequence[str]) -> tuple[str, ...]:
    return ("cohort", "locus_id", *(f"shap_{name}" for name in columns))


def _matrix(rows: Sequence[dict], columns: Sequence[str]) -> np.ndarray:
    return np.array([[row[name] for name in columns] for row in rows], dtype=float).reshape(
        len(rows), len(columns)
    )


def _boosting(seed: int):
    import lightgbm

    return lightgbm.LGBMClassifier(**params.GB_PARAMS, random_state=seed)


def _fit_forest(x: np.ndarray, seed: int):
    medians = np.array([np.median(c[np.isfinite(c)]) if np.isfinite(c).any() else 0.0 for c in x.T])
    filled = np.where(np.isfinite(x), x, medians)
    forest = IsolationForest(n_estimators=100, random_state=seed, n_jobs=1).fit(filled)

    def score(other: np.ndarray) -> np.ndarray:
        return -forest.score_samples(np.where(np.isfinite(other), other, medians))

    return score


def gb_out_of_fold(x: np.ndarray, y: np.ndarray, genera: np.ndarray, seed: int) -> np.ndarray:
    """Boosting scores of every row from a model that never saw the row's genus."""
    scores = np.full(len(y), NAN)
    for genus in sorted(set(genera)):
        test = genera == genus
        model = _boosting(seed).fit(x[~test], y[~test])
        scores[test] = model.predict_proba(x[test])[:, 1]
    return scores


def forest_out_of_fold(x: np.ndarray, y: np.ndarray, genera: np.ndarray, seed: int) -> np.ndarray:
    """Isolation-forest scores: each label-0 genus is scored by a forest fitted without it,
    and label-1 rows by the forest fitted on every label-0 row. With a single label-0 genus
    there is nothing to leave it out of, so it is scored by the full forest as well."""
    scores = np.full(len(y), NAN)
    normal = y == 0
    if (~normal).any():
        scores[~normal] = _fit_forest(x[normal], seed)(x[~normal])
    if len(set(genera[normal])) < 2:
        return scores
    for genus in sorted(set(genera[normal])):
        test = genera == genus
        scores[test] = _fit_forest(x[normal & ~test], seed)(x[test])
    return scores


def _stats(
    y: np.ndarray,
    score: np.ndarray,
    genera: np.ndarray,
    n_boot: int,
    rng: np.random.Generator,
) -> dict[str, float]:
    """Pooled AUROC and AUPRC, with percentile intervals over genera resampled within class."""
    out = dict.fromkeys(STAT_COLUMNS, NAN)
    if len(set(y)) < 2:
        return out
    out["auroc"] = float(roc_auc_score(y, score))
    out["auprc"] = float(average_precision_score(y, score))
    members = {g: np.flatnonzero(genera == g) for g in sorted(set(genera))}
    pools = [sorted(set(genera[y == label])) for label in (0, 1)]
    aurocs, auprcs = [], []
    for _ in range(n_boot):
        picked = [rng.choice(len(pool), len(pool)) for pool in pools]
        index = np.concatenate([members[pools[k][i]] for k in (0, 1) for i in picked[k]])
        aurocs.append(roc_auc_score(y[index], score[index]))
        auprcs.append(average_precision_score(y[index], score[index]))
    for name, values in (("auroc", aurocs), ("auprc", auprcs)):
        low, high = np.percentile(values, [2.5, 97.5]) if values else (NAN, NAN)
        out[f"{name}_lo"], out[f"{name}_hi"] = float(low), float(high)
    return out


def _cv_rows(
    model: str,
    y: np.ndarray,
    score: np.ndarray,
    genera: np.ndarray,
    headline: bool,
    note: str,
    n_boot: int,
    rng: np.random.Generator,
) -> list[dict]:
    blank = dict.fromkeys(STAT_COLUMNS, NAN)
    rows = []
    for genus in sorted(set(genera)):
        keep = genera == genus
        rows.append(
            {
                "model": model,
                "unit": "genus",
                "source": "",
                "genus": genus,
                "label": int(y[keep][0]),
                "n_rows": int(keep.sum()),
                "n_genera": 1,
                "mean_score": float(score[keep].mean()),
                **blank,
                "headline": str(headline).lower(),
                "note": "",
            }
        )
    rows.append(
        {
            "model": model,
            "unit": "pooled",
            "source": "",
            "genus": "",
            "label": "",
            "n_rows": len(y),
            "n_genera": len(set(genera)),
            "mean_score": float(score.mean()),
            **_stats(y, score, genera, n_boot, rng),
            "headline": str(headline).lower(),
            "note": note,
        }
    )
    return rows


def _source_rows(
    model: str,
    y: np.ndarray,
    score: np.ndarray,
    genera: np.ndarray,
    sources: np.ndarray,
    headline: bool,
    n_boot: int,
    rng: np.random.Generator,
) -> list[dict]:
    """One ``source`` row per label-1 source present: the AUROC and AUPRC of all label-0 rows
    against that source's rows, with the intervals of :func:`_stats`. ``mean_score`` is the
    source's mean score and ``n_rows`` and ``n_genera`` count both sides."""
    rows = []
    for source in features.SOURCES:
        mine = (y == 0) | (sources == source)
        if not (sources == source).any():
            continue
        rows.append(
            {
                "model": model,
                "unit": "source",
                "source": source,
                "genus": "",
                "label": 1,
                "n_rows": int(mine.sum()),
                "n_genera": len(set(genera[mine])),
                "mean_score": float(score[sources == source].mean()),
                **_stats(y[mine], score[mine], genera[mine], n_boot, rng),
                "headline": str(headline).lower(),
                "note": "",
            }
        )
    return rows


def _youden(y: np.ndarray, score: np.ndarray) -> float:
    fpr, tpr, thresholds = roc_curve(y, score)
    return float(thresholds[int(np.argmax(tpr - fpr))])


def _shap_values(model, x: np.ndarray) -> np.ndarray:
    import warnings

    import shap

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)  # the list-of-arrays notice for LightGBM
        values = shap.TreeExplainer(model).shap_values(x)
    if isinstance(values, list):
        values = values[-1]
    values = np.asarray(values)
    return values[:, :, -1] if values.ndim == 3 else values


@dataclass
class Result:
    """The rows of each output of :func:`train`."""

    cv: list[dict]
    scores: list[dict]
    shap: list[dict]
    shap_summary: list[dict]
    genus_calls: list[dict]
    ablation: list[dict]
    headline: str


def _note(y: np.ndarray, genera: np.ndarray, min_rows: int, min_genera: int) -> str:
    """Why the isolation forest is the headline, or an empty string."""
    reasons = []
    for k in (0, 1):
        rows, n_genera = int((y == k).sum()), len(set(genera[y == k]))
        if rows < min_rows or n_genera < min_genera:
            reasons.append(
                f"class {k} has {rows} rows and {n_genera} genera "
                f"(needs {min_rows} and {min_genera})"
            )
    return "isolation forest is the headline: " + "; ".join(reasons) if reasons else ""


def train(
    rows: list[dict],
    *,
    seed: int = params.SEED,
    n_boot: int = params.N_BOOT,
    min_rows_per_class: int = params.MIN_ROWS_PER_CLASS,
    min_genera_per_class: int = params.MIN_GENERA_PER_CLASS,
    loci: str = params.LOCI,
) -> Result:
    """Fit, cross-validate and score ``rows`` (:func:`features.read_features`).

    ``rows`` are first limited to ``loci``: ``polymorphic`` keeps the rows whose
    ``poly_status`` is ``polymorphic`` and trains on the ``salter_bongori`` rows as label 1;
    ``all`` keeps every row and leaves them scored only.

    The counts behind the headline rule are those of the rows given, which
    :func:`features.build_features` has already limited to measurable ones. A class with too
    few rows or genera makes the isolation forest the headline, with the reason in the
    ``note`` of the pooled ``cv.tsv`` rows. The boosting model is cross-validated, fitted and
    explained only when each class has at least two genera (the least leave-one-genus-out
    needs); otherwise its scores are ``NA`` and its SHAP and ablation tables are empty. Only a
    missing label-0 class raises.
    """
    columns = features.HEADLINE
    if loci not in params.LOCI_CHOICES:
        raise ValueError(f"loci must be one of {params.LOCI_CHOICES}, got {loci!r}")
    if loci == "polymorphic":
        rows = [r for r in rows if r["poly_status"] == "polymorphic"]
    clone_splits = ("train", "salter_bongori") if loci == "polymorphic" else ("train",)
    train_rows = [r for r in rows if r["split"] in clone_splits]
    y = np.array([1 if r["label"] is None else r["label"] for r in train_rows], dtype=int)
    sources = np.array(
        [features.source_of(r) if lab else "" for r, lab in zip(train_rows, y, strict=True)]
    )
    genera = np.array([r["genus"] for r in train_rows])
    if not (y == 0).any():
        raise ValueError("no label-0 training rows: need measurable HMP target loci")
    rng = np.random.default_rng(seed)

    x_train = _matrix(train_rows, columns)
    x_all = _matrix(rows, columns)
    note = _note(y, genera, min_rows_per_class, min_genera_per_class)
    headline = ISOLATION_FOREST if note else GB
    can_boost = all(len(set(genera[y == k])) >= 2 for k in (0, 1))
    if not can_boost:
        headline = ISOLATION_FOREST
        note = note or "isolation forest is the headline: a class has fewer than 2 genera"

    nan_scores = np.full(len(y), NAN)
    oof = {
        GB: gb_out_of_fold(x_train, y, genera, seed) if can_boost else nan_scores,
        ISOLATION_FOREST: forest_out_of_fold(x_train, y, genera, seed),
    }
    cv: list[dict] = []
    for name in (GB, ISOLATION_FOREST):
        if name == GB and not can_boost:
            cv.append(
                {
                    "model": GB,
                    "unit": "pooled",
                    "source": "",
                    "genus": "",
                    "label": "",
                    "n_rows": len(y),
                    "n_genera": len(set(genera)),
                    "mean_score": NAN,
                    **dict.fromkeys(STAT_COLUMNS, NAN),
                    "headline": "false",
                    "note": "not cross-validated: a class has fewer than 2 genera",
                }
            )
            continue
        cv += _cv_rows(name, y, oof[name], genera, name == headline, note, n_boot, rng)
        cv += _source_rows(name, y, oof[name], genera, sources, name == headline, n_boot, rng)

    ablation: list[dict] = []
    if can_boost:
        wide = (*columns, *features.INTRINSIC)
        wide_oof = gb_out_of_fold(_matrix(train_rows, wide), y, genera, seed)
        base = next(r for r in cv if r["model"] == GB and r["unit"] == "pooled")
        for variant, used, score in (
            ("gb_headline", columns, oof[GB]),
            ("gb_with_intrinsic", wide, wide_oof),
        ):
            stats = base if score is oof[GB] else _stats(y, score, genera, n_boot, rng)
            ablation.append(
                {
                    "variant": variant,
                    "features": " ".join(used),
                    "n_rows": len(y),
                    "n_genera": len(set(genera)),
                    **{name: stats[name] for name in STAT_COLUMNS},
                    "auroc_gap": stats["auroc"] - base["auroc"],
                    "auprc_gap": stats["auprc"] - base["auprc"],
                }
            )

    forest = _fit_forest(x_train[y == 0], seed)
    score_if = forest(x_all)
    final = None
    if can_boost:
        final = _boosting(seed).fit(x_train, y)
        score_gb = final.predict_proba(x_all)[:, 1]
    else:
        score_gb = np.full(len(rows), NAN)
    kind = ["final"] * len(rows)
    position = {id(r): i for i, r in enumerate(rows)}
    for j, r in enumerate(train_rows):
        i = position[id(r)]
        if np.isfinite(oof[headline][j]):
            kind[i] = "oof"
        if np.isfinite(oof[GB][j]):
            score_gb[i] = oof[GB][j]
        if np.isfinite(oof[ISOLATION_FOREST][j]):
            score_if[i] = oof[ISOLATION_FOREST][j]
    chosen = score_gb if headline == GB else score_if
    scores = [
        {
            **{k: r[k] for k in ("cohort", "locus_id", "genus", "role", "split", "label")},
            "score_gb": float(score_gb[i]),
            "score_if": float(score_if[i]),
            "score": float(chosen[i]),
            "score_kind": kind[i],
        }
        for i, r in enumerate(rows)
    ]

    shap_rows: list[dict] = []
    summary: list[dict] = []
    if final is not None:
        contributions = _shap_values(final, x_all)
        shap_rows = [
            {
                "cohort": r["cohort"],
                "locus_id": r["locus_id"],
                **{f"shap_{c}": float(contributions[i, j]) for j, c in enumerate(columns)},
            }
            for i, r in enumerate(rows)
        ]
        means = np.abs(contributions).mean(axis=0)
        order = sorted(range(len(columns)), key=lambda j: (-means[j], columns[j]))
        summary = [
            {"feature": columns[j], "mean_abs_shap": float(means[j]), "rank": rank + 1}
            for rank, j in enumerate(order)
        ]

    oof_scores = oof[headline]
    finite = np.isfinite(oof_scores)
    threshold = _youden(y[finite], oof_scores[finite]) if len(set(y[finite])) == 2 else NAN
    return Result(
        cv, scores, shap_rows, summary, genus_calls(scores, threshold, headline), ablation, headline
    )


def genus_calls(scores: list[dict], threshold: float, model: str) -> list[dict]:
    """Per cohort, genus, role and split: the median score of its loci, flagged above
    ``threshold``."""
    grouped: dict[tuple, list[float]] = defaultdict(list)
    for row in scores:
        if row["genus"] and math.isfinite(row["score"]):
            grouped[(row["cohort"], row["genus"], row["role"], row["split"])].append(row["score"])
    out = []
    for (cohort, genus, role, split), values in sorted(grouped.items()):
        median = float(np.median(values))
        out.append(
            {
                "cohort": cohort,
                "genus": genus,
                "role": role,
                "split": split,
                "n_loci": len(values),
                "median_score": median,
                "threshold": threshold,
                "flagged": "NA" if math.isnan(threshold) else str(median > threshold).lower(),
                "model": model,
            }
        )
    return out
