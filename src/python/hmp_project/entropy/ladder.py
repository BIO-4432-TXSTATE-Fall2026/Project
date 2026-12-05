"""The real-read mixing ladder: ``locus-entropy.tsv`` to ``ladder.tsv``.

A ladder sample is a host with real isolate reads mixed in at a nominal depth; its cohort is
``ladder:<arm>@<depth>`` (arms ``shared_single``, ``shared_mix``, ``per_host`` and
``no_spike``). Every ladder cohort is scored on the same loci (see
:func:`hmp_project.entropy.tables.ladder_loci`), so the rows of one ``loci`` and ``binned``
group are comparable across arms and depths.

Rows of ``ladder.tsv`` (columns in :data:`COLUMNS`):

- ``arm``: one per spiked arm, depth, ``loci`` (``selected`` is every locus of the table,
  ``polymorphic`` those whose ``poly_status`` is ``polymorphic``) and ``binned``.
  ``n_loci`` counts the locus rows, ``n_measurable`` those with a ``jsd_excess`` and a
  ``p_perm`` (not NA), ``n_informative`` the measurable loci with ``jsd_obs > 0`` (more than
  one allele across the cohort's pooled reads; a single-allele locus ties every shuffle, so
  its ``p_perm`` is 1 and it says nothing about sharing), ``median_reads`` is the median over
  all locus rows of the ``reads`` column, ``median_jsd_excess`` and the ``within`` medians are
  over the measurable (finite) loci, ``median_informative_excess`` is the median
  ``jsd_excess`` over the informative loci, ``frac_p05`` is the fraction of measurable loci
  with ``p_perm < 0.05`` and ``p_acat`` is the Cauchy combination (:func:`acat`, with the
  permutation resolution ``n_perm``) of the informative loci's ``p_perm`` only.
- ``contrast``: ``per_host`` (``arm``) against each other arm (``arm_b``) at one depth, with
  ``no_spike`` (depth 0) contrasted at every depth. ``u`` and ``p`` are a one-sided
  Mann-Whitney test of per-locus ``jsd_excess`` (``per_host`` greater); ``auc`` is P(per_host
  > other) with a seeded bootstrap 95% interval over loci, as in
  :func:`hmp_project.entropy.hypotheses.headline`.
- ``background``: the ``no_spike`` arm's coverage of the ladder loci, with the same columns as
  an ``arm`` row.

Not applicable cells are empty; a statistic that cannot be computed is ``NA``.

The pass and fail criteria are not in this code. They are parameters frozen in
``docs/protocol-v2.md``. The recommended criterion is the lowest depth at which ``per_host``
is rejected (``p_acat < alpha`` and ``median_informative_excess > min_excess``) while
``shared_mix`` and ``shared_single`` are not.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

from hmp_project.entropy.params import N_PERM
from hmp_project.entropy.tables import LADDER_COHORT_PREFIX, NO_SPIKE, POLYMORPHIC

COLUMNS = (
    "analysis",
    "arm",
    "arm_b",
    "depth",
    "loci",
    "binned",
    "n_loci",
    "n_measurable",
    "n_informative",
    "median_reads",
    "median_jsd_excess",
    "median_informative_excess",
    "frac_p05",
    "p_acat",
    "median_within_median",
    "median_within_excess",
    "auc",
    "auc_lo",
    "auc_hi",
    "u",
    "p",
)
FOCAL_ARM = "per_host"
NAN = math.nan


def acat(pvalues: Iterable[float], n_perm: int = N_PERM) -> float:
    """The Cauchy combination of ``pvalues`` with equal weights.

    ``T = mean(tan((0.5 - p) * pi))`` and ``p = 0.5 - arctan(T) / pi``, with each p-value
    capped to ``[1/(n_perm+1), 1 - 1/(n_perm+1)]``, the resolution of an ``n_perm``-shuffle
    permutation p-value (a p of 1 would otherwise add ``-3e14`` and swamp the rest). It stays valid
    under arbitrary dependence between the p-values and is dominated by the smallest. One
    p-value within the cap returns itself; none returns NaN.
    """
    import numpy as np

    floor = 1 / (n_perm + 1)
    p = np.clip(np.asarray(list(pvalues), dtype=float), floor, 1 - floor)
    if p.size == 0:
        return NAN
    statistic = float(np.mean(np.tan((0.5 - p) * np.pi)))
    return float(0.5 - np.arctan(statistic) / np.pi)


def _num(value: object) -> float:
    if value is None or value in ("", "NA"):
        return NAN
    return float(value)


def _finite(values: Iterable[float]) -> list[float]:
    return [v for v in values if math.isfinite(v)]


def _median(values: Sequence[float]) -> float:
    import numpy as np

    return float(np.median(values)) if len(values) else NAN


def _parse_cohort(cohort: str) -> tuple[str, int] | None:
    if not cohort.startswith(LADDER_COHORT_PREFIX):
        return None
    arm, _, depth = cohort.removeprefix(LADDER_COHORT_PREFIX).rpartition("@")
    return arm, int(depth)


def _measurable(rows: Iterable[Mapping]) -> list[Mapping]:
    return [
        r for r in rows if math.isfinite(_num(r["jsd_excess"])) and math.isfinite(_num(r["p_perm"]))
    ]


def _summary(rows: Sequence[Mapping], n_perm: int) -> dict:
    """``n_loci`` to ``median_within_excess`` of :data:`COLUMNS` for one group of locus rows."""
    good = _measurable(rows)
    p = [_num(r["p_perm"]) for r in good]
    informative = [r for r in good if _num(r["jsd_obs"]) > 0]
    return {
        "n_loci": len(rows),
        "n_measurable": len(good),
        "n_informative": len(informative),
        "median_reads": _median([_num(r["reads"]) for r in rows]),
        "median_jsd_excess": _median([_num(r["jsd_excess"]) for r in good]),
        "median_informative_excess": _median([_num(r["jsd_excess"]) for r in informative]),
        "frac_p05": sum(v < 0.05 for v in p) / len(p) if p else NAN,
        "p_acat": acat((_num(r["p_perm"]) for r in informative), n_perm),
        "median_within_median": _median(_finite(_num(r["within_median"]) for r in good)),
        "median_within_excess": _median(_finite(_num(r.get("within_excess")) for r in good)),
    }


def _empty() -> dict:
    return dict.fromkeys(COLUMNS)


def _contrast(focal: Sequence[float], other: Sequence[float], n_boot: int, rng) -> dict[str, float]:
    import numpy as np
    from scipy import stats

    from hmp_project.entropy.hypotheses import auc

    out = {"auc": NAN, "auc_lo": NAN, "auc_hi": NAN, "u": NAN, "p": NAN}
    if not len(focal) or not len(other):
        return out
    a, b = np.asarray(focal, dtype=float), np.asarray(other, dtype=float)
    out["auc"] = auc(a, b)
    if len(a) > 1 and len(b) > 1 and len(np.unique(np.concatenate([a, b]))) > 1:
        test = stats.mannwhitneyu(a, b, alternative="greater")
        out["u"], out["p"] = float(test.statistic), float(test.pvalue)
        boot = [auc(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(n_boot)]
        out["auc_lo"], out["auc_hi"] = (float(x) for x in np.percentile(boot, [2.5, 97.5]))
    return out


def ladder_rows(
    locus_rows: Iterable[Mapping], *, n_boot: int = 2000, seed: int = 0, n_perm: int = N_PERM
) -> list[dict]:
    """The ``arm``, ``contrast`` and ``background`` rows of ``ladder.tsv`` from locus-table
    rows. Rows of other cohorts are ignored. The bootstrap is seeded from ``seed``;
    ``n_perm`` is the permutation count the locus table's ``p_perm`` came from."""
    import numpy as np

    rng = np.random.default_rng(seed)
    cells: dict[tuple[str, int, str, str], list[Mapping]] = defaultdict(list)
    for row in locus_rows:
        parsed = _parse_cohort(row["cohort"])
        if parsed is None:
            continue
        arm, depth = parsed
        cells[(arm, depth, "selected", str(row["binned"]))].append(row)
        if row["poly_status"] == POLYMORPHIC:
            cells[(arm, depth, "polymorphic", str(row["binned"]))].append(row)
    out: list[dict] = []
    for (arm, depth, loci, binned), rows in sorted(cells.items(), key=_cell_order):
        analysis = "background" if arm == NO_SPIKE else "arm"
        out.append(
            {**_empty(), "analysis": analysis, "arm": arm, "depth": depth, "loci": loci}
            | {"binned": binned, **_summary(rows, n_perm)}
        )
    for (arm, depth, loci, binned), rows in sorted(cells.items(), key=_cell_order):
        if arm != FOCAL_ARM:
            continue
        values = [_num(r["jsd_excess"]) for r in _measurable(rows)]
        for other in sorted({k[0] for k in cells} - {FOCAL_ARM}):
            depth_b = 0 if other == NO_SPIKE else depth
            rows_b = cells.get((other, depth_b, loci, binned))
            if rows_b is None:
                continue
            other_values = [_num(r["jsd_excess"]) for r in _measurable(rows_b)]
            out.append(
                {
                    **_empty(),
                    "analysis": "contrast",
                    "arm": arm,
                    "arm_b": other,
                    "depth": depth,
                    "loci": loci,
                    "binned": binned,
                    "n_loci": len(rows),
                    "n_measurable": len(values),
                    **_contrast(values, other_values, n_boot, rng),
                }
            )
    return out


def _cell_order(item: tuple) -> tuple:
    (arm, depth, loci, binned), _ = item
    return (arm == NO_SPIKE, arm, depth, loci, binned)


def read_locus_rows(path: Path) -> list[dict[str, str]]:
    import csv

    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(args: argparse.Namespace) -> None:
    from hmp_project.entropy import tables

    rows = ladder_rows(
        read_locus_rows(args.locus_entropy), n_boot=args.n_boot, seed=args.seed, n_perm=args.n_perm
    )
    if not rows:
        raise SystemExit(f"no ladder cohorts in {args.locus_entropy}")
    n = tables.write_tsv(args.out, COLUMNS, rows)
    print(f"{n} ladder rows -> {args.out}")
