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
  ``p_perm`` (not NA), ``median_reads`` is the median over all locus rows of the ``reads``
  column, ``median_jsd_excess`` and the ``within`` medians are over the measurable (finite)
  loci, ``frac_p05`` is the fraction of measurable loci with ``p_perm < 0.05`` and ``p_acat``
  is the Cauchy combination (:func:`acat`) of their ``p_perm``.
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
is rejected (``p_acat < alpha`` and median ``jsd_excess > 0``) while ``shared_mix`` is not.
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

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
    "median_reads",
    "median_jsd_excess",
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
_P_CLIP = 1e-15


def acat(pvalues: Iterable[float]) -> float:
    """The Cauchy combination of ``pvalues`` with equal weights.

    ``T = mean(tan((0.5 - p) * pi))`` and ``p = 0.5 - arctan(T) / pi``, with each p-value
    clipped to ``[1e-15, 1 - 1e-15]``. It stays valid under arbitrary dependence between the
    p-values and is dominated by the smallest. One p-value returns itself; none returns NaN.
    """
    import numpy as np

    p = np.clip(np.asarray(list(pvalues), dtype=float), _P_CLIP, 1 - _P_CLIP)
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


def _summary(rows: Sequence[Mapping]) -> dict:
    """``n_loci`` to ``median_within_excess`` of :data:`COLUMNS` for one group of locus rows."""
    good = _measurable(rows)
    p = [_num(r["p_perm"]) for r in good]
    return {
        "n_loci": len(rows),
        "n_measurable": len(good),
        "median_reads": _median([_num(r["reads"]) for r in rows]),
        "median_jsd_excess": _median([_num(r["jsd_excess"]) for r in good]),
        "frac_p05": sum(v < 0.05 for v in p) / len(p) if p else NAN,
        "p_acat": acat(p),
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


def ladder_rows(locus_rows: Iterable[Mapping], *, n_boot: int = 2000, seed: int = 0) -> list[dict]:
    """The ``arm``, ``contrast`` and ``background`` rows of ``ladder.tsv`` from locus-table
    rows. Rows of other cohorts are ignored. The bootstrap is seeded from ``seed``."""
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
            | {"binned": binned, **_summary(rows)}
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


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--locus-entropy", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="ladder.tsv")
    parser.add_argument("--n-boot", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=0)


def run(args: argparse.Namespace) -> None:
    from hmp_project.entropy import tables

    rows = ladder_rows(read_locus_rows(args.locus_entropy), n_boot=args.n_boot, seed=args.seed)
    if not rows:
        raise SystemExit(f"no ladder cohorts in {args.locus_entropy}")
    n = tables.write_tsv(args.out, COLUMNS, rows)
    print(f"{n} ladder rows -> {args.out}")
