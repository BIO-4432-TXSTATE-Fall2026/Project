"""The transfer test: do the HMP genus scores line up with Gihawi's labels?

``data/derived/gihawi-labels.tsv`` gives a ``label`` (``inflated``, ``concordant`` or
``deflated``) per genus and cancer. The test reads the median locus score of every HMP cohort's
genus from ``genus-calls.tsv`` and reports it beside each overlapping label. This is a
should-not-flag sanity check, not validation: the labels mark taxa that were misclassified
human reads in tumour sequencing data, not reagent contaminants, and those genera are present
in HMP oral samples, so the correct outcome is that they are not flagged. Only genera with
plaque reads and panel loci overlap.

The summary row compares genera, not genus-cancer pairs: a genus is ``inflated`` when any of
its labels is, and ``other`` (concordant or deflated) otherwise. It holds the genus count of
each side, their median scores and a two-sided Mann-Whitney p-value, over each genus's median
across HMP cohorts.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np

NAN = float("nan")
COLUMNS = (
    "row_type",
    "cohort",
    "genus",
    "cancer",
    "label",
    "n_loci",
    "median_score",
    "flagged",
    "n_inflated",
    "n_other",
    "median_inflated",
    "median_other",
    "u",
    "p",
)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def transfer(genus_calls: Path, labels: Path) -> list[dict]:
    """The per-cohort, genus and cancer rows, then one ``summary`` row."""
    scored: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in _rows(genus_calls):
        if row["cohort"].startswith("hmp:"):
            scored[row["genus"]].append(row)
    blank = dict.fromkeys(COLUMNS, "")
    out = []
    kinds: dict[str, set[str]] = defaultdict(set)
    for row in sorted(_rows(labels), key=lambda r: (r["genus"], r["cancer"])):
        genus = row["genus"]
        kinds[genus].add(row["label"])
        for call in sorted(scored.get(genus, []), key=lambda r: r["cohort"]):
            out.append(
                {
                    **blank,
                    "row_type": "genus",
                    "cohort": call["cohort"],
                    "genus": genus,
                    "cancer": row["cancer"],
                    "label": row["label"],
                    "n_loci": int(call["n_loci"]),
                    "median_score": float(call["median_score"]),
                    "flagged": call["flagged"],
                }
            )
    inflated, other = [], []
    for genus, calls in scored.items():
        if genus in kinds:
            median = float(np.median([float(c["median_score"]) for c in calls]))
            (inflated if "inflated" in kinds[genus] else other).append(median)
    summary = {
        **blank,
        "row_type": "summary",
        "n_inflated": len(inflated),
        "n_other": len(other),
        "median_inflated": float(np.median(inflated)) if inflated else NAN,
        "median_other": float(np.median(other)) if other else NAN,
        "u": NAN,
        "p": NAN,
    }
    if inflated and other:
        from scipy import stats

        test = stats.mannwhitneyu(inflated, other, alternative="two-sided")
        summary["u"], summary["p"] = float(test.statistic), float(test.pvalue)
    return [*out, summary]
