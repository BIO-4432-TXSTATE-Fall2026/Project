"""The Salter abundance matrix for decontam, and the comparison of its calls with ours.

:func:`abundance` sums each Salter run's spanning fragments per genus over the non-shared panel
loci, and pairs it with the run's ``input_cells``. Only runs with an ``input_cells`` value
are kept: the others (the water blank, and any dilution step ``salter-concentration.tsv`` does
not list) are named in a trailing comment row of the matrix, which starts with ``#``.

:func:`compare` scores decontam's per-genus calls (``decontam.tsv``, with ``genus``,
``contaminant`` and ``mode`` of ``pooled`` or ``batch``) and our Salter genus calls against the
truth: a ``kit`` genus is a contaminant, a ``bongori`` genus is the cultured organism and not
one, and any other genus is unlabelled and reported only. A clonality-based classifier is
expected to flag the pure culture, so the ``classify`` rows give that genus the truth
``clone`` and leave it out of their ``tp``, ``fp``, ``tn`` and ``fn``; the decontam rows count
it as a control. Our call on a genus is flagged in any ``salter:`` cohort, ``salter:all``
included; a genus a method did not test, or whose decontam call is ``NA``, counts as not
called. There are only a handful of labelled genera, so ``n_contaminant`` and ``n_control``
are in every method row.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from collections.abc import Mapping
from pathlib import Path

from hmp_project.entropy import tables

CONCENTRATION_COLUMNS = ("run", "kit", "input_cells")
BASELINE_COLUMNS = (
    "row_type",
    "method",
    "genus",
    "truth",
    "called",
    "score",
    "n_contaminant",
    "n_control",
    "tp",
    "fp",
    "tn",
    "fn",
    "sensitivity",
    "specificity",
)
NAN = float("nan")
METHODS = ("decontam_pooled", "decontam_batch", "classify")


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))


def abundance(
    alleles: Path,
    panel: Mapping[str, tables.PanelLocus],
    samples: Path,
    concentration: Path,
) -> tuple[list[str], list[dict], list[dict], list[str]]:
    """``(genera, matrix rows, concentration rows, dropped runs)``.

    Matrix rows hold ``run`` and a fragment count per genus; genera with no fragments in any
    kept run are left out.
    """
    meta = tables.read_sample_table(samples)
    salter = sorted(name for name, row in meta.items() if row["source"] == "salter")
    cells = {row["run"]: row for row in _rows(concentration)}
    kept = [r for r in salter if cells.get(r, {}).get("input_cells", "").strip()]
    dropped = [r for r in salter if r not in kept]
    counts: dict[str, dict[str, int]] = {run: defaultdict(int) for run in kept}
    for row in _rows(alleles):
        run = row["sample"]
        if run not in counts:
            continue
        locus = row["locus_id"]
        if locus not in panel:
            raise ValueError(f"{locus} is not in the panel")
        if panel[locus].shared or not panel[locus].selected:
            continue
        counts[run][panel[locus].genus] += int(row["reads"])
    genera = sorted({g for per_run in counts.values() for g, n in per_run.items() if n > 0})
    matrix = [{"run": run, **{g: counts[run][g] for g in genera}} for run in kept]
    used = [
        {"run": run, "kit": meta[run]["kit"], "input_cells": cells[run]["input_cells"].strip()}
        for run in kept
    ]
    return genera, matrix, used, dropped


def write_abundance(path: Path, genera: list[str], matrix: list[dict], dropped: list[str]) -> int:
    n = tables.write_tsv(path, ("run", *genera), matrix)
    with path.open("a", newline="") as f:
        f.write("# dropped (no input_cells): " + ",".join(dropped) + "\n")
    return n


def _truth(panel: Mapping[str, tables.PanelLocus]) -> dict[str, str]:
    roles: dict[str, str] = {}
    for info in panel.values():
        if info.genus:
            roles.setdefault(info.genus, info.role)
    return {
        genus: {"kit": "contaminant", "bongori": "control"}.get(role, "unlabelled")
        for genus, role in roles.items()
    }


def _method_truth(truth: Mapping[str, str], method: str) -> dict[str, str]:
    """A clonality-based classifier is expected to flag the pure culture, so for ``classify``
    it is a ``clone``, which no count uses."""
    if method != "classify":
        return dict(truth)
    return {g: "clone" if t == "control" else t for g, t in truth.items()}


def _is_true(value: str) -> bool:
    return value.strip().lower() == "true"


def compare(
    decontam: Path, genus_calls: Path, panel: Mapping[str, tables.PanelLocus]
) -> list[dict]:
    """The per-genus rows (``row_type`` ``genus``) and per-method rows (``method``)."""
    truth = _truth(panel)
    called: dict[str, dict[str, bool]] = {m: {} for m in METHODS}
    score: dict[str, dict[str, float]] = {m: {} for m in METHODS}
    for row in _rows(decontam):
        method = f"decontam_{row['mode']}"
        if method not in called:
            raise ValueError(f"unknown decontam mode {row['mode']!r}")
        called[method][row["genus"]] = _is_true(row["contaminant"])
        score[method][row["genus"]] = NAN if row["p"] in ("", "NA") else float(row["p"])
    medians: dict[str, list[float]] = defaultdict(list)
    for row in _rows(genus_calls):
        if row["cohort"].startswith("salter:"):
            genus = row["genus"]
            called["classify"][genus] = called["classify"].get(genus, False) or _is_true(
                row["flagged"]
            )
            medians[genus].append(float(row["median_score"]))
    for genus, values in medians.items():
        score["classify"][genus] = max(values)
    genera = sorted({g for m in METHODS for g in called[m]})
    out = []
    for method in METHODS:
        for genus in genera:
            out.append(
                {
                    "row_type": "genus",
                    "method": method,
                    "genus": genus,
                    "truth": _method_truth(truth, method).get(genus, "unlabelled"),
                    "called": "NA"
                    if genus not in called[method]
                    else str(called[method][genus]).lower(),
                    "score": score[method].get(genus, NAN),
                }
            )
    for method in METHODS:
        labels = _method_truth(truth, method)
        n_pos = sum(labels.get(g) == "contaminant" for g in genera)
        n_neg = sum(labels.get(g) == "control" for g in genera)
        calls = {g: called[method].get(g, False) for g in genera}
        tp = sum(calls[g] for g in genera if labels.get(g) == "contaminant")
        fp = sum(calls[g] for g in genera if labels.get(g) == "control")
        fn = n_pos - tp
        tn = n_neg - fp
        out.append(
            {
                "row_type": "method",
                "method": method,
                "genus": "",
                "truth": "",
                "called": "",
                "score": NAN,
                "n_contaminant": n_pos,
                "n_control": n_neg,
                "tp": tp,
                "fp": fp,
                "tn": tn,
                "fn": fn,
                "sensitivity": tp / n_pos if n_pos else NAN,
                "specificity": tn / n_neg if n_neg else NAN,
            }
        )
    blank = dict.fromkeys(BASELINE_COLUMNS, "")
    return [{**blank, **row} for row in out]
