"""The panel table of ``explore``: one row per selected panel locus with its class and
intrinsic features.

The class follows :func:`hmp_project.entropy.hypotheses.classify`, so the exploratory tables
use the same rule as H1: a ``kit`` locus is a ``contaminant``, a ``target`` locus is
``genuine``, and every other role (``bongori``) and every shared locus is left out. A locus
with several member rows takes the first member's values, as
:func:`hmp_project.classify.features.read_intrinsics` does.

Columns of ``explore-panel.tsv``: ``locus_id``, ``genus``, ``role``, ``class``,
``rep_length``, ``motif_length``, ``purity``, ``rep_over_motif``, ``motif_gc`` and
``n_calls`` (the calls that made the locus, ``NA`` when the panel has no such column).
"""

from __future__ import annotations

import csv
from collections.abc import Mapping
from pathlib import Path

from hmp_project.classify.features import read_intrinsics
from hmp_project.entropy import hypotheses, tables

NAN = float("nan")

#: The panel's own features, the ones every source can be compared on.
INTRINSIC_FEATURES = ("rep_length", "motif_length", "purity", "rep_over_motif", "motif_gc")
COLUMNS = ("locus_id", "genus", "role", "class", *INTRINSIC_FEATURES, "n_calls")


def locus_class(info: tables.PanelLocus) -> str | None:
    """``contaminant`` for a kit locus, ``genuine`` for a target locus, else ``None``.

    Asked of :func:`hypotheses.classify` with the cohort a locus of that role is classed in
    (a Salter kit cohort, an HMP cohort), so there is one rule.
    """
    cohort = "salter:panel" if info.role == "kit" else "hmp:panel"
    return hypotheses.classify(
        {"cohort": cohort, "shared": info.shared, "genus": info.genus, "role": info.role}
    )


def _first_members(path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            out.setdefault(row["locus_id"], row)
    return out


def _number(text: str | None) -> float:
    return NAN if text in (None, "", "NA") else float(text)


def panel_features(path: Path) -> dict[str, dict[str, float]]:
    """:data:`INTRINSIC_FEATURES` and ``n_calls`` per locus of ``tr-panel.tsv``."""
    intrinsics = read_intrinsics(path)
    members = _first_members(path)
    return {
        locus: {
            **values,
            "rep_length": _number(members[locus]["rep_length"]),
            "n_calls": _number(members[locus].get("n_calls")),
        }
        for locus, values in intrinsics.items()
    }


def panel_rows(
    panel: Mapping[str, tables.PanelLocus], features: Mapping[str, Mapping[str, float]]
) -> list[dict]:
    """The rows of ``explore-panel.tsv`` for the selected, classed loci, sorted by locus."""
    rows = []
    for locus, info in sorted(tables.selected_loci(panel).items()):
        kind = locus_class(info)
        if kind is None or locus not in features:
            continue
        rows.append(
            {
                "locus_id": locus,
                "genus": info.genus,
                "role": info.role,
                "class": kind,
                **{name: features[locus][name] for name in (*INTRINSIC_FEATURES, "n_calls")},
            }
        )
    return rows
