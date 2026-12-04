"""The point table of ``explore``: one row per sample and locus, per source.

Rows come from ``sample-locus-entropy.tsv`` joined to ``samples.tsv`` (or the spike labels),
the cohorts and the panel. Each source stays its own: a row's ``source`` is

- ``hmp``: an ``hmp:<site>`` cohort (class ``genuine`` at target loci);
- ``isolate``: a ``clone:<site>`` cohort (class ``isolate``, a real clone at target loci);
- ``salter``: a ``salter:<kit>`` cohort (class ``contaminant`` at kit loci). ``salter:all`` is
  left out so no row is counted twice, and so is the ``water`` cohort, to which
  :func:`hmp_project.entropy.hypotheses.classify` gives no class;
- ``spike``: a ``spike:<batch>@<depth>`` cohort (class ``contaminant`` at kit loci). Only the
  loci the spike put reads on are kept, not the host's background at the other loci.

``by_construction`` is 1 for ``spike`` rows, whose class is a property of the simulation, and
0 for the rest.

Each cohort is capped at ``max_per_cohort`` rows by a subsample seeded from the seed and the
cohort name, so a rerun, or a change to another cohort, gives the same rows.

``within_null`` is the stutter null of :func:`hmp_project.entropy.stutter.simulate_within_null`
at the row's ``reads``, motif length and modal allele's length bin, as
:func:`~hmp_project.entropy.stutter.add_within_excess` computes it (cached by that triple),
``NA`` below
``entropy.params.MIN_READS`` fragments or without a profile; ``within_excess`` is
``chao_shen_units - within_null``.

Columns: ``source``, ``class``, ``by_construction``, ``cohort``, ``genus``, ``locus_id``,
``sample``, ``depth``, ``reads``, ``modal_allele``, ``rep_length``, ``motif_length``,
``purity``, ``rep_over_motif``, ``motif_gc``, ``chao_shen_units``, ``within_null``,
``within_excess``.
"""

from __future__ import annotations

import csv
import zlib
from collections import defaultdict
from collections.abc import Iterable, Mapping
from pathlib import Path

import numpy as np

from hmp_project.entropy import hypotheses, params, stutter, tables
from hmp_project.explore.panel import INTRINSIC_FEATURES

NAN = float("nan")
N_SIM = 200
POINT_SOURCES = ("hmp", "isolate", "salter", "spike")
_SOURCE_OF_META = {"hmp": "hmp", "clone": "isolate", "salter": "salter"}
COLUMNS = (
    "source",
    "class",
    "by_construction",
    "cohort",
    "genus",
    "locus_id",
    "sample",
    "depth",
    "reads",
    "modal_allele",
    *INTRINSIC_FEATURES,
    "chao_shen_units",
    "within_null",
    "within_excess",
)


def read_sample_locus(path: Path) -> list[dict[str, str]]:
    """The rows of a ``sample-locus-entropy.tsv`` as text."""
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _number(text: str) -> float:
    return NAN if text in ("", "NA") else float(text)


def locate(
    name: str,
    meta: Mapping[str, Mapping[str, str]],
    spike: Mapping[str, Mapping],
) -> tuple[str, str] | None:
    """``(source, cohort)`` of a sample, or ``None`` if it is unknown, a blank or in
    ``salter:all`` only."""
    if name in spike:
        entry = spike[name]
        return "spike", f"spike:{entry['batch']}@{entry['depth']}"
    if name not in meta:
        return None
    cohorts = [c for c in tables.cohorts_of(meta[name]) if c != "salter:all"]
    source = _SOURCE_OF_META.get(meta[name]["source"])
    if not cohorts or source is None or cohorts[0] == "water":
        return None
    return source, cohorts[0]


def point_rows(
    sample_rows: Iterable[Mapping[str, str]],
    panel: Mapping[str, tables.PanelLocus],
    features: Mapping[str, Mapping[str, float]],
    meta: Mapping[str, Mapping[str, str]],
    spike: Mapping[str, Mapping],
) -> list[dict]:
    """Every classed sample-locus row of a selected locus, without the null columns."""
    chosen = tables.selected_loci(panel)
    place: dict[str, tuple[str, str] | None] = {}
    out = []
    for row in sample_rows:
        locus, name = row["locus_id"], row["sample"]
        if locus not in chosen or locus not in features:
            continue
        if name not in place:
            place[name] = locate(name, meta, spike)
        if place[name] is None or row["contaminant"] == "false":
            continue
        source, cohort = place[name]
        info = chosen[locus]
        kind = hypotheses.classify(
            {"cohort": cohort, "shared": info.shared, "genus": info.genus, "role": info.role}
        )
        if kind is None:
            continue
        out.append(
            {
                "source": source,
                "class": kind,
                "by_construction": int(source == "spike"),
                "cohort": cohort,
                "genus": info.genus,
                "locus_id": locus,
                "sample": name,
                "depth": int(row["depth"]),
                "reads": int(row["reads"]),
                "modal_allele": int(row["modal_allele"]),
                **{feature: features[locus][feature] for feature in INTRINSIC_FEATURES},
                "chao_shen_units": _number(row["chao_shen_units"]),
            }
        )
    return out


def cap_per_cohort(rows: list[dict], max_per_cohort: int, seed: int) -> list[dict]:
    """At most ``max_per_cohort`` rows per cohort, a seeded subsample kept in sample and
    locus order."""
    by_cohort: dict[str, list[dict]] = defaultdict(list)
    for row in sorted(rows, key=lambda r: (r["sample"], r["locus_id"])):
        by_cohort[row["cohort"]].append(row)
    out = []
    for cohort in sorted(by_cohort):
        group = by_cohort[cohort]
        if len(group) > max_per_cohort:
            rng = np.random.default_rng([seed, zlib.crc32(cohort.encode())])
            keep = np.sort(rng.choice(len(group), size=max_per_cohort, replace=False))
            group = [group[i] for i in keep]
        out.extend(group)
    return out


def add_within_null(
    rows: list[dict],
    profile: stutter.StutterProfile | None,
    *,
    n_sim: int = N_SIM,
    rng: np.random.Generator,
) -> list[dict]:
    """``rows`` with ``within_null`` and ``within_excess``; ``nan`` without a ``profile``."""
    cache: dict[tuple[int, int], float] = {}
    out = []
    for row in rows:
        null = NAN
        if profile is not None and row["reads"] >= params.MIN_READS:
            modal = int(row["modal_allele"])
            key = (row["reads"], int(row["motif_length"]), stutter.length_bin(modal))
            if key not in cache:
                cache[key] = stutter.simulate_within_null(
                    profile, key[0], key[1], n_sim, rng, allele_bp=modal
                )
            null = cache[key]
        out.append({**row, "within_null": null, "within_excess": row["chao_shen_units"] - null})
    return out
