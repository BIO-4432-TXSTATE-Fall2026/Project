"""One feature row per cohort and locus, built from the entropy stage's tables.

Inputs are ``locus-entropy.tsv`` (the rows with ``binned`` false), ``sample-locus-entropy.tsv``,
``stutter-profile.tsv``, the panel, ``samples.tsv`` and ``spike-labels.tsv``. Only non-shared
loci are used. Each row gets a ``split``, which says how the model treats it:

- ``train``: a ``clone:<site>`` cohort at a ``target`` locus (``label`` 1, a real isolate
  clone) or an HMP cohort at a ``target`` locus (``label`` 0). Label 1 also takes the
  ``salter_bongori`` rows under the ``polymorphic`` locus set (see below).
- ``salter_kit``: a ``salter:<kit>`` cohort at a ``kit`` locus, the real contaminants.
- ``salter_bongori``: the ``salter:all`` cohort at a ``bongori`` locus, a real clone. It is
  scored, and :func:`hmp_project.classify.model.train` also trains on it as label 1 when the
  ``polymorphic`` locus set is used.
- ``hmp_other``: an HMP cohort at any other role, scored for the transfer test.

Simulated ``spike:`` cohorts and real-read ``ladder:`` cohorts have no split and are never
trained on or scored here. A spike-in is one genome shared by every host, so its between-sample
diversity is zero by construction and a model trained on it learns how the cohorts were built;
a ladder cohort is a control whose label is the experiment's answer. The classifier is
exploratory under protocol v2. :func:`build_features` raises when a class has no rows.

``poly_status`` is the locus's panel status; ``model.train`` restricts its rows to the
``LOCI`` setting with it.

Only measurable rows are kept: a cohort and locus with at least ``entropy.params.MIN_SAMPLES``
eligible samples, the condition under which ``locus-entropy.tsv`` has between-sample metrics
and the H1 headline uses the row. Rows below it are not trained on or scored.

Features:

- Headline (the model's features): ``within_excess``, ``jsd_excess``, ``p_perm`` and
  ``modal_entropy``, allele-diversity measures taken the same way for every class.
  ``within_excess`` is the median over the cohort's samples of the stutter-null excess that
  :func:`hmp_project.entropy.stutter.add_within_excess` gives each sample-locus row, the same
  quantity as ``entropy.analysis.with_within_excess`` but computed from the written
  sample-locus table, so the allele tables are not needed.
- Intrinsic: ``purity``, ``rep_over_motif``, ``motif_gc`` and ``motif_length``, from the
  panel. They stay out of the headline model because the kit and target genera are disjoint,
  so they identify genus; only the ablation uses them.
- ``log_fragments``: the log of the mean fragments per eligible sample (``reads`` over
  ``n_samples``). It is reported, not modelled, because the depth of a cohort is set by how
  it was built.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from collections.abc import Mapping
from pathlib import Path

import numpy as np

from hmp_project.entropy import hypotheses, params, stutter, tables

NAN = float("nan")

#: The headline model's features.
HEADLINE = ("within_excess", "jsd_excess", "p_perm", "modal_entropy")
#: Panel features, used only by the ablation.
INTRINSIC = ("purity", "rep_over_motif", "motif_gc", "motif_length")
COLUMNS = (
    "cohort",
    "locus_id",
    "genus",
    "role",
    "poly_status",
    "split",
    "label",
    "log_fragments",
    *HEADLINE,
    *INTRINSIC,
)

#: The sources of label-1 rows, as :func:`source_of` names them.
SOURCES = ("isolate", "salter_bongori")

#: Blanks have no class.
SKIPPED_COHORTS = ("water",)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_sample_locus_table(path: Path) -> list[dict[str, str]]:
    """The rows of a ``sample-locus-entropy.tsv``, with the entropy estimates as numbers."""
    rows = _rows(path)
    for row in rows:
        for name in ("plugin", "miller_madow", "chao_shen"):
            row[name] = NAN if row[name] == "NA" else float(row[name])
    return rows


def read_intrinsics(path: Path) -> dict[str, dict[str, float]]:
    """The :data:`INTRINSIC` features per locus of ``tr-panel.tsv``."""
    out: dict[str, dict[str, float]] = {}
    for row in _rows(path):
        if row["locus_id"] in out:
            continue
        motif_length = int(row["motif_length"])
        motif = row["motif"].upper()
        out[row["locus_id"]] = {
            "purity": float(row["purity"]),
            "rep_over_motif": float(row["rep_length"]) / motif_length,
            "motif_gc": sum(base in "GC" for base in motif) / len(motif) if motif else NAN,
            "motif_length": float(motif_length),
        }
    return out


def _membership(
    name: str, meta: Mapping[str, Mapping[str, str]], spike: Mapping[str, Mapping]
) -> tuple[str, ...]:
    """A sample's cohorts.

    A real-read ladder sample, ``<host>+ladder-<arm>@<D>``, is in neither ``samples.tsv`` nor
    the spike labels; its cohort ``ladder:<arm>@<D>`` comes from the name, and is never
    trained on or scored (:func:`_split`)."""
    if name in spike:
        entry = spike[name]
        return (f"spike:{entry['batch']}@{entry['depth']}",)
    host, sep, rest = name.partition("+" + tables.LADDER_BATCH_PREFIX)
    if host and sep and "@" in rest:
        return (f"{tables.LADDER_COHORT_PREFIX}{rest}",)
    if name not in meta:
        raise ValueError(f"{name} is in the sample-locus table but not in samples.tsv or labels")
    return tables.cohorts_of(meta[name])


def _split(row: Mapping) -> tuple[str, int | None] | None:
    cohort = str(row["cohort"])
    # Simulated spike-ins and real-read ladder cohorts are never training data: a spike is one
    # genome in every host (zero between-sample diversity by construction), and a ladder
    # cohort is a control whose class is the experiment's answer.
    if cohort.startswith(("spike:", "ladder:")):
        return None
    kind = hypotheses.classify(row)
    if kind == "genuine":
        return "train", 0
    if kind == "isolate":
        return "train", 1
    if kind == "contaminant":
        return "salter_kit", None
    if kind == "control":
        return "salter_bongori", None
    if cohort.startswith("hmp:") and str(row["shared"]).lower() != "true" and row["genus"]:
        return "hmp_other", None
    return None


def source_of(row: Mapping) -> str | None:
    """Where a label-1 candidate row comes from (:data:`SOURCES`): a ``clone:`` cohort
    (``isolate``) or the ``salter_bongori`` split; ``None`` for the rest."""
    cohort = str(row["cohort"])
    if cohort.startswith("clone:"):
        return "isolate"
    return "salter_bongori" if row["split"] == "salter_bongori" else None


def build_features(
    locus_rows: list[dict],
    sample_rows: list[dict],
    profile: stutter.StutterProfile,
    panel: Mapping[str, tables.PanelLocus],
    meta: Mapping[str, Mapping[str, str]],
    spike: Mapping[str, Mapping],
    intrinsics: Mapping[str, Mapping[str, float]],
    *,
    n_sim: int,
    rng: np.random.Generator,
) -> list[dict]:
    """The feature rows (:data:`COLUMNS`), sorted by cohort and locus.

    ``locus_rows`` are as :func:`hmp_project.entropy.analysis.read_locus_table` reads them;
    ``sample_rows`` are the rows of ``sample-locus-entropy.tsv``; ``meta`` is ``samples.tsv``
    and ``spike`` is :func:`hmp_project.entropy.tables.read_labels`.
    """
    membership = {
        name: _membership(name, meta, spike) for name in {r["sample"] for r in sample_rows}
    }
    motifs = {locus: info.motif_length for locus, info in panel.items()}
    excess = {
        (r["sample"], r["locus_id"]): r["within_excess"]
        for r in stutter.add_within_excess(sample_rows, profile, motifs, n_sim=n_sim, rng=rng)
    }
    by_cohort: dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in sample_rows:
        if row["contaminant"] == "false":
            continue
        value = excess[(row["sample"], row["locus_id"])]
        if math.isfinite(value):
            for cohort in membership[row["sample"]]:
                by_cohort[(cohort, row["locus_id"])].append(value)

    out = []
    for row in locus_rows:
        if row["binned"] != "false" or row["cohort"] in SKIPPED_COHORTS:
            continue
        if not row["n_samples"] >= params.MIN_SAMPLES:
            continue
        assigned = _split(row)
        if assigned is None:
            continue
        locus, cohort = row["locus_id"], row["cohort"]
        values = by_cohort.get((cohort, locus), [])
        fragments = row["reads"] / row["n_samples"]
        out.append(
            {
                "cohort": cohort,
                "locus_id": locus,
                "genus": row["genus"],
                "role": row["role"],
                "poly_status": row["poly_status"],
                "split": assigned[0],
                "label": "" if assigned[1] is None else assigned[1],
                "log_fragments": math.log(fragments) if fragments > 0 else NAN,
                "within_excess": float(np.median(values)) if values else NAN,
                "jsd_excess": row["jsd_excess"],
                "p_perm": row["p_perm"],
                "modal_entropy": row["modal_entropy"],
                **intrinsics[locus],
            }
        )
    _require_both_classes(out)
    return sorted(out, key=lambda r: (r["cohort"], r["locus_id"]))


def _require_both_classes(rows: list[dict]) -> None:
    """Raise when a class has no rows: label 0 is the HMP target rows, label 1 the real clones
    (``clone:`` rows and the ``salter_bongori`` rows)."""
    genuine = sum(r["split"] == "train" and r["label"] == 0 for r in rows)
    clones = sum(
        (r["split"] == "train" and r["label"] == 1) or r["split"] == "salter_bongori" for r in rows
    )
    for name, n, need in (
        ("label 0", genuine, "measurable HMP target loci"),
        (
            "label 1",
            clones,
            "measurable clone: or salter_bongori loci; spike: and ladder: are not trained on",
        ),
    ):
        if n == 0:
            raise ValueError(f"no {name} training rows: need {need}")


def read_features(path: Path) -> list[dict]:
    """The rows of a ``features.tsv``: numbers for the features, ``label`` an int or ``None``."""
    rows = []
    for row in _rows(path):
        for name in ("log_fragments", *HEADLINE, *INTRINSIC):
            row[name] = NAN if row[name] == "NA" else float(row[name])
        row["label"] = int(row["label"]) if row["label"] != "" else None
        rows.append(row)
    return rows


def write_features(path: Path, rows: list[dict]) -> int:
    return tables.write_tsv(path, COLUMNS, rows)
