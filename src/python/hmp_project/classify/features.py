"""One feature row per cohort and locus, built from the entropy stage's tables.

Inputs are ``locus-entropy.tsv`` (the rows with ``binned`` false), ``sample-locus-entropy.tsv``,
``stutter-profile.tsv``, the panel, ``samples.tsv`` and ``spike-labels.tsv``. Only non-shared
loci are used. Each row gets a ``split``, which says how the model treats it:

- ``train``: a spike cohort at a ``kit`` locus (``label`` 1) or an HMP cohort at a ``target``
  locus (``label`` 0); the classes are those of :func:`hmp_project.entropy.hypotheses.classify`,
  so H1 and the classifier agree.
- ``salter_kit``: a ``salter:<kit>`` cohort at a ``kit`` locus, the real contaminants.
- ``salter_bongori``: a ``salter:<kit>`` cohort at a ``bongori`` locus, the clonal culture.
- ``hmp_other``: an HMP cohort at any other role, scored for the transfer test.

Only measurable rows are kept: a cohort and locus with at least ``entropy.params.MIN_SAMPLES``
eligible samples, the condition under which ``locus-entropy.tsv`` has between-sample metrics
and the H1 headline uses the row. Rows below it are not trained on or scored.

Features:

- TR diversity: ``within_median``, ``within_excess``, ``jsd_excess``, ``p_perm``,
  ``modal_entropy``, ``log_median_depth``, ``n_samples`` and ``motif_length``. ``within_excess``
  is the median over the cohort's samples of the stutter-null excess that
  :func:`hmp_project.entropy.stutter.add_within_excess` gives each sample-locus row, the same
  quantity as ``entropy.analysis.with_within_excess`` but computed from the written
  sample-locus table, so the allele tables are not needed.
- Batch: over every sample of one source (HMP, Salter, or spike at one depth) that has the
  locus, with the batch being the HMP ``center``, the Salter ``kit`` or the spike ``batch``.
  ``batch_top_share`` is the share of the locus's fragments in its top batch. ``batch_eta2``
  is the share of the variance of the per-sample modal allele that batch explains, over the
  samples with at least ``entropy.params.MIN_READS`` fragments; it is ``NA`` with fewer than
  two such batches and ``0`` when every modal allele is the same.
- Intrinsic: ``purity``, ``rep_over_motif`` and ``motif_gc``, from the panel. They stay out of
  the headline model because the kit and target genera are disjoint, so they identify genus.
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

TR_DIVERSITY = (
    "within_median",
    "within_excess",
    "jsd_excess",
    "p_perm",
    "modal_entropy",
    "log_median_depth",
    "n_samples",
    "motif_length",
)
BATCH = ("batch_top_share", "batch_eta2")
INTRINSIC = ("purity", "rep_over_motif", "motif_gc")
#: The headline model's features.
HEADLINE = TR_DIVERSITY + BATCH
COLUMNS = ("cohort", "locus_id", "genus", "role", "split", "label", *HEADLINE, *INTRINSIC)

#: ``salter:all`` and the blanks repeat the per-kit rows or have no class.
SKIPPED_COHORTS = ("salter:all", "water")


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
    """``purity``, ``rep_over_motif`` and ``motif_gc`` per locus of ``tr-panel.tsv``."""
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
        }
    return out


def _membership(
    name: str, meta: Mapping[str, Mapping[str, str]], spike: Mapping[str, Mapping]
) -> tuple[tuple[str, ...], tuple[str, str] | None]:
    """A sample's cohorts, and its ``(group, batch)`` for the batch features (or ``None``)."""
    if name in spike:
        entry = spike[name]
        return (f"spike:{entry['batch']}@{entry['depth']}",), (
            f"spike@{entry['depth']}",
            str(entry["batch"]),
        )
    if name not in meta:
        raise ValueError(f"{name} is in the sample-locus table but not in samples.tsv or labels")
    row = meta[name]
    cohorts = tables.cohorts_of(row)
    if row["source"] == "hmp":
        return cohorts, ("hmp", row["center"])
    return cohorts, (("salter", row["kit"]) if row["kit"] else None)


def _eta2(by_batch: Mapping[str, list[int]]) -> float:
    groups = [np.array(v, dtype=float) for v in by_batch.values() if v]
    if len(groups) < 2:
        return NAN
    everything = np.concatenate(groups)
    total = float(((everything - everything.mean()) ** 2).sum())
    if total == 0:
        return 0.0
    between = sum(len(g) * (g.mean() - everything.mean()) ** 2 for g in groups)
    return float(between / total)


def _batch_features(
    sample_rows: list[dict], membership: Mapping[str, tuple]
) -> dict[tuple[str, str], dict[str, float]]:
    """``{(group, locus): {batch_top_share, batch_eta2}}``."""
    fragments: dict[tuple[str, str], dict[str, int]] = defaultdict(lambda: defaultdict(int))
    modes: dict[tuple[str, str], dict[str, list[int]]] = defaultdict(lambda: defaultdict(list))
    for row in sample_rows:
        keyed = membership[row["sample"]][1]
        if keyed is None or row["contaminant"] == "false":
            continue
        group, batch = keyed
        key = (group, row["locus_id"])
        reads = int(row["reads"])
        fragments[key][batch] += reads
        if reads >= params.MIN_READS:
            modes[key][batch].append(int(row["modal_allele"]))
    out = {}
    for key, by_batch in fragments.items():
        total = sum(by_batch.values())
        out[key] = {
            "batch_top_share": max(by_batch.values()) / total if total else NAN,
            "batch_eta2": _eta2(modes.get(key, {})),
        }
    return out


def _split(row: Mapping) -> tuple[str, int | None] | None:
    cohort = str(row["cohort"])
    kind = hypotheses.classify(row)
    if kind == "genuine":
        return "train", 0
    if kind == "contaminant":
        return ("train", 1) if cohort.startswith("spike:") else ("salter_kit", None)
    if kind == "control":
        return "salter_bongori", None
    if cohort.startswith("hmp:") and str(row["shared"]).lower() != "true" and row["genus"]:
        return "hmp_other", None
    return None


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
            for cohort in membership[row["sample"]][0]:
                by_cohort[(cohort, row["locus_id"])].append(value)
    batch = _batch_features(sample_rows, membership)
    group_of = {
        cohort: keyed[0] for cohorts, keyed in membership.values() if keyed for cohort in cohorts
    }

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
        depth = float(row["median_depth"])
        group = group_of.get(cohort)
        out.append(
            {
                "cohort": cohort,
                "locus_id": locus,
                "genus": row["genus"],
                "role": row["role"],
                "split": assigned[0],
                "label": "" if assigned[1] is None else assigned[1],
                "within_median": row["within_median"],
                "within_excess": float(np.median(values)) if values else NAN,
                "jsd_excess": row["jsd_excess"],
                "p_perm": row["p_perm"],
                "modal_entropy": row["modal_entropy"],
                "log_median_depth": math.log(depth) if depth > 0 else NAN,
                "n_samples": row["n_samples"],
                "motif_length": row["motif_length"],
                **{name: batch.get((group, locus), {}).get(name, NAN) for name in BATCH},
                **intrinsics[locus],
            }
        )
    return sorted(out, key=lambda r: (r["cohort"], r["locus_id"]))


def read_features(path: Path) -> list[dict]:
    """The rows of a ``features.tsv``: numbers for the features, ``label`` an int or ``None``."""
    rows = []
    for row in _rows(path):
        for name in (*HEADLINE, *INTRINSIC):
            row[name] = NAN if row[name] == "NA" else float(row[name])
        row["label"] = int(row["label"]) if row["label"] != "" else None
        rows.append(row)
    return rows


def write_features(path: Path, rows: list[dict]) -> int:
    return tables.write_tsv(path, COLUMNS, rows)
