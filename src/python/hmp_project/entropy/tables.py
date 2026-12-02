"""The per-locus and per-sample-locus entropy tables.

Inputs:

- ``alleles.tsv`` (``sample, locus_id, allele_bp, reads``), and optionally the spiked
  ``alleles-spiked.tsv`` with ``spike-labels.tsv`` (``sample, host, batch, depth, locus_id,
  genome, spike_reads, host_reads, panel_member, tier``; a locus is a contaminant in a
  sample when ``spike_reads > 0``, and ``tier`` (``catalog``, ``strain`` or ``species``) says
  how close its genome is to the one the panel was catalogued from).
- ``tr-panel.tsv``, whose ``genera``, ``role``, ``shared`` and ``motif_length`` columns
  describe each locus group.
- ``samples.tsv`` from ``hmp_project samples`` (``sample, source, site, center, kit,
  dilution``) and ``filter-summary.tsv``, whose ``reads_seen`` is a sample's depth.

A sample can belong to several cohorts: ``hmp:<site>``, ``salter:<kit>`` and
``salter:all`` for Salter runs, ``water`` for the Salter blanks, ``clone:<site>`` for the deep
runs of one isolate strain (``site`` is the clone label), ``spike:<batch>@<depth>`` for a
spiked sample. In a spike cohort only the loci the spike contributed to count, and the
locus table's ``tier`` column holds the tier of the genome that contributed each locus (blank
outside spike cohorts).
"""

from __future__ import annotations

import csv
import math
import zlib
from collections import defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

from hmp_project.entropy import depth, estimators
from hmp_project.entropy.decompose import METRIC_COLUMNS, locus_metrics, modal_allele

LOCUS_COLUMNS = (
    "cohort",
    "locus_id",
    "genera",
    "genus",
    "role",
    "shared",
    "motif_length",
    "tier",
    "poly_status",
    "median_depth",
    *METRIC_COLUMNS,
    "binned",
)
SAMPLE_LOCUS_COLUMNS = (
    "sample",
    "locus_id",
    "depth",
    "reads",
    "n_alleles",
    "modal_allele",
    "plugin",
    "miller_madow",
    "chao_shen",
    "chao_shen_units",
    "contaminant",
)
SAMPLE_COLUMNS = ("sample", "source", "site", "center", "kit", "dilution")

Loci = dict[str, dict[int, int]]

_STATUS_RANK = {"polymorphic": 2, "ineligible": 1}
POLYMORPHIC = "polymorphic"
SELECTED_STATUSES = (POLYMORPHIC, "ineligible")

#: Offsets from the modal allele, in motif units, that stay separate alleles in
#: :func:`unit_counts`.
UNIT_OFFSETS = (-2, -1, 0, 1, 2)


@dataclass(frozen=True)
class PanelLocus:
    genera: str
    role: str
    shared: bool
    motif_length: int
    selected: bool = True
    poly_status: str = POLYMORPHIC

    @property
    def genus(self) -> str:
        return "" if self.shared else self.genera


@dataclass(frozen=True)
class Sample:
    """One sample's loci and where it belongs. ``contaminant`` holds the spike loci,
    ``tiers`` maps each of them to its spike tier and ``batch`` is the spike batch; all three
    are ``None`` outside spike samples."""

    name: str
    cohorts: tuple[str, ...]
    depth: int
    loci: Loci = field(compare=False)
    contaminant: frozenset[str] | None = None
    batch: str | None = None
    tiers: Mapping[str, str] | None = field(default=None, compare=False)


def _rows(path: Path) -> Iterable[dict[str, str]]:
    with path.open(newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def read_panel(path: Path) -> dict[str, PanelLocus]:
    """Every locus of ``tr-panel.tsv``. A locus is ``selected`` when one of its member rows
    has a ``poly_status`` of ``polymorphic`` or ``ineligible``; a table without the column
    selects every locus. A locus's ``poly_status`` is ``polymorphic`` when any member row is,
    else ``ineligible`` when any is, else its first member's; a table without the column
    reads as ``polymorphic``. Analyses use :func:`selected_loci` and :func:`restrict`.
    """
    panel: dict[str, PanelLocus] = {}
    for row in _rows(path):
        status = row.get("poly_status", POLYMORPHIC)
        chosen = status in SELECTED_STATUSES
        if row["locus_id"] in panel:
            known = panel[row["locus_id"]]
            if _STATUS_RANK.get(status, 0) > _STATUS_RANK.get(known.poly_status, 0):
                known = replace(known, poly_status=status)
            if chosen and not known.selected:
                known = replace(known, selected=True)
            panel[row["locus_id"]] = known
            continue
        panel[row["locus_id"]] = PanelLocus(
            row["genera"],
            row["role"],
            row["shared"].strip().lower() == "true",
            int(row["motif_length"]),
            chosen,
            status,
        )
    return panel


def selected_loci(panel: Mapping[str, PanelLocus]) -> dict[str, PanelLocus]:
    """The loci of ``panel`` the analyses use."""
    return {locus: info for locus, info in panel.items() if info.selected}


def restrict(samples: Iterable[Sample], panel: Mapping[str, PanelLocus]) -> list[Sample]:
    """``samples`` without the loci ``panel`` lists as not selected. A locus the panel does
    not list at all stays, so :func:`locus_table` can reject it."""

    def keep(locus: str) -> bool:
        return locus not in panel or panel[locus].selected

    return [
        replace(
            sample,
            loci={locus: counts for locus, counts in sample.loci.items() if keep(locus)},
            contaminant=None
            if sample.contaminant is None
            else frozenset(locus for locus in sample.contaminant if keep(locus)),
        )
        for sample in samples
    ]


def read_sample_table(path: Path) -> dict[str, dict[str, str]]:
    return {row["sample"]: row for row in _rows(path)}


def read_depths(path: Path) -> dict[str, int]:
    return {row["sample"]: int(row["reads_seen"]) for row in _rows(path)}


def read_alleles(path: Path) -> dict[str, Loci]:
    samples: dict[str, Loci] = defaultdict(lambda: defaultdict(dict))
    for row in _rows(path):
        samples[row["sample"]][row["locus_id"]][int(row["allele_bp"])] = int(row["reads"])
    return samples


def read_labels(path: Path) -> dict[str, dict]:
    """Per spiked sample: ``host``, ``batch``, ``depth``, the ``contaminant`` loci and
    ``tiers``, the ``tier`` of each contaminant locus."""
    info: dict[str, dict] = {}
    for row in _rows(path):
        entry = info.setdefault(
            row["sample"],
            {
                "host": row["host"],
                "batch": row["batch"],
                "depth": int(row["depth"]),
                "contaminant": set(),
                "tiers": {},
            },
        )
        if int(row["spike_reads"]) > 0:
            entry["contaminant"].add(row["locus_id"])
            entry["tiers"][row["locus_id"]] = row["tier"]
    return {name: {**e, "contaminant": frozenset(e["contaminant"])} for name, e in info.items()}


def cohorts_of(meta: Mapping[str, str]) -> tuple[str, ...]:
    """Cohorts of a ``samples.tsv`` row."""
    if meta["source"] == "hmp":
        return (f"hmp:{meta['site']}",)
    if meta["source"] == "clone":
        return (f"clone:{meta['site']}",)
    if not meta["kit"]:
        return ("water",)
    return (f"salter:{meta['kit']}", "salter:all")


def load_samples(
    alleles: Path,
    samples: Path,
    filter_summary: Path,
    spiked: Path | None = None,
    labels: Path | None = None,
) -> list[Sample]:
    """Every sample of ``alleles`` and, with ``spiked`` and ``labels``, of the spike mixes."""
    meta = read_sample_table(samples)
    depths = read_depths(filter_summary)
    out = []
    for name, loci in sorted(read_alleles(alleles).items()):
        if name not in meta:
            raise ValueError(f"{name} is in {alleles} but not in {samples}")
        if name not in depths:
            raise ValueError(f"{name} is in {alleles} but not in {filter_summary}")
        out.append(Sample(name, cohorts_of(meta[name]), depths[name], loci))
    if spiked is not None and labels is not None:
        info = read_labels(labels)
        for name, loci in sorted(read_alleles(spiked).items()):
            if name not in info:
                raise ValueError(f"{name} is in {spiked} but not in {labels}")
            e = info[name]
            cohort = f"spike:{e['batch']}@{e['depth']}"
            out.append(
                Sample(
                    name, (cohort,), int(e["depth"]), loci, e["contaminant"], e["batch"], e["tiers"]
                )
            )
    return out


def cohort_loci(samples: Iterable[Sample]) -> dict[str, dict[str, dict[str, dict[int, int]]]]:
    """``{cohort: {locus: {sample: counts}}}``, spike samples only at their spike loci."""
    grouped: dict[str, dict[str, dict[str, dict[int, int]]]] = defaultdict(
        lambda: defaultdict(dict)
    )
    for sample in samples:
        for locus, counts in sample.loci.items():
            if sample.contaminant is not None and locus not in sample.contaminant:
                continue
            for cohort in sample.cohorts:
                grouped[cohort][locus][sample.name] = counts
    return grouped


def locus_table(
    samples: list[Sample],
    panel: Mapping[str, PanelLocus],
    *,
    bin_stutter: bool = False,
    rng: np.random.Generator | None = None,
    **options,
) -> list[dict]:
    """One row per cohort and panel locus; ``options`` go to :func:`locus_metrics`.

    In a spike cohort ``tier`` is the tier of the locus's contaminant across the cohort's
    samples (``mixed`` if they disagree); elsewhere it is blank.
    """
    rng = rng if rng is not None else np.random.default_rng()
    depth_of = {s.name: s.depth for s in samples}
    tiers_of = {s.name: s.tiers for s in samples}
    rows = []
    for cohort, loci in sorted(cohort_loci(samples).items()):
        for locus, by_sample in sorted(loci.items()):
            if locus not in panel:
                raise ValueError(f"{locus} is not in the panel")
            info = panel[locus]
            metrics = locus_metrics(
                by_sample,
                motif_length=info.motif_length,
                bin_stutter=bin_stutter,
                rng=rng,
                **options,
            )
            rows.append(
                {
                    "cohort": cohort,
                    "locus_id": locus,
                    "genera": info.genera,
                    "genus": info.genus,
                    "role": info.role,
                    "shared": str(info.shared).lower(),
                    "motif_length": info.motif_length,
                    "tier": _tier(cohort, locus, by_sample, tiers_of),
                    "poly_status": info.poly_status,
                    "median_depth": float(np.median([depth_of[n] for n in by_sample])),
                    **metrics,
                    "binned": str(bin_stutter).lower(),
                }
            )
    return rows


def _tier(
    cohort: str,
    locus: str,
    by_sample: Iterable[str],
    tiers_of: Mapping[str, Mapping[str, str] | None],
) -> str:
    if not cohort.startswith("spike:"):
        return ""
    found = {tiers[locus] for name in by_sample if (tiers := tiers_of[name]) is not None}
    if len(found) <= 1:
        return "".join(found)
    return "mixed"


def unit_counts(counts: Mapping[int, int], motif_length: int) -> list[int]:
    """Read counts of a locus-sample as the stutter null represents a clone's alleles.

    Each allele goes to its offset from the modal allele in motif units,
    ``round((allele - mode) / motif_length)``, so alleles within half a unit of one another
    are one allele. Offsets in :data:`UNIT_OFFSETS` stay separate and the reads beyond them
    are lumped by sign into at most two far alleles (one below the mode, one above). The
    null splits those reads at random (``stutter._spread``); the observed split is by sign
    because the real far alleles lie on both sides in unknown amounts.
    """
    mode = modal_allele(counts)
    units: dict[int, int] = defaultdict(int)
    for allele, reads in counts.items():
        unit = round((allele - mode) / motif_length)
        if unit not in UNIT_OFFSETS:
            unit = -3 if unit < 0 else 3
        units[unit] += reads
    return list(units.values())


def sample_locus_table(samples: Iterable[Sample], motif_lengths: Mapping[str, int]) -> list[dict]:
    """One row per sample and locus. ``contaminant`` is blank outside spike samples.

    ``chao_shen`` is over the sample's alleles in bp; ``chao_shen_units`` is over
    :func:`unit_counts`, the representation the stutter null uses.
    """
    rows = []
    for sample in samples:
        for locus, counts in sorted(sample.loci.items()):
            values = list(counts.values())
            rows.append(
                {
                    "sample": sample.name,
                    "locus_id": locus,
                    "depth": sample.depth,
                    "reads": sum(values),
                    "n_alleles": len(values),
                    "modal_allele": modal_allele(counts),
                    "plugin": estimators.plugin(values),
                    "miller_madow": estimators.miller_madow(values),
                    "chao_shen": estimators.chao_shen(values),
                    "chao_shen_units": estimators.chao_shen(
                        unit_counts(counts, motif_lengths[locus])
                    ),
                    "contaminant": ""
                    if sample.contaminant is None
                    else str(locus in sample.contaminant).lower(),
                }
            )
    return rows


def thinned(samples: Iterable[Sample], fraction: float, rng: np.random.Generator) -> list[Sample]:
    """Each sample binomially thinned; its depth scales by ``fraction``."""
    return [
        replace(
            s,
            depth=max(1, round(s.depth * fraction)),
            loci=depth.thin_many(s.loci, fraction, rng),
        )
        for s in samples
    ]


DEPTH_MATCH_COLUMNS = (
    "sample",
    "cohort",
    "median_fragments_before",
    "target",
    "fraction",
    "median_fragments_after",
)


def _median_fragments(loci: Mapping[str, Mapping[int, int]], min_reads: int) -> float:
    """Median fragment count over the loci holding at least ``min_reads`` fragments."""
    totals = [n for counts in loci.values() if (n := sum(counts.values())) >= min_reads]
    return float(np.median(totals)) if totals else math.nan


def depth_match(
    samples: Iterable[Sample],
    panel: Mapping[str, PanelLocus],
    *,
    min_reads: int,
    seed: int,
) -> tuple[list[Sample], list[dict]]:
    """Thin each ``clone:`` sample to the fragment depth of the HMP samples.

    Isolate runs are far deeper than HMP samples and the diversity metrics depend on depth,
    so a clone sample's fragments are thinned (independent per-fragment binomial thinning,
    :func:`hmp_project.entropy.depth.thin_many`) by ``f = min(1, T / m)``. ``m`` is the median
    fragment count over the sample's loci holding at least ``min_reads`` fragments and ``T``
    the median fragment count over HMP sample-locus pairs at non-shared ``target`` loci of
    ``panel`` holding at least ``min_reads`` fragments. Other samples are returned unchanged.
    Each sample's generator is seeded from ``seed`` and the sample name, so the result does
    not depend on the order of samples. A sample with no locus at ``min_reads`` is not
    thinned. Returns the samples and one :data:`DEPTH_MATCH_COLUMNS` row per clone sample.
    Without clone samples nothing happens; clone samples with no HMP reference raise
    ``ValueError``.
    """
    samples = list(samples)
    clones = {s.name for s in samples if any(c.startswith("clone:") for c in s.cohorts)}
    if not clones:
        return samples, []
    target_loci = {k for k, v in panel.items() if v.role == "target" and not v.shared}
    reference = [
        n
        for s in samples
        if any(c.startswith("hmp:") for c in s.cohorts)
        for k, counts in s.loci.items()
        if k in target_loci and (n := sum(counts.values())) >= min_reads
    ]
    if not reference:
        raise ValueError("no HMP fragments at target loci to depth-match the clone samples to")
    target = float(np.median(reference))
    out, rows = [], []
    for sample in samples:
        if sample.name not in clones:
            out.append(sample)
            continue
        before = _median_fragments(sample.loci, min_reads)
        fraction = min(1.0, target / before) if math.isfinite(before) else 1.0
        if fraction < 1.0:
            rng = np.random.default_rng([seed, zlib.crc32(sample.name.encode())])
            sample = replace(
                sample,
                depth=max(1, round(sample.depth * fraction)),
                loci=depth.thin_many(sample.loci, fraction, rng),
            )
        out.append(sample)
        rows.append(
            {
                "sample": sample.name,
                "cohort": ";".join(sample.cohorts),
                "median_fragments_before": before,
                "target": target,
                "fraction": fraction,
                "median_fragments_after": _median_fragments(sample.loci, min_reads),
            }
        )
    return out, rows


def write_tsv(path: Path, columns: tuple[str, ...], rows: Iterable[Mapping]) -> int:
    count = 0
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_cell(row[c]) for c in columns])
            count += 1
    return count


def _cell(value: object) -> object:
    if isinstance(value, float):
        return "NA" if math.isnan(value) else f"{value:.6g}"
    return value
