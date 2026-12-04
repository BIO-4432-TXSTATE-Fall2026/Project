"""The stutter profile: how far a clonal template's reads stray from its modal allele.

A pure clone still shows alleles other than its mode, from polymerase slippage and
sequencing error. This module measures that spread and uses it as the null for
within-sample entropy.

**Profile.** For each informative locus-sample (at least ``MIN_READS`` spanning fragments)
the reads are placed by their offset from the sample's modal allele, in motif units
(``round((allele - mode) / motif_length)``). Offsets -2..+2 are kept and the rest are
lumped as ``other``. Cells are the motif length (1..5, and 6 for 6 bp or longer) by the bin
of the modal allele's length in bp (:data:`LENGTH_BINS`). Reads are pooled within a cell.

**Source.** Every real clone: the isolate runs (``samples.tsv`` ``source == "clone"``, the
clone label being ``site``) at the ``target`` loci, and *S. bongori* in Salter runs at dilution
steps 1-3 of each kit (:func:`select_bongori_high_template`), where one clonal template
dominates the library; all *S. bongori* runs are one clone, labelled ``Sbongori``
(:func:`select_clone_locus_samples`). The fit on every clone, ``held_out == "none"``, replaces
the earlier fit on *S. bongori* alone; that one is the fit that holds out every isolate clone.
Fewer than ``params.STUTTER_MIN_LOCUS_SAMPLES`` informative locus-samples in a fit is an
error: the spike-ins cannot stand in, because ``spike-mix`` draws their stutter from this
profile.

**Leave one clone out.** A clone's own reads must not shape the null it is judged against, or
its ``within_excess`` is pulled toward 0. :func:`build_clone_profiles` therefore also fits
the profile once per clone with that clone's locus-samples left out, and
:func:`add_within_excess` gives a clone's samples the fit that leaves out their own clone;
every other sample (HMP, spike-ins, blanks) uses the fit on every clone.
:func:`held_out_calibration` checks that a clone's ``within_excess`` under its held-out null
centres on 0.

**Uses.** :func:`simulate_within_null` draws the reads of a clone from the profile and
returns the mean Chao-Shen entropy; ``within_excess = chao_shen_units - within_null``
(:func:`add_within_excess`). ``spike-mix`` shifts each simulated spike-in fragment by an
offset drawn from it (:meth:`StutterProfile.distribution`), so the spike-ins carry the
slippage a real clone shows.

Platform caveat: Salter et al. sequenced on a MiSeq (2x150), while the HMP samples were
sequenced on a GAIIx at about 100 bp. Slippage from the library chemistry should carry over,
but the error component is platform specific, so the profile is an approximation of what the
HMP reads would show, not a measurement of it.

``stutter-profile.tsv`` has, for each fit, one row per motif-length class and length bin,
plus a bin ``all`` pooling each class, and a motif class ``all`` pooling everything. Columns:

- ``held_out``: ``none`` for the fit on every clone, else the label of the clone left out.
  The ``none`` fit comes first. A file without this column is read as ``none``.
- ``motif_length``: ``1``..``5``, ``6+`` or ``all``.
- ``length_bin``: a :data:`LENGTH_BINS` label or ``all``.
- ``n_locus_samples``: informative locus-samples in the cell.
- ``n_reads``: their reads.
- ``reads_m2``, ``reads_m1``, ``reads_0``, ``reads_p1``, ``reads_p2``, ``reads_other``:
  reads at each offset in motif units.
- ``p_m2`` .. ``p_other``: the same as fractions of ``n_reads`` (``NA`` when empty).
"""

from __future__ import annotations

import csv
import math
from collections.abc import Collection, Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from hmp_project.entropy import params
from hmp_project.entropy.decompose import modal_allele
from hmp_project.entropy.estimators import chao_shen
from hmp_project.entropy.tables import UNIT_OFFSETS, PanelLocus, write_tsv

OFFSETS = UNIT_OFFSETS
#: Offset columns, in order: ``OFFSETS`` then everything else.
OFFSET_NAMES = ("m2", "m1", "0", "p1", "p2", "other")
MAX_MOTIF_CLASS = 6
#: Upper bounds (bp, inclusive) of the modal-allele length bins; the last bin is open.
LENGTH_BIN_EDGES = (24, 36, 60)
LENGTH_BINS = ("<=24", "25-36", "37-60", ">60")
HIGH_TEMPLATE_STEPS = (1, 2, 3)
BONGORI_ROLE = "bongori"
ALL = "all"

NONE = "none"
BONGORI_CLONE = "Sbongori"
CLONE_SOURCE = "clone"
CLONE_ROLE = "target"

COLUMNS = (
    "held_out",
    "motif_length",
    "length_bin",
    "n_locus_samples",
    "n_reads",
    *(f"reads_{name}" for name in OFFSET_NAMES),
    *(f"p_{name}" for name in OFFSET_NAMES),
)
NULL_COLUMNS = ("within_null", "within_excess")

Selection = Mapping[str, Collection[str]]
Loci = Mapping[str, Mapping[str, Mapping[int, int]]]
Cell = tuple[str, str]


def motif_class(motif_length: int) -> str:
    """``"1"``..``"5"``, or ``"6+"`` for 6 bp and longer."""
    if motif_length < 1:
        raise ValueError("motif_length must be positive")
    return str(motif_length) if motif_length < MAX_MOTIF_CLASS else f"{MAX_MOTIF_CLASS}+"


def length_bin(allele_bp: int) -> str:
    """The :data:`LENGTH_BINS` label of an allele length."""
    for edge, label in zip(LENGTH_BIN_EDGES, LENGTH_BINS, strict=False):
        if allele_bp <= edge:
            return label
    return LENGTH_BINS[-1]


def offset_index(allele_bp: int, mode_bp: int, motif_length: int) -> int:
    """Index into :data:`OFFSET_NAMES` of an allele's offset from the mode in motif units."""
    unit = round((allele_bp - mode_bp) / motif_length)
    return OFFSETS.index(unit) if unit in OFFSETS else len(OFFSETS)


@dataclass
class Cells:
    """Reads by offset and the number of locus-samples behind them."""

    reads: np.ndarray = field(default_factory=lambda: np.zeros(len(OFFSET_NAMES)))
    locus_samples: int = 0

    def add(self, other: Cells) -> None:
        self.reads += other.reads
        self.locus_samples += other.locus_samples

    @property
    def n_reads(self) -> float:
        return float(self.reads.sum())

    def probabilities(self) -> np.ndarray:
        return self.reads / self.reads.sum()


@dataclass
class StutterProfile:
    """Offset distributions by ``(motif class, length bin)``; ``"all"`` pools a level."""

    cells: dict[Cell, Cells]

    @property
    def n_informative(self) -> int:
        return self.cells[(ALL, ALL)].locus_samples if (ALL, ALL) in self.cells else 0

    def distribution(self, motif_length: int, allele_bp: int | None = None) -> np.ndarray:
        """Offset probabilities for a locus; the narrowest non-empty cell that applies.

        Tries the motif class with the allele's length bin, then the motif class alone, then
        every cell pooled. An empty profile raises ``ValueError``.
        """
        motif = motif_class(motif_length)
        keys = [(motif, ALL), (ALL, ALL)]
        if allele_bp is not None:
            keys.insert(0, (motif, length_bin(allele_bp)))
        for key in keys:
            cell = self.cells.get(key)
            if cell is not None and cell.n_reads > 0:
                return cell.probabilities()
        raise ValueError("the stutter profile has no reads")

    def shifts(self, motif_length: int, allele_bp: int) -> tuple[list[int], list[float]]:
        """``(offsets in bp, probabilities)`` a clone's fragment at ``allele_bp`` can take.

        The :data:`OFFSETS` in motif units, and ``other`` split evenly between three motif
        units either side, as :func:`simulate_within_null` treats it. Offsets that would
        leave a repeat shorter than one motif unit are dropped and the rest renormalized.
        """
        p = self.distribution(motif_length, allele_bp)
        units = [*OFFSETS, -3, 3]
        weights = [*(float(x) for x in p[:-1]), float(p[-1]) / 2, float(p[-1]) / 2]
        kept = [
            (u * motif_length, w)
            for u, w in zip(units, weights, strict=True)
            if allele_bp + u * motif_length >= motif_length and w > 0
        ]
        total = sum(w for _, w in kept)
        if not kept or total <= 0:
            return [0], [1.0]
        return [o for o, _ in kept], [w / total for _, w in kept]


def _with_pools(cells: dict[Cell, Cells]) -> dict[Cell, Cells]:
    out = dict(cells)
    for (motif, _label), cell in list(cells.items()):
        for key in ((motif, ALL), (ALL, ALL)):
            out.setdefault(key, Cells()).add(cell)
    return out


def stutter_profile(
    loci: Loci,
    motif_lengths: Mapping[str, int],
    selection: Selection,
    *,
    min_reads: int = params.MIN_READS,
) -> StutterProfile:
    """Offset-from-mode distribution of the selected locus-samples.

    ``loci`` is ``{sample: {locus: {allele_bp: fragments}}}``, ``motif_lengths`` gives the
    motif length of each locus and ``selection`` maps each chosen sample to its chosen loci.
    Selected loci a sample lacks are skipped, as are those with fewer than ``min_reads``
    fragments. Every other one is an informative locus-sample.
    """
    cells: dict[Cell, Cells] = {}
    for sample, chosen in selection.items():
        by_locus = loci.get(sample, {})
        for locus in chosen:
            counts = by_locus.get(locus)
            if not counts or sum(counts.values()) < min_reads:
                continue
            motif_length = motif_lengths[locus]
            mode = modal_allele(counts)
            cell = cells.setdefault((motif_class(motif_length), length_bin(mode)), Cells())
            cell.locus_samples += 1
            for allele, reads in counts.items():
                cell.reads[offset_index(allele, mode, motif_length)] += reads
    return StutterProfile(_with_pools(cells))


def select_bongori_high_template(
    samples: Mapping[str, Mapping[str, str]],
    panel: Mapping[str, PanelLocus],
    steps: Collection[int] = HIGH_TEMPLATE_STEPS,
) -> dict[str, frozenset[str]]:
    """The *S. bongori* loci of every Salter run at a high-template dilution step.

    ``samples`` is ``samples.tsv`` by sample (``source``, ``kit``, ``dilution``). A run
    qualifies when its source is ``salter``, it has a kit (so it is not a blank) and its
    ``dilution`` (the step in the run's alias, 1 the most concentrated) is in ``steps``.
    Each gets the panel loci whose role is ``bongori``.
    """
    loci = frozenset(name for name, info in panel.items() if info.role == BONGORI_ROLE)
    selected = {}
    for name, row in samples.items():
        if row["source"] != "salter" or not row["kit"] or not row["dilution"].strip().isdigit():
            continue
        if int(row["dilution"]) in steps:
            selected[name] = loci
    return selected


def select_clone_locus_samples(
    samples: Mapping[str, Mapping[str, str]],
    panel: Mapping[str, PanelLocus],
    steps: Collection[int] = HIGH_TEMPLATE_STEPS,
) -> dict[str, frozenset[str]]:
    """The locus-samples of every real clone, by sample.

    ``samples`` is ``samples.tsv`` by sample. An isolate clone run (``source == "clone"``)
    gets the panel's ``target`` loci, the rule H1 and the classifier use for ``clone:``
    cohorts; loci the run does not carry are skipped later, as for any selection. The
    *S. bongori* high-template Salter runs come from :func:`select_bongori_high_template`.
    Use :func:`clone_labels` for the clone each sample belongs to.
    """
    targets = frozenset(name for name, info in panel.items() if info.role == CLONE_ROLE)
    selected = {name: targets for name, row in samples.items() if row["source"] == CLONE_SOURCE}
    selected.update(select_bongori_high_template(samples, panel, steps))
    return selected


def clone_labels(
    samples: Mapping[str, Mapping[str, str]], selection: Collection[str]
) -> dict[str, str]:
    """The clone of each selected sample: ``site`` for an isolate, ``Sbongori`` for Salter.

    ``selection`` is a :func:`select_clone_locus_samples` result (or its keys).
    """
    return {
        name: samples[name]["site"] if samples[name]["source"] == CLONE_SOURCE else BONGORI_CLONE
        for name in selection
    }


def build_stutter_profile(
    loci: Loci,
    samples: Mapping[str, Mapping[str, str]],
    panel: Mapping[str, PanelLocus],
    motif_lengths: Mapping[str, int] | None = None,
    *,
    hold_out: str | None = None,
    min_locus_samples: int = params.STUTTER_MIN_LOCUS_SAMPLES,
    min_reads: int = params.MIN_READS,
) -> StutterProfile:
    """The profile of every real clone, leaving out the clone ``hold_out`` if given.

    ``loci`` holds each sample's loci and ``samples`` is ``samples.tsv`` by sample; the
    clones are those of :func:`select_clone_locus_samples`. ``motif_lengths`` defaults to the
    panel's. A ``hold_out`` that is not a clone label raises ``ValueError``, as does a fit
    with fewer than ``min_locus_samples`` informative locus-samples.
    """
    lengths = motif_lengths or {name: info.motif_length for name, info in panel.items()}
    chosen = select_clone_locus_samples(samples, panel)
    if hold_out is not None:
        labels = clone_labels(samples, chosen)
        if hold_out not in set(labels.values()):
            raise ValueError(
                f"unknown clone {hold_out!r}; the clones are {sorted(set(labels.values()))}"
            )
        chosen = {name: chosen[name] for name in chosen if labels[name] != hold_out}
    profile = stutter_profile(loci, lengths, chosen, min_reads=min_reads)
    if profile.n_informative < min_locus_samples:
        left = f" leaving out {hold_out}" if hold_out else ""
        raise ValueError(
            f"the clones{left} give {profile.n_informative} informative locus-samples, fewer "
            f"than the {min_locus_samples} the stutter profile needs"
        )
    return profile


def build_clone_profiles(
    loci: Loci,
    samples: Mapping[str, Mapping[str, str]],
    panel: Mapping[str, PanelLocus],
    motif_lengths: Mapping[str, int] | None = None,
    *,
    min_locus_samples: int = params.STUTTER_MIN_LOCUS_SAMPLES,
    min_reads: int = params.MIN_READS,
) -> dict[str, StutterProfile]:
    """Every fit: ``none`` (all clones) and one per clone with that clone left out."""
    chosen = select_clone_locus_samples(samples, panel)
    options = {"min_locus_samples": min_locus_samples, "min_reads": min_reads}
    profiles = {NONE: build_stutter_profile(loci, samples, panel, motif_lengths, **options)}
    for label in sorted(set(clone_labels(samples, chosen).values())):
        profiles[label] = build_stutter_profile(
            loci, samples, panel, motif_lengths, hold_out=label, **options
        )
    return profiles


def simulate_within_null(
    profile: StutterProfile,
    depth: int,
    motif_length: int,
    n_sim: int,
    rng: np.random.Generator,
    *,
    allele_bp: int | None = None,
) -> float:
    """Mean Chao-Shen entropy of ``n_sim`` clones with ``depth`` fragments at the locus.

    Each fragment's offset from the clone's allele is drawn from the profile for
    ``motif_length`` (and ``allele_bp``'s length bin, when given). Reads in the ``other``
    lump are placed at distinct offsets (+-3 and beyond), so they count as extra alleles.
    """
    if depth < 2:
        return 0.0
    probabilities = profile.distribution(motif_length, allele_bp)
    draws = rng.multinomial(depth, probabilities, size=n_sim)
    values = []
    for row in draws:
        counts = list(row[:-1])
        counts.extend(_spread(int(row[-1]), rng))
        values.append(chao_shen(counts))
    return float(np.mean(values))


def _spread(other: int, rng: np.random.Generator) -> list[int]:
    """Split the lumped reads over two far alleles, one either side of the clone."""
    if other == 0:
        return []
    low = int(rng.binomial(other, 0.5))
    return [low, other - low]


def add_within_excess(
    rows: Iterable[Mapping],
    profile: StutterProfile | Mapping[str, StutterProfile],
    motif_lengths: Mapping[str, int],
    *,
    clone_of: Mapping[str, str] | None = None,
    n_sim: int = 200,
    rng: np.random.Generator | None = None,
) -> list[dict]:
    """Sample-locus rows (see ``tables.sample_locus_table``) with the stutter null added.

    ``within_null`` is :func:`simulate_within_null` at the row's ``reads`` and modal
    allele; ``within_excess`` is its ``chao_shen_units`` (the observed alleles in the null's
    motif-unit representation, see ``tables.unit_counts``) minus that. Rows with fewer than
    ``MIN_READS`` fragments get ``nan``.

    ``profile`` is one :class:`StutterProfile`, or the fits by held-out label (see
    :func:`build_clone_profiles`). With fits, a row whose ``sample`` is in ``clone_of`` uses
    the fit that leaves out that sample's clone; every other row uses the ``none`` fit.
    """
    rng = rng if rng is not None else np.random.default_rng()
    fits = {NONE: profile} if isinstance(profile, StutterProfile) else profile
    if NONE not in fits:
        raise ValueError(f"the fits need a {NONE!r} entry")
    clone_of = clone_of or {}
    cache: dict[tuple[str, int, int, str], float] = {}
    out = []
    for row in rows:
        motif_length = motif_lengths[row["locus_id"]]
        reads = int(row["reads"])
        bp = int(row["modal_allele"])
        label = clone_of.get(row.get("sample", ""), NONE)
        label = label if label in fits else NONE
        if reads < params.MIN_READS:
            null = math.nan
        else:
            key = (label, reads, motif_length, length_bin(bp))
            if key not in cache:
                cache[key] = simulate_within_null(
                    fits[label], reads, motif_length, n_sim, rng, allele_bp=bp
                )
            null = cache[key]
        out.append(
            {**row, "within_null": null, "within_excess": float(row["chao_shen_units"]) - null}
        )
    return out


def held_out_calibration(
    rows: Iterable[Mapping],
    profiles: Mapping[str, StutterProfile],
    clone_of: Mapping[str, str],
    motif_lengths: Mapping[str, int],
    *,
    n_sim: int = 200,
    rng: np.random.Generator | None = None,
) -> list[dict]:
    """Per clone, the ``within_excess`` of its samples under its held-out null.

    ``rows`` are sample-locus rows; only those of samples in ``clone_of`` count. Returns one
    row per clone with ``clone``, ``n`` (finite rows), ``median``, ``q25``, ``q75`` (the
    IQR) and ``median_none``, the median under the fit on every clone, which includes the
    clone itself. A sound null centres ``median`` on 0.
    """
    rng = rng if rng is not None else np.random.default_rng()
    mine = [r for r in rows if r["sample"] in clone_of]
    held = add_within_excess(mine, profiles, motif_lengths, clone_of=clone_of, n_sim=n_sim, rng=rng)
    plain = add_within_excess(mine, profiles[NONE], motif_lengths, n_sim=n_sim, rng=rng)

    def finite(table: list[dict], picked: list[int]) -> np.ndarray:
        values = np.array([table[i]["within_excess"] for i in picked], dtype=float)
        return values[np.isfinite(values)]

    def quantile(values: np.ndarray, q: float) -> float:
        return float(np.percentile(values, q)) if values.size else math.nan

    out = []
    for label in sorted(set(clone_of.values())):
        picked = [i for i, r in enumerate(mine) if clone_of[r["sample"]] == label]
        values, base = finite(held, picked), finite(plain, picked)
        out.append(
            {
                "clone": label,
                "n": int(values.size),
                "median": quantile(values, 50),
                "q25": quantile(values, 25),
                "q75": quantile(values, 75),
                "median_none": quantile(base, 50),
            }
        )
    return out


def _rows(profile: StutterProfile, held_out: str) -> list[dict]:
    def order(key: Cell) -> tuple:
        motif, label = key
        return (
            motif == ALL,
            motif,
            label == ALL,
            LENGTH_BINS.index(label) if label in LENGTH_BINS else -1,
        )

    rows = []
    for key in sorted(profile.cells, key=order):
        cell = profile.cells[key]
        row = {
            "held_out": held_out,
            "motif_length": key[0],
            "length_bin": key[1],
            "n_locus_samples": cell.locus_samples,
            "n_reads": int(cell.n_reads),
        }
        for i, name in enumerate(OFFSET_NAMES):
            row[f"reads_{name}"] = int(cell.reads[i])
            row[f"p_{name}"] = cell.reads[i] / cell.n_reads if cell.n_reads else math.nan
        rows.append(row)
    return rows


def write_profiles(path: Path, profiles: Mapping[str, StutterProfile]) -> int:
    """Write ``stutter-profile.tsv`` (:data:`COLUMNS`), the ``none`` fit first; row count."""
    if NONE not in profiles:
        raise ValueError(f"the fits need a {NONE!r} entry")
    labels = [NONE, *sorted(label for label in profiles if label != NONE)]
    rows = [row for label in labels for row in _rows(profiles[label], label)]
    return write_tsv(path, COLUMNS, rows)


def write_profile(path: Path, profile: StutterProfile) -> int:
    """Write one fit, as ``held_out == "none"``; returns the row count."""
    return write_profiles(path, {NONE: profile})


def read_profiles(path: Path) -> dict[str, StutterProfile]:
    """Every fit in a ``stutter-profile.tsv`` by ``held_out`` label.

    A file without a ``held_out`` column (written before leave-one-out) is one ``none`` fit.
    """
    cells: dict[str, dict[Cell, Cells]] = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            reads = np.array([float(row[f"reads_{name}"]) for name in OFFSET_NAMES])
            fit = cells.setdefault(row.get("held_out") or NONE, {})
            fit[(row["motif_length"], row["length_bin"])] = Cells(
                reads, int(row["n_locus_samples"])
            )
    return {label: StutterProfile(fit) for label, fit in cells.items()}


def read_profile(path: Path, held_out: str = NONE) -> StutterProfile:
    """The fit leaving out ``held_out`` (default ``none``: every clone) in a profile file."""
    profiles = read_profiles(path)
    if held_out not in profiles:
        raise ValueError(f"{path} has no fit with held_out {held_out!r}; it has {sorted(profiles)}")
    return profiles[held_out]
