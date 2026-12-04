"""The tables the ``entropy`` command writes for the hypotheses.

- :func:`h1_rows`: for each metric, the genus-median headline of genuine against contaminant,
  against the *S. bongori* control and against the ``clone:*`` isolates, the mixed model,
  and the depth titration; the metrics again with stutter binning; and
  :func:`measurable_rows`, which says which Salter kit genera meet the pre-registered
  measurability criterion. The headline is also given per spike tier (``headline_tier``,
  contaminants limited to spike loci of one tier), with ``tier_measurable`` counting, per
  tier and spike depth, the contaminant cohort-locus rows and how many have ``min_samples``
  samples.
- :func:`h2_rows`: the PERMANOVA of Salter kit genera by kit, spike-in loci by batch with the
  depth as the stratum, and HMP target genera by center with the body site as the stratum.
- :func:`sensitivity_rows`: the H1 headline across the ``min_reads`` by ``min_samples`` grid.

:func:`clone_by_genus_rows` (``clone_by_genus``) is the primary real-data comparison: each
genuine genus in each HMP cohort against the *S. bongori* control, locus by locus.
:func:`isolate_clone_by_genus_rows` (``isolate_clone_by_genus``) is the same test against the
``clone:*`` isolate runs of that genus, with a pooled row per HMP cohort.

Every H1 analysis but ``measurable`` and ``tier_measurable`` runs for two locus sets, given
in the ``loci`` column: ``all`` (every panel locus) and ``polymorphic`` (loci whose panel
``poly_status`` is ``polymorphic``, the ones where host-to-host diversity can show).

``within_excess`` is a sample-locus quantity (Chao-Shen entropy in motif units minus the
stutter null of a clone at the same depth). At locus level it is the median over the
cohort's eligible samples. Stutter binning discounts the same slippage the null models, so
it is not applied to ``within_excess``.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from pathlib import Path

import numpy as np
from scipy import stats

from hmp_project.entropy import hypotheses, params, tables
from hmp_project.entropy.decompose import METRIC_COLUMNS
from hmp_project.entropy.stutter import StutterProfile, add_within_excess
from hmp_project.entropy.tables import PanelLocus, Sample

NAN = float("nan")
LOCUS_METRICS = ("jsd_excess", "modal_entropy", "within_median")
TIERS = ("catalog", "strain", "species")
TITRATION_METRICS = ("jsd_excess", "within_excess")
OTHERS = ("contaminant", "control")
#: The headline comparisons also include the real isolate clones.
HEADLINE_OTHERS = (*OTHERS, "isolate")
#: The locus sets of the H1 table: every panel locus, and those verified polymorphic.
LOCI_SETS = ("all", "polymorphic")
H2_LIMITS = (
    "Salter has a single center, and WUGSC and BI make up 91% of HMP runs, "
    "so the center test has little power to separate sequencing sites"
)

H1_COLUMNS = (
    "analysis",
    "loci",
    "metric",
    "other",
    "binned",
    "fraction",
    "median_depth",
    "n_genuine",
    "n_other",
    "median_genuine",
    "median_other",
    "u",
    "p",
    "auc",
    "auc_lo",
    "auc_hi",
    "n_loci",
    "coef_intercept",
    "coef_contaminant",
    "p_contaminant",
    "coef_log_fragments",
    "p_log_fragments",
    "coef_motif_length",
    "p_motif_length",
    "status",
    "kit",
    "genus",
    "tier",
    "spike_depth",
    "n_cohort_loci",
    "n_measurable",
    "n_genera_measurable",
    "n_runs",
    "n_runs_measurable",
    "measurable",
    "min_input_cells",
    "cohort",
    "q",
    "log_fragments_genuine",
    "log_fragments_other",
)
H2_PCOA_COLUMNS = (
    "test",
    "sample",
    "group",
    "stratum",
    "pc1",
    "pc2",
    "pc1_share",
    "pc2_share",
)
H2_COLUMNS = (
    "test",
    "n",
    "n_groups",
    "loci",
    "n_dropped",
    "pseudo_f",
    "r2",
    "p",
    "within_mean",
    "between_mean",
    "gap",
    "note",
)
SENSITIVITY_COLUMNS = (
    "min_reads",
    "min_samples",
    "n_loci",
    "metric",
    "other",
    "n_genuine",
    "n_other",
    "median_genuine",
    "median_other",
    "u",
    "p",
    "auc",
    "auc_lo",
    "auc_hi",
)


def read_locus_table(path: Path) -> list[dict]:
    """The rows of a ``locus-entropy.tsv`` with its numeric columns as numbers."""
    numeric = {*METRIC_COLUMNS, "median_depth"}
    rows = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            for name in numeric:
                row[name] = NAN if row[name] == "NA" else float(row[name])
            row["motif_length"] = int(row["motif_length"])
            rows.append(row)
    return rows


def with_within_excess(
    rows: Iterable[Mapping],
    samples: list[Sample],
    profile: StutterProfile | Mapping[str, StutterProfile],
    panel: Mapping[str, PanelLocus],
    rng: np.random.Generator,
    n_sim: int,
    clone_of: Mapping[str, str] | None = None,
) -> list[dict]:
    """Locus-table rows with ``within_excess``: the median over the cohort's samples.

    ``profile`` is one fit or the leave-one-clone-out fits by held-out label; with
    ``clone_of`` a clone sample takes the fit that leaves its own clone out (see
    :func:`hmp_project.entropy.stutter.add_within_excess`).
    """
    motifs = {locus: info.motif_length for locus, info in panel.items()}
    per_sample = {
        (r["sample"], r["locus_id"]): r["within_excess"]
        for r in add_within_excess(
            tables.sample_locus_table(samples, motifs),
            profile,
            motifs,
            clone_of=clone_of,
            n_sim=n_sim,
            rng=rng,
        )
    }
    cohorts = tables.cohort_loci(samples)
    out = []
    for row in rows:
        by_sample = cohorts.get(row["cohort"], {}).get(row["locus_id"], {})
        values = [per_sample[(name, row["locus_id"])] for name in by_sample]
        values = [v for v in values if math.isfinite(v)]
        out.append({**row, "within_excess": float(np.median(values)) if values else NAN})
    return out


def _thinned_rows(
    samples: list[Sample],
    panel: Mapping[str, PanelLocus],
    profile: StutterProfile | Mapping[str, StutterProfile],
    fraction: float,
    rng: np.random.Generator,
    n_sim: int,
    options: Mapping,
    clone_of: Mapping[str, str] | None = None,
) -> list[dict]:
    thinned = tables.thinned(samples, fraction, rng)
    rows = tables.locus_table(thinned, panel, rng=rng, **options)
    return with_within_excess(rows, thinned, profile, panel, rng, n_sim, clone_of)


def measurable_rows(
    samples: Iterable[Sample],
    panel: Mapping[str, PanelLocus],
    meta: Mapping[str, Mapping[str, str]],
    concentration: Mapping[str, Mapping[str, str]],
    *,
    min_loci: int = params.SALTER_MIN_LOCI,
    min_fragments: int = params.SALTER_MIN_FRAGMENTS,
    min_runs: int = params.SALTER_MIN_RUNS,
) -> list[dict]:
    """Per Salter kit and kit genus, whether it meets the measurability criterion.

    A run is measurable for a genus when at least ``min_loci`` of the genus's loci each have
    ``min_fragments`` fragments in it, and the genus is measurable in a kit when ``min_runs``
    runs of the kit are. ``min_input_cells`` is the smallest input of those runs.
    """
    loci_of: dict[str, set[str]] = defaultdict(set)
    for locus, info in panel.items():
        if info.role == "kit" and not info.shared and info.genus:
            loci_of[info.genus].add(locus)
    runs: dict[str, list[Sample]] = defaultdict(list)
    for sample in samples:
        row = meta.get(sample.name)
        if row and row["source"] == "salter" and row["kit"]:
            runs[row["kit"]].append(sample)
    out = []
    for kit, kit_runs in sorted(runs.items()):
        for genus, loci in sorted(loci_of.items()):
            met = [
                s
                for s in kit_runs
                if sum(sum(s.loci.get(locus, {}).values()) >= min_fragments for locus in loci)
                >= min_loci
            ]
            cells = [
                float(concentration[s.name]["input_cells"])
                for s in met
                if s.name in concentration and concentration[s.name]["input_cells"]
            ]
            out.append(
                {
                    "analysis": "measurable",
                    "kit": kit,
                    "genus": genus,
                    "n_runs": len(kit_runs),
                    "n_runs_measurable": len(met),
                    "measurable": str(len(met) >= min_runs).lower(),
                    "min_input_cells": min(cells) if cells else NAN,
                }
            )
    return out


def tier_measurable_rows(rows: Iterable[Mapping], *, min_samples: int) -> list[dict]:
    """Per tier and spike depth: contaminant spike cohort-locus rows, those with at least
    ``min_samples`` samples, and the genera with any such row."""
    spike = [
        r
        for r in rows
        if str(r["cohort"]).startswith("spike:") and hypotheses.classify(r) == "contaminant"
    ]
    depth_of = lambda r: int(str(r["cohort"]).rsplit("@", 1)[1])  # noqa: E731
    out = []
    for depth in sorted({depth_of(r) for r in spike}):
        for tier in TIERS:
            mine = [r for r in spike if r["tier"] == tier and depth_of(r) == depth]
            met = [r for r in mine if float(r["n_samples"]) >= min_samples]
            out.append(
                {
                    "analysis": "tier_measurable",
                    "tier": tier,
                    "spike_depth": depth,
                    "n_cohort_loci": len(mine),
                    "n_measurable": len(met),
                    "n_genera_measurable": len({r["genus"] for r in met}),
                }
            )
    return out


def _log_fragments(rows: Sequence[Mapping]) -> float:
    """Median over ``rows`` of ``log(reads / n_samples)``, the fragments per eligible sample."""
    values = [
        math.log(float(r["reads"]) / float(r["n_samples"]))
        for r in rows
        if float(r["n_samples"]) > 0 and float(r["reads"]) > 0
    ]
    return float(np.median(values)) if values else NAN


def _benjamini_hochberg(p: Sequence[float]) -> list[float]:
    """BH-adjusted p-values; NaN entries stay NaN and do not count toward the number of tests."""
    finite = [i for i, v in enumerate(p) if math.isfinite(v)]
    order = sorted(finite, key=lambda i: p[i])
    q = [NAN] * len(p)
    running = 1.0
    for rank in range(len(order), 0, -1):
        i = order[rank - 1]
        running = min(running, p[i] * len(order) / rank)
        q[i] = running
    return q


def _locus_test(
    analysis: str,
    metric: str,
    other: str,
    cohort: str,
    genus: str,
    members: Sequence[Mapping],
    others: Sequence[Mapping],
) -> dict:
    """One ``clone_by_genus``-style row: genuine ``members`` against ``others``, locus by
    locus, with a one-sided Mann-Whitney (genuine greater, asymptotic with tie correction)."""
    values = np.array([float(r[metric]) for r in members])
    other_values = np.array([float(r[metric]) for r in others])
    row = {
        "analysis": analysis,
        "metric": metric,
        "other": other,
        "binned": "false",
        "cohort": cohort,
        "genus": genus,
        "n_genuine": len(values),
        "n_other": len(other_values),
        "median_genuine": float(np.median(values)),
        "median_other": float(np.median(other_values)) if len(other_values) else NAN,
        "u": NAN,
        "p": NAN,
        "auc": NAN,
        "log_fragments_genuine": _log_fragments(members),
        "log_fragments_other": _log_fragments(others),
    }
    both = np.concatenate([values, other_values])
    if len(values) > 1 and len(other_values) > 1 and len(np.unique(both)) > 1:
        test = stats.mannwhitneyu(values, other_values, alternative="greater", method="asymptotic")
        row["u"], row["p"] = float(test.statistic), float(test.pvalue)
        row["auc"] = hypotheses.auc(values, other_values)
    return row


def _with_q(block: list[dict]) -> list[dict]:
    for row, q in zip(block, _benjamini_hochberg([r["p"] for r in block]), strict=True):
        row["q"] = q
    return block


def clone_by_genus_rows(
    rows: Sequence[Mapping], metrics: Sequence[str] = LOCUS_METRICS
) -> list[dict]:
    """The real-clone test: per genuine cohort and genus, genuine loci against the control.

    For each metric, a one-sided locus-level Mann-Whitney (genuine greater than control,
    asymptotic with tie correction) of the genuine rows of one genus in one ``hmp:<site>``
    cohort against every control row (*S. bongori* in ``salter:all``), over rows with a finite
    metric. A side with fewer than two loci gives NaN ``u``, ``p`` and ``auc``. ``q`` is the
    Benjamini-Hochberg adjustment across the rows of one metric, and ``log_fragments_*`` the
    median ``log(reads / n_samples)`` of each side.
    """
    out = []
    for metric in metrics:
        finite = [r for r in rows if math.isfinite(float(r[metric]))]
        control = [r for r in finite if hypotheses.classify(r) == "control"]
        groups: dict[tuple[str, str], list[Mapping]] = defaultdict(list)
        for r in finite:
            if hypotheses.classify(r) == "genuine":
                groups[(r["cohort"], r["genus"])].append(r)
        out.extend(
            _with_q(
                [
                    _locus_test(
                        "clone_by_genus", metric, "control", cohort, genus, members, control
                    )
                    for (cohort, genus), members in sorted(groups.items())
                ]
            )
        )
    return out


def isolate_clone_by_genus_rows(
    rows: Sequence[Mapping], metrics: Sequence[str] = LOCUS_METRICS
) -> list[dict]:
    """The isolate test: per HMP cohort and genus, genuine loci against real clones of it.

    The test of :func:`clone_by_genus_rows` with the isolate rows (every ``clone:*`` cohort)
    of the same genus in place of the control. A genus gets a row only when the cohort has
    genuine rows and isolate rows in it. Each cohort also gets a pooled row (``genus`` is
    ``pooled``) of its genuine rows over those genera against every isolate row of them.
    ``q`` is the Benjamini-Hochberg adjustment across the rows of one metric, pooled rows
    included.
    """
    out = []
    for metric in metrics:
        finite = [r for r in rows if math.isfinite(float(r[metric]))]
        isolates: dict[str, list[Mapping]] = defaultdict(list)
        genuine: dict[tuple[str, str], list[Mapping]] = defaultdict(list)
        for r in finite:
            kind = hypotheses.classify(r)
            if kind == "isolate":
                isolates[r["genus"]].append(r)
            elif kind == "genuine":
                genuine[(r["cohort"], r["genus"])].append(r)
        block = []
        for cohort in sorted({c for c, _ in genuine}):
            genera = sorted(g for c, g in genuine if c == cohort and g in isolates)
            for genus in genera:
                block.append(
                    _locus_test(
                        "isolate_clone_by_genus",
                        metric,
                        "isolate",
                        cohort,
                        genus,
                        genuine[(cohort, genus)],
                        isolates[genus],
                    )
                )
            if genera:
                block.append(
                    _locus_test(
                        "isolate_clone_by_genus",
                        metric,
                        "isolate",
                        cohort,
                        "pooled",
                        [r for g in genera for r in genuine[(cohort, g)]],
                        [r for g in genera for r in isolates[g]],
                    )
                )
        out.extend(_with_q(block))
    return out


def h1_rows(
    locus_rows: Sequence[Mapping],
    samples: list[Sample],
    panel: Mapping[str, PanelLocus],
    profile: StutterProfile | Mapping[str, StutterProfile],
    meta: Mapping[str, Mapping[str, str]],
    concentration: Mapping[str, Mapping[str, str]],
    *,
    clone_of: Mapping[str, str] | None = None,
    fractions: Sequence[float] = params.THIN_FRACTIONS,
    options: Mapping | None = None,
    n_sim: int = 200,
    n_boot: int = 2000,
    rng: np.random.Generator,
) -> list[dict]:
    """The H1 table, once per locus set (:data:`LOCI_SETS`, the ``loci`` column).

    ``locus_rows`` is a ``locus-entropy.tsv`` (binned rows included). The ``measurable`` and
    ``tier_measurable`` rows describe the panel and the spike design, not a locus set, and
    appear once, under ``all``.
    """
    options = options or {}
    plain = [r for r in locus_rows if r["binned"] == "false"]
    binned = [r for r in locus_rows if r["binned"] == "true"]
    plain = with_within_excess(plain, samples, profile, panel, rng, n_sim, clone_of)
    cache: dict[float, list[dict]] = {}

    def rows_at(fraction: float) -> list[dict]:
        if fraction not in cache:
            cache[fraction] = _thinned_rows(
                samples, panel, profile, fraction, rng, n_sim, options, clone_of
            )
        return cache[fraction]

    out: list[dict] = []
    for loci in LOCI_SETS:
        kept = _only_loci(loci)
        found = _h1_for_loci(
            kept(plain),
            kept(binned),
            lambda f, kept=kept: kept(rows_at(f)),
            fractions,
            n_boot,
            rng,
        )
        out.extend({"loci": loci, **row} for row in found)
        if loci == "all":
            out.extend(
                {"loci": loci, **row}
                for row in tier_measurable_rows(
                    plain, min_samples=options.get("min_samples", params.MIN_SAMPLES)
                )
            )
    out.extend(
        {"loci": "all", **row} for row in measurable_rows(samples, panel, meta, concentration)
    )
    return out


def _only_loci(loci: str) -> Callable[[Sequence[Mapping]], list]:
    """The row filter of a locus set: ``all`` keeps everything, ``polymorphic`` the rows whose
    panel ``poly_status`` is ``polymorphic``."""
    if loci == "all":
        return list
    return lambda rows: [r for r in rows if r["poly_status"] == tables.POLYMORPHIC]


def _h1_for_loci(
    plain: list[dict],
    binned: list[dict],
    rows_at: Callable[[float], list[dict]],
    fractions: Sequence[float],
    n_boot: int,
    rng: np.random.Generator,
) -> list[dict]:
    """The headline, mixed-model, tier, ``clone_by_genus``, ``isolate_clone_by_genus`` and
    titration rows over one locus set."""
    out: list[dict] = []
    for is_binned, rows, metrics in (
        ("false", plain, (*LOCUS_METRICS, "within_excess")),
        ("true", binned, LOCUS_METRICS),
    ):
        for metric in metrics:
            for other in HEADLINE_OTHERS:
                # The isolate comparison draws from its own stream so it leaves the numbers
                # of every other analysis as they are without it.
                source = rng.spawn(1)[0] if other == "isolate" else rng
                out.append(
                    {
                        "analysis": "headline",
                        "binned": is_binned,
                        **hypotheses.headline(rows, metric, other=other, n_boot=n_boot, rng=source),
                    }
                )
            fit = hypotheses.mixed_model(rows, metric)
            if fit is not None:
                out.append(
                    {"analysis": "mixed_model", "other": "contaminant", "binned": is_binned, **fit}
                )
    for metric in (*LOCUS_METRICS, "within_excess"):
        for tier in TIERS:
            out.append(
                {
                    "analysis": "headline_tier",
                    "binned": "false",
                    "tier": tier,
                    **hypotheses.headline(
                        hypotheses.only_tier(plain, tier), metric, n_boot=n_boot, rng=rng
                    ),
                }
            )
    out.extend(clone_by_genus_rows(plain))
    out.extend(isolate_clone_by_genus_rows(plain))
    for metric in TITRATION_METRICS:
        for other in OTHERS:
            for step in hypotheses.titration(rows_at, fractions, metric, other=other, rng=rng):
                out.append({"analysis": "titration", "binned": "false", **step})
    return out


def _restricted(
    samples: Iterable[Sample], keep: Callable[[Sample], bool], loci: set[str] | None
) -> dict[str, dict[str, Mapping[int, int]]]:
    return {
        s.name: {k: v for k, v in s.loci.items() if loci is None or k in loci}
        for s in samples
        if keep(s)
    }


def h2_rows(
    samples: list[Sample],
    panel: Mapping[str, PanelLocus],
    meta: Mapping[str, Mapping[str, str]],
    *,
    min_reads: int = params.MIN_READS,
    n_perm: int = params.N_PERM,
    rng: np.random.Generator,
) -> tuple[list[dict], list[dict]]:
    """``(tests, ordination)``: the three PERMANOVAs (Salter by kit, spike-ins by batch within
    depth, HMP by center within site) and each one's per-sample PCoA rows, tagged with
    ``test``."""
    by_role = {
        role: {k for k, v in panel.items() if v.role == role and not v.shared}
        for role in ("kit", "target")
    }
    out = []
    ordination = []

    def test(name: str, data: dict, groups: dict[str, str], strata: dict[str, str] | None = None):
        data = {n: loci for n, loci in data.items() if n in groups}
        result, rows = (
            hypotheses.h2(
                data,
                groups,
                strata=strata,
                min_reads=min_reads,
                n_perm=n_perm,
                rng=rng,
            )
            if len(data) > 1
            else ({}, [])
        )
        ordination.extend({"test": name, **row} for row in rows)
        out.append(
            {
                "test": name,
                "n": result.get("n", len(data)),
                "n_groups": result.get("n_groups", NAN),
                **{k: result.get(k, NAN) for k in H2_COLUMNS[3:-1]},
                "note": H2_LIMITS if name.startswith("hmp") else "",
            }
        )

    salter = {
        s.name: meta[s.name]["kit"]
        for s in samples
        if s.name in meta and meta[s.name]["source"] == "salter" and meta[s.name]["kit"]
    }
    test(
        "salter_kit_by_kit",
        _restricted(samples, lambda s: s.name in salter, by_role["kit"]),
        salter,
    )
    spike_samples = [s for s in samples if s.contaminant is not None]
    spiked = {s.name: s.batch for s in spike_samples}
    depths = {s.name: str(s.depth) for s in spike_samples}
    contaminant_loci = {
        s.name: {k: v for k, v in s.loci.items() if k in s.contaminant} for s in spike_samples
    }
    test("spike_by_batch", contaminant_loci, spiked, depths)
    centers = {
        s.name: meta[s.name]["center"]
        for s in samples
        if s.name in meta and meta[s.name]["source"] == "hmp" and meta[s.name]["center"]
    }
    sites = {name: meta[name]["site"] for name in centers}
    test(
        "hmp_target_by_center",
        _restricted(samples, lambda s: s.name in centers, by_role["target"]),
        centers,
        sites,
    )
    return out, ordination


def sensitivity_rows(
    samples: list[Sample],
    panel: Mapping[str, PanelLocus],
    *,
    min_reads: Sequence[int] = params.SENSITIVITY_MIN_READS,
    min_samples: Sequence[int] = params.SENSITIVITY_MIN_SAMPLES,
    options: Mapping | None = None,
    n_boot: int = 2000,
    rng: np.random.Generator,
) -> list[dict]:
    """The H1 headline at every pair of ``min_reads`` and ``min_samples``."""
    options = {k: v for k, v in (options or {}).items() if k not in ("min_reads", "min_samples")}
    out = []
    for reads in min_reads:
        for n_samples in min_samples:
            rows = tables.locus_table(
                samples, panel, rng=rng, min_reads=reads, min_samples=n_samples, **options
            )
            n_loci = sum(math.isfinite(r["jsd_excess"]) for r in rows)
            for metric in ("jsd_excess", "modal_entropy"):
                for other in OTHERS:
                    out.append(
                        {
                            "min_reads": reads,
                            "min_samples": n_samples,
                            "n_loci": n_loci,
                            **hypotheses.headline(
                                rows, metric, other=other, n_boot=n_boot, rng=rng
                            ),
                        }
                    )
    return out


def write_rows(path: Path, columns: tuple[str, ...], rows: Iterable[Mapping]) -> int:
    """Write ``rows`` under ``columns``; a column a row lacks is blank."""
    return tables.write_tsv(path, columns, ({c: row.get(c, "") for c in columns} for row in rows))
