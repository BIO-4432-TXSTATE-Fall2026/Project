"""The premise gate (G2): do genuine taxa disagree across hosts more than one clone does?

The rule is pre-registered in ``docs/pipeline/premise.md``; this module implements it and
fixes no value of its own beyond the defaults below, which are that page's numbers.

Inputs:

- ``alleles.tsv`` (``sample, locus_id, allele_bp, reads``), where ``reads`` is the fragment
  count of the allele in the sample, and optionally a second table of the same shape for the
  method controls' pseudo-samples, with a ``sample, control_group`` table naming each one's
  group (``diverse:<species>`` or ``clonal``).
- ``tr-panel.tsv`` (member rows with ``locus_id``, ``genome`` and ``poly_status``),
  ``genome-taxa.tsv`` (``genome, species_cluster``) and ``samples.tsv`` (``sample, source, site``).

A locus belongs to a species (a ``species_cluster``) when a member row of one of the
species' genomes is ``polymorphic``. A locus whose member genomes span more than one
species is excluded: its fragments cannot be attributed to one species.

Cohorts: a genuine cohort is one species and one body site over the ``hmp`` samples; the
control cohort is the control species over every ``salter`` sample; each method-control group
is one cohort of its pseudo-samples at the group's species loci (``clonal`` at the control
species' loci). The consensus is leave-one-out within the cohort.

Outputs:

- ``premise-samples.tsv``: ``cohort, kind, sample, eligible_loci, D``. ``kind`` is
  ``genuine``, ``control``, ``diverse`` or ``clonal``; ``D`` is ``NA`` for a sample that is not
  eligible.
- ``premise-cohorts.tsv``: ``cohort, kind, n_samples, n_eligible, median_D, control_median_D,
  diff, ci_low, ci_high, p, q, evaluable``. ``diff`` is the cohort median minus the control
  median with its 95% percentile bootstrap interval; ``p`` is the one-sided Mann-Whitney
  permutation p; ``q`` is Benjamini-Hochberg over the evaluable genuine cohorts, and over the
  evaluable diverse groups for those. Clonal groups and the control have ``q`` of ``NA``.
- ``premise-gate.tsv``: one row, ``verdict, genuine_verdict, n_evaluable, n_significant,
  controls, control_evaluable, n_control_eligible, n_loci_multispecies``, and the parameters
  ``L, R, min_samples, n_perm, n_boot, seed, alpha, min_cohorts, pass_share``.

``verdict`` is ``pass``, ``fail``, ``invalid`` (a method control failed), ``not_evaluable``,
or ``pass_pending_controls`` / ``fail_pending_controls`` when the method controls are not
supplied. ``controls`` is ``passed``, ``failed``, ``missing`` or ``not_evaluable``.
"""

from __future__ import annotations

import hashlib
import math
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np

from hmp_project.entropy import params
from hmp_project.entropy.tables import write_tsv

SAMPLE_COLUMNS = ("cohort", "kind", "sample", "eligible_loci", "D")
COHORT_COLUMNS = (
    "cohort",
    "kind",
    "n_samples",
    "n_eligible",
    "median_D",
    "control_median_D",
    "diff",
    "ci_low",
    "ci_high",
    "p",
    "q",
    "evaluable",
)
GATE_PARAMS = (
    "L",
    "R",
    "min_samples",
    "n_perm",
    "n_boot",
    "seed",
    "alpha",
    "min_cohorts",
    "pass_share",
)
GATE_COLUMNS = (
    "verdict",
    "genuine_verdict",
    "n_evaluable",
    "n_significant",
    "controls",
    "control_evaluable",
    "n_control_eligible",
    "n_loci_multispecies",
    *GATE_PARAMS,
)

#: The pre-registered values of ``docs/pipeline/premise.md``, set in ``params``.
L = params.PREMISE_L
R = params.PREMISE_R
MIN_SAMPLES = params.PREMISE_MIN_SAMPLES
N_PERM = params.PREMISE_N_PERM
N_BOOT = params.PREMISE_N_BOOT
SEED = params.PREMISE_SEED
ALPHA = params.PREMISE_ALPHA
MIN_COHORTS = params.PREMISE_MIN_COHORTS
PASS_SHARE = params.PREMISE_PASS_SHARE

CONTROL_SPECIES = "Salmonella bongori"
#: The diverse method controls the page names; the clonal group is always required.
DIVERSE_SPECIES = ("Streptococcus pneumoniae", "Streptococcus agalactiae")

Loci = dict[str, dict[int, int]]


@dataclass(frozen=True)
class Options:
    n_loci: int = L
    n_draws: int = R
    min_samples: int = MIN_SAMPLES
    n_perm: int = N_PERM
    n_boot: int = N_BOOT
    seed: int = SEED
    alpha: float = ALPHA
    min_cohorts: int = MIN_COHORTS
    pass_share: float = PASS_SHARE

    def gate_values(self) -> dict:
        return {
            "L": self.n_loci,
            "R": self.n_draws,
            "min_samples": self.min_samples,
            "n_perm": self.n_perm,
            "n_boot": self.n_boot,
            "seed": self.seed,
            "alpha": self.alpha,
            "min_cohorts": self.min_cohorts,
            "pass_share": self.pass_share,
        }


@dataclass(frozen=True)
class SampleScore:
    sample: str
    eligible_loci: int
    d: float  # NaN when the sample is not eligible


@dataclass(frozen=True)
class CohortResult:
    cohort: str
    kind: str
    scores: tuple[SampleScore, ...]
    n_eligible: int
    median_d: float
    control_median_d: float = math.nan
    diff: float = math.nan
    ci_low: float = math.nan
    ci_high: float = math.nan
    p: float = math.nan
    q: float = math.nan
    evaluable: bool = False


@dataclass(frozen=True)
class Gate:
    verdict: str
    genuine_verdict: str
    n_evaluable: int
    n_significant: int
    controls: str
    control_evaluable: bool
    n_control_eligible: int


def rng_for(seed: int, *parts: object) -> np.random.Generator:
    """A generator from the seed and the parts, stable across processes and dict orderings
    (a SHA-256 of the parts, not Python's ``hash``)."""
    digest = hashlib.sha256("\x1f".join(str(p) for p in parts).encode()).digest()
    words = [int.from_bytes(digest[i : i + 4], "big") for i in range(0, 16, 4)]
    return np.random.default_rng([seed, *words])


# --- loci ---------------------------------------------------------------------------------


def assign_loci(
    panel_rows: Iterable[Mapping[str, str]], genome_species: Mapping[str, str]
) -> tuple[dict[str, frozenset[str]], int]:
    """The loci of each species, and how many loci multi-species membership excluded.

    A locus is a species' when one of that species' genomes has a ``polymorphic`` member row
    for it, unless its member genomes (any ``poly_status``) span more than one species.
    """
    member_species: dict[str, set[str]] = defaultdict(set)
    polymorphic: dict[str, set[str]] = defaultdict(set)
    for row in panel_rows:
        genome = row["genome"]
        if genome not in genome_species:
            raise ValueError(f"panel genome {genome!r} is not in the genome-taxa table")
        species = genome_species[genome]
        member_species[row["locus_id"]].add(species)
        if row["poly_status"] == "polymorphic":
            polymorphic[row["locus_id"]].add(species)
    by_species: dict[str, set[str]] = defaultdict(set)
    excluded = 0
    for locus, species in polymorphic.items():
        if len(member_species[locus]) > 1:
            excluded += 1
            continue
        for s in species:
            by_species[s].add(locus)
    return {s: frozenset(loci) for s, loci in by_species.items()}, excluded


# --- consensus and discordance -------------------------------------------------------------


def modal_allele(alleles: Mapping[int, int]) -> int | None:
    """The allele with most reads; a tie goes to the shorter. ``None`` with no fragment."""
    best = None
    for allele, reads in alleles.items():
        if reads <= 0:
            continue
        if best is None or reads > alleles[best] or (reads == alleles[best] and allele < best):
            best = allele
    return best


def loo_consensus(
    modal_counts: Mapping[int, int], own_modal: int | None, *, min_others: int = 2
) -> int | None:
    """The most common modal allele among the other samples; ties to the shorter allele.

    ``modal_counts`` counts every covering sample's modal allele, ``own_modal`` is the
    sample's own (``None`` when it does not cover the locus). ``None`` with fewer than
    ``min_others`` other covering samples.
    """
    counts = dict(modal_counts)
    if own_modal is not None:
        counts[own_modal] -= 1
    if sum(counts.values()) < min_others:
        return None
    best = None
    for allele, n in counts.items():
        if n <= 0:
            continue
        if best is None or n > counts[best] or (n == counts[best] and allele < best):
            best = allele
    return best


def discordance_probabilities(
    sample: Loci, loci: Iterable[str], modal_counts: Mapping[str, Mapping[int, int]]
) -> list[float]:
    """Per eligible locus of ``sample`` (in locus order), the probability that one fragment
    drawn by read weight differs from the leave-one-out consensus."""
    probs: list[float] = []
    for locus in sorted(loci):
        alleles = sample.get(locus)
        if not alleles:
            continue
        own = modal_allele(alleles)
        if own is None:
            continue
        consensus = loo_consensus(modal_counts[locus], own)
        if consensus is None:
            continue
        total = sum(r for r in alleles.values() if r > 0)
        probs.append(1.0 - max(alleles.get(consensus, 0), 0) / total)
    return probs


def mean_discordance(
    probs: list[float], name: str, *, n_loci: int, n_draws: int, seed: int
) -> float:
    """``D``: over ``n_draws`` draws, ``n_loci`` loci without replacement, one fragment each
    (a Bernoulli draw with the locus' discordance probability), the mean discordant fraction."""
    n = len(probs)
    if n < n_loci:
        return math.nan
    q = np.asarray(probs)
    rng = rng_for(seed, "D", name)
    chosen = np.argsort(rng.random((n_draws, n)), axis=1)[:, :n_loci]
    discordant = rng.random((n_draws, n_loci)) < q[chosen]
    return float(discordant.mean())


def score_cohort(
    samples: Mapping[str, Loci], loci: frozenset[str], options: Options
) -> tuple[SampleScore, ...]:
    """``D`` of every sample of a cohort (a ``name -> loci`` mapping) at the cohort's loci."""
    modal_counts: dict[str, Counter] = defaultdict(Counter)
    for sample in samples.values():
        for locus in loci.intersection(sample):
            own = modal_allele(sample[locus])
            if own is not None:
                modal_counts[locus][own] += 1
    scores = []
    for name in sorted(samples):
        probs = discordance_probabilities(samples[name], loci, modal_counts)
        if len(probs) >= options.n_loci:
            d = mean_discordance(
                probs,
                name,
                n_loci=options.n_loci,
                n_draws=options.n_draws,
                seed=options.seed,
            )
        else:
            d = math.nan
        scores.append(SampleScore(name, len(probs), d))
    return tuple(scores)


# --- tests ---------------------------------------------------------------------------------


def permutation_p(
    cohort: np.ndarray, control: np.ndarray, *, n_perm: int, rng: np.random.Generator
) -> float:
    """One-sided Mann-Whitney p (cohort greater than control) from ``n_perm`` label
    permutations: ``(1 + permuted U at least the observed) / (1 + n_perm)``."""
    from scipy.stats import rankdata

    n, m = len(cohort), len(control)
    ranks = rankdata(np.concatenate([cohort, control]))  # ranks do not depend on the labels
    observed = ranks[:n].sum()
    at_least = 0
    done = 0
    chunk = max(1, 2_000_000 // (n + m))
    while done < n_perm:
        k = min(chunk, n_perm - done)
        order = np.argsort(rng.random((k, n + m)), axis=1)[:, :n]
        at_least += int((ranks[order].sum(axis=1) >= observed - 1e-9).sum())
        done += k
    return (1 + at_least) / (1 + n_perm)


def median_difference_ci(
    cohort: np.ndarray, control: np.ndarray, *, n_boot: int, rng: np.random.Generator
) -> tuple[float, float, float]:
    """``(median(cohort) - median(control), low, high)`` with a 95% percentile bootstrap
    interval over ``n_boot`` resamples of each group."""
    diff = float(np.median(cohort) - np.median(control))
    a = rng.integers(0, len(cohort), size=(n_boot, len(cohort)))
    b = rng.integers(0, len(control), size=(n_boot, len(control)))
    boot = np.median(cohort[a], axis=1) - np.median(control[b], axis=1)
    low, high = np.percentile(boot, [2.5, 97.5])
    return diff, float(low), float(high)


def benjamini_hochberg(p: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values, in the input order."""
    n = len(p)
    order = sorted(range(n), key=lambda i: p[i])
    q = [0.0] * n
    running = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        running = min(running, p[i] * n / rank)
        q[i] = running
    return q


def _values(scores: Iterable[SampleScore]) -> np.ndarray:
    return np.array([s.d for s in scores if not math.isnan(s.d)], dtype=float)


def _median(values: np.ndarray) -> float:
    return float(np.median(values)) if len(values) else math.nan


def evaluate_cohort(
    cohort: str,
    kind: str,
    scores: tuple[SampleScore, ...],
    control: tuple[SampleScore, ...],
    options: Options,
) -> CohortResult:
    """A cohort against the control runs: evaluable, the effect and the permutation p."""
    values, control_values = _values(scores), _values(control)
    evaluable = len(values) >= options.min_samples and len(control_values) >= options.min_samples
    result = CohortResult(
        cohort,
        kind,
        scores,
        len(values),
        _median(values),
        _median(control_values),
        evaluable=evaluable,
    )
    if not evaluable:
        return result
    p = permutation_p(
        values,
        control_values,
        n_perm=options.n_perm,
        rng=rng_for(options.seed, "permutation", cohort),
    )
    diff, low, high = median_difference_ci(
        values,
        control_values,
        n_boot=options.n_boot,
        rng=rng_for(options.seed, "bootstrap", cohort),
    )
    return replace(result, diff=diff, ci_low=low, ci_high=high, p=p)


def with_q(results: list[CohortResult]) -> list[CohortResult]:
    """Benjamini-Hochberg ``q`` over the evaluable results; the others keep ``q`` of NaN."""
    live = [i for i, r in enumerate(results) if r.evaluable]
    qs = benjamini_hochberg([results[i].p for i in live])
    out = list(results)
    for i, q in zip(live, qs, strict=True):
        out[i] = replace(out[i], q=q)
    return out


# --- verdict -------------------------------------------------------------------------------


def genuine_verdict(genuine: list[CohortResult], options: Options) -> tuple[str, int, int]:
    """``pass``, ``fail`` or ``not_evaluable`` from the genuine cohorts, with the number of
    evaluable cohorts and of those with ``q`` below alpha."""
    live = [r for r in genuine if r.evaluable]
    significant = sum(r.q < options.alpha for r in live)
    if len(live) < options.min_cohorts:
        return "not_evaluable", len(live), significant
    passed = significant >= options.pass_share * len(live)
    return ("pass" if passed else "fail"), len(live), significant


def _control_failed(r: CohortResult, options: Options) -> bool:
    if not r.evaluable:
        return False
    return r.p < options.alpha if r.kind == "clonal" else not r.q < options.alpha


def method_controls_status(
    methods: list[CohortResult], required: Iterable[str], options: Options
) -> str:
    """``passed``, ``failed``, ``not_evaluable`` or ``missing`` for the method controls.

    A diverse group must give ``q < alpha`` (Benjamini-Hochberg over the diverse groups
    only, already in ``q``); a clonal group must give ``p >= alpha``. Missing is any
    required group absent from ``methods``; a failure outranks a group that is not evaluable.
    """
    by_name = {r.cohort: r for r in methods}
    if any(name not in by_name for name in required):
        return "missing"
    checked = [by_name[name] for name in required]
    if any(_control_failed(r, options) for r in checked):
        return "failed"
    if not all(r.evaluable for r in checked):
        return "not_evaluable"
    return "passed"


def decide(
    genuine: list[CohortResult],
    control: tuple[SampleScore, ...],
    controls: str,
    options: Options,
) -> Gate:
    """The gate: an unevaluable control run set is ``not_evaluable``; a failed method control
    is ``invalid`` whatever the genuine cohorts show; an unevaluable method control or too few
    evaluable cohorts is ``not_evaluable``; missing method controls leave the pass or fail
    pending."""
    base, n_live, n_sig = genuine_verdict(genuine, options)
    n_control = len(_values(control))
    control_ok = n_control >= options.min_samples
    if not control_ok:
        verdict = "not_evaluable"
    elif controls == "failed":
        verdict = "invalid"
    elif controls == "not_evaluable" or base == "not_evaluable":
        verdict = "not_evaluable"
    elif controls == "missing":
        verdict = f"{base}_pending_controls"
    else:
        verdict = base
    return Gate(verdict, base, n_live, n_sig, controls, control_ok, n_control)


# --- the whole run -------------------------------------------------------------------------


def _method_cohorts(
    method_samples: Mapping[str, Loci],
    method_groups: Mapping[str, str],
    species_loci: Mapping[str, frozenset[str]],
    control_loci: frozenset[str],
    control_scores: tuple[SampleScore, ...],
    options: Options,
) -> list[CohortResult]:
    groups: dict[str, dict[str, Loci]] = defaultdict(dict)
    for name, group in method_groups.items():
        groups[group][name] = method_samples.get(name, {})
    results = []
    for group in sorted(groups):
        if group == "clonal":
            kind, loci = "clonal", control_loci
        elif group.startswith("diverse:"):
            kind, loci = "diverse", species_loci.get(group[len("diverse:") :], frozenset())
        else:
            raise ValueError(f"unknown control group {group!r}")
        scores = score_cohort(groups[group], loci, options)
        results.append(evaluate_cohort(group, kind, scores, control_scores, options))
    diverse = with_q([r for r in results if r.kind == "diverse"])
    return diverse + [r for r in results if r.kind != "diverse"]


def run_gate(
    *,
    samples: Mapping[str, Loci],
    meta: Mapping[str, Mapping[str, str]],
    species_loci: Mapping[str, frozenset[str]],
    method_samples: Mapping[str, Loci] | None = None,
    method_groups: Mapping[str, str] | None = None,
    control_species: str = CONTROL_SPECIES,
    diverse_species: Iterable[str] = DIVERSE_SPECIES,
    options: Options | None = None,
) -> tuple[list[CohortResult], Gate]:
    """Every cohort's result (the control first) and the gate. Without ``method_samples`` and
    ``method_groups`` the method controls are missing."""
    options = options or Options()
    control_loci = species_loci.get(control_species, frozenset())
    control_names = [n for n, m in meta.items() if m["source"] == "salter"]
    control_scores = score_cohort(
        {n: samples.get(n, {}) for n in control_names}, control_loci, options
    )
    control_values = _values(control_scores)
    control = CohortResult(
        f"control:{control_species}",
        "control",
        control_scores,
        len(control_values),
        _median(control_values),
        evaluable=len(control_values) >= options.min_samples,
    )

    sites: dict[str, list[str]] = defaultdict(list)
    for name, m in meta.items():
        if m["source"] == "hmp" and m["site"]:
            sites[m["site"]].append(name)
    genuine = []
    for species in sorted(species_loci):
        for site in sorted(sites):
            cohort = {n: samples.get(n, {}) for n in sites[site]}
            scores = score_cohort(cohort, species_loci[species], options)
            genuine.append(
                evaluate_cohort(f"{species}@{site}", "genuine", scores, control_scores, options)
            )
    genuine = with_q(genuine)

    methods: list[CohortResult] = []
    if method_samples is not None and method_groups is not None:
        collisions = set(method_samples) & set(samples)
        if collisions:
            raise ValueError(f"control pseudo-samples reuse sample names: {sorted(collisions)[:3]}")
        methods = _method_cohorts(
            method_samples, method_groups, species_loci, control_loci, control_scores, options
        )
    required = ["clonal", *(f"diverse:{s}" for s in diverse_species)]
    controls = method_controls_status(methods, required, options) if methods else "missing"
    return [control, *genuine, *methods], decide(genuine, control_scores, controls, options)


# --- tables --------------------------------------------------------------------------------


def sample_rows(results: Iterable[CohortResult]) -> list[dict]:
    return [
        {
            "cohort": r.cohort,
            "kind": r.kind,
            "sample": s.sample,
            "eligible_loci": s.eligible_loci,
            "D": s.d,
        }
        for r in results
        for s in r.scores
    ]


def cohort_rows(results: Iterable[CohortResult]) -> list[dict]:
    return [
        {
            "cohort": r.cohort,
            "kind": r.kind,
            "n_samples": len(r.scores),
            "n_eligible": r.n_eligible,
            "median_D": r.median_d,
            "control_median_D": r.control_median_d,
            "diff": r.diff,
            "ci_low": r.ci_low,
            "ci_high": r.ci_high,
            "p": r.p,
            "q": r.q,
            "evaluable": str(r.evaluable).lower(),
        }
        for r in results
    ]


def gate_row(gate: Gate, n_multispecies: int, options: Options) -> dict:
    return {
        "verdict": gate.verdict,
        "genuine_verdict": gate.genuine_verdict,
        "n_evaluable": gate.n_evaluable,
        "n_significant": gate.n_significant,
        "controls": gate.controls,
        "control_evaluable": str(gate.control_evaluable).lower(),
        "n_control_eligible": gate.n_control_eligible,
        "n_loci_multispecies": n_multispecies,
        **options.gate_values(),
    }


def write_outputs(
    results: list[CohortResult],
    gate: Gate,
    n_multispecies: int,
    options: Options,
    *,
    out_samples: Path,
    out_cohorts: Path,
    out_gate: Path,
) -> None:
    write_tsv(out_samples, SAMPLE_COLUMNS, sample_rows(results))
    write_tsv(out_cohorts, COHORT_COLUMNS, cohort_rows(results))
    write_tsv(out_gate, GATE_COLUMNS, [gate_row(gate, n_multispecies, options)])
