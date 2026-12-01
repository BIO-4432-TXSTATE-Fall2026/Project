"""The premise gate: consensus, eligibility, discordance, the tests and the verdict."""

import math

import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project.entropy import premise
from hmp_project.entropy.premise import CohortResult, Options, SampleScore

FAST = Options(n_loci=10, n_draws=50, n_perm=500, n_boot=200)


def sample_of(alleles_by_locus):
    return {locus: dict(alleles) for locus, alleles in alleles_by_locus.items()}


def cohort_of(n_samples, loci, allele_of):
    return {f"s{i}": {locus: {allele_of(i, locus): 5} for locus in loci} for i in range(n_samples)}


def diverse(i, locus):
    return 20 + int(np.random.default_rng([i, hash_free(locus)]).integers(0, 4))


def hash_free(text):
    return sum(ord(c) * 31**k for k, c in enumerate(text)) % 1_000_003


def clonal(_i, _locus):
    return 20


def result(name, kind, *, p=0.001, q=0.001, evaluable=True):
    scores = tuple(SampleScore(f"{name}{i}", 30, 0.5) for i in range(5))
    return CohortResult(name, kind, scores, 5, 0.5, 0.0, 0.5, 0.4, 0.6, p, q, evaluable)


def test_modal_allele_ties_go_to_the_shorter():
    assert premise.modal_allele({30: 4, 27: 4, 33: 1}) == 27
    assert premise.modal_allele({30: 0}) is None
    assert premise.modal_allele({}) is None


def test_consensus_is_leave_one_out():
    counts = {30: 3, 27: 1}
    assert premise.loo_consensus(counts, 30) == 30  # others: 30 x2, 27 x1
    assert premise.loo_consensus(counts, 27) == 30
    # leaving the only 27 out leaves 30 alone; leaving a 30 out leaves a 2-1 vote
    assert premise.loo_consensus({30: 1, 27: 1, 33: 1}, 33) == 27  # tie goes to the shorter
    assert premise.loo_consensus({30: 2}, 30) is None  # one other sample
    assert premise.loo_consensus({30: 2}, None) == 30  # the sample does not cover the locus
    assert premise.loo_consensus({30: 1}, None) is None


def test_consensus_needs_two_other_covering_samples():
    samples = cohort_of(3, ["L1"], clonal)
    scores = premise.score_cohort(samples, frozenset(["L1"]), Options(n_loci=1, n_draws=5))
    assert [s.eligible_loci for s in scores] == [1, 1, 1]
    samples = cohort_of(2, ["L1"], clonal)
    scores = premise.score_cohort(samples, frozenset(["L1"]), Options(n_loci=1, n_draws=5))
    assert [s.eligible_loci for s in scores] == [0, 0]
    assert all(math.isnan(s.d) for s in scores)


def test_eligibility_needs_L_loci_with_a_consensus_and_a_fragment():
    loci = [f"L{i}" for i in range(20)]
    samples = cohort_of(4, loci, clonal)
    samples["s0"] = {k: v for k, v in samples["s0"].items() if k != "L0"}
    samples["s1"]["L1"] = {20: 0}  # no fragment: does not count
    scores = {s.sample: s for s in premise.score_cohort(samples, frozenset(loci), Options())}
    assert scores["s0"].eligible_loci == 19 and math.isnan(scores["s0"].d)
    assert scores["s1"].eligible_loci == 19 and math.isnan(scores["s1"].d)
    assert scores["s2"].eligible_loci == 20 and scores["s2"].d == 0.0
    # s2's loci are only usable because the other samples cover them
    assert scores["s3"].eligible_loci == 20


def test_clonal_cohort_has_zero_D_and_disagreeing_cohort_does_not():
    loci = [f"L{i}" for i in range(30)]
    flat = premise.score_cohort(cohort_of(6, loci, clonal), frozenset(loci), FAST)
    assert {s.d for s in flat} == {0.0}
    mixed = premise.score_cohort(cohort_of(6, loci, diverse), frozenset(loci), FAST)
    assert min(s.d for s in mixed) > 0.3


def test_D_is_deterministic_and_independent_of_dict_order():
    loci = [f"L{i}" for i in range(30)]
    samples = cohort_of(6, loci, diverse)
    a = premise.score_cohort(samples, frozenset(loci), FAST)
    reordered = {k: dict(reversed(list(v.items()))) for k, v in reversed(list(samples.items()))}
    b = premise.score_cohort(reordered, frozenset(loci), FAST)
    assert a == b
    other = premise.score_cohort(samples, frozenset(loci), Options(**{**FAST.__dict__, "seed": 2}))
    assert a != other


def test_D_does_not_grow_with_depth():
    loci = [f"L{i}" for i in range(30)]
    samples = {f"s{i}": {locus: {20: 6, 21 + i % 2: 4} for locus in loci} for i in range(6)}
    deep = {k: {locus: {a: 10 * r for a, r in v.items()} for locus, v in s.items()}
            for k, s in samples.items()}  # fmt: skip
    a = premise.score_cohort(samples, frozenset(loci), FAST)
    b = premise.score_cohort(deep, frozenset(loci), FAST)
    assert [s.d for s in a] == [s.d for s in b]
    # the per-locus probability is read-count free: 4 of 10 fragments differ
    probs = premise.discordance_probabilities(
        deep["s0"], loci, {locus: {20: 5, 21: 1} for locus in loci}
    )
    assert probs and all(p == pytest.approx(0.4) for p in probs)


def test_D_expectation_matches_the_discordance_probability():
    loci = [f"L{i}" for i in range(40)]
    samples = {f"s{i}": {locus: {20: 7, 21: 3} for locus in loci} for i in range(5)}
    scores = premise.score_cohort(samples, frozenset(loci), Options(n_loci=20, n_draws=2000))
    assert all(s.d == pytest.approx(0.3, abs=0.02) for s in scores)


def test_loci_of_several_species_are_excluded():
    rows = [
        {"locus_id": "A", "genome": "g1", "poly_status": "polymorphic"},
        {"locus_id": "A", "genome": "g2", "poly_status": "monomorphic"},
        {"locus_id": "B", "genome": "g1", "poly_status": "polymorphic"},
        {"locus_id": "B", "genome": "g3", "poly_status": "monomorphic"},  # another species
        {"locus_id": "C", "genome": "g3", "poly_status": "polymorphic"},
        {"locus_id": "D", "genome": "g1", "poly_status": "monomorphic"},
        {"locus_id": "E", "genome": "g1", "poly_status": "polymorphic"},
        {"locus_id": "E", "genome": "g3", "poly_status": "polymorphic"},  # both polymorphic
    ]
    species = {"g1": "S one", "g2": "S one", "g3": "S two"}
    loci, excluded = premise.assign_loci(rows, species)
    assert loci == {"S one": frozenset("A"), "S two": frozenset("C")}
    assert excluded == 2


def test_a_panel_genome_without_taxa_is_an_error():
    rows = [{"locus_id": "A", "genome": "gx", "poly_status": "polymorphic"}]
    with pytest.raises(ValueError, match="gx"):
        premise.assign_loci(rows, {})


def test_benjamini_hochberg():
    q = premise.benjamini_hochberg([0.01, 0.04, 0.03, 0.5])
    assert q == pytest.approx([0.04, 0.0533333, 0.0533333, 0.5])
    assert premise.benjamini_hochberg([0.2]) == [0.2]


def test_permutation_p_separates_and_is_reproducible():
    high, low = np.linspace(0.5, 0.6, 8), np.linspace(0.0, 0.1, 8)
    rng = lambda: np.random.default_rng(1)  # noqa: E731
    p = premise.permutation_p(high, low, n_perm=2000, rng=rng())
    assert p < 0.005
    assert p == premise.permutation_p(high, low, n_perm=2000, rng=rng())
    assert premise.permutation_p(low, high, n_perm=2000, rng=rng()) > 0.99
    same = premise.permutation_p(low, low.copy(), n_perm=2000, rng=rng())
    assert 0.4 < same < 0.7  # ties: the observed U is the null's median


def test_median_difference_ci_brackets_the_difference():
    high, low = np.linspace(0.5, 0.6, 9), np.linspace(0.0, 0.1, 9)
    diff, lo, hi = premise.median_difference_ci(high, low, n_boot=500, rng=np.random.default_rng(1))
    assert diff == pytest.approx(0.5)
    assert lo <= diff <= hi


def test_cohort_is_not_evaluable_below_five_eligible_samples():
    control = tuple(SampleScore(f"c{i}", 30, 0.0) for i in range(6))
    few = (
        *(SampleScore(f"s{i}", 30, 0.5) for i in range(4)),
        SampleScore("s4", 3, math.nan),
    )
    r = premise.evaluate_cohort("x", "genuine", few, control, FAST)
    assert not r.evaluable and math.isnan(r.p) and r.n_eligible == 4
    r = premise.evaluate_cohort("x", "genuine", control, control[:4], FAST)
    assert not r.evaluable  # too few control runs


@pytest.mark.parametrize(
    ("q_values", "verdict", "significant"),
    [
        ([0.01, 0.01, 0.01], "pass", 3),
        ([0.01, 0.01, 0.2, 0.2], "pass", 2),  # exactly half
        ([0.01, 0.2, 0.2, 0.2], "fail", 1),
        ([0.2, 0.2, 0.2], "fail", 0),
        ([0.01, 0.01], "not_evaluable", 2),
    ],
)
def test_genuine_verdict(q_values, verdict, significant):
    genuine = [result(f"c{i}", "genuine", q=q) for i, q in enumerate(q_values)]
    genuine.append(result("skipped", "genuine", evaluable=False, q=math.nan))
    got = premise.genuine_verdict(genuine, FAST)
    assert got == (verdict, len(q_values), significant)


CONTROL = tuple(SampleScore(f"c{i}", 30, 0.0) for i in range(6))
PASSING = [result(f"c{i}", "genuine") for i in range(3)]
METHODS = [
    result("diverse:Streptococcus pneumoniae", "diverse"),
    result("diverse:Streptococcus agalactiae", "diverse"),
    result("clonal", "clonal", p=0.5, q=math.nan),
]
REQUIRED = ["clonal", *(f"diverse:{s}" for s in premise.DIVERSE_SPECIES)]


def test_method_controls_status():
    assert premise.method_controls_status(METHODS, REQUIRED, FAST) == "passed"
    assert premise.method_controls_status(METHODS[:2], REQUIRED, FAST) == "missing"
    weak = [result("diverse:Streptococcus pneumoniae", "diverse", q=0.2), *METHODS[1:]]
    assert premise.method_controls_status(weak, REQUIRED, FAST) == "failed"
    inflated = [*METHODS[:2], result("clonal", "clonal", p=0.01, q=math.nan)]
    assert premise.method_controls_status(inflated, REQUIRED, FAST) == "failed"
    unevaluable = [*METHODS[:2], result("clonal", "clonal", evaluable=False, p=math.nan)]
    assert premise.method_controls_status(unevaluable, REQUIRED, FAST) == "not_evaluable"
    both = [result("diverse:Streptococcus pneumoniae", "diverse", q=0.2), unevaluable[2]]
    assert premise.method_controls_status([*both, METHODS[1]], REQUIRED, FAST) == "failed"


@pytest.mark.parametrize(
    ("genuine", "controls", "control", "verdict"),
    [
        (PASSING, "passed", CONTROL, "pass"),
        ([result("a", "genuine", q=0.5)] * 3, "passed", CONTROL, "fail"),
        (PASSING, "failed", CONTROL, "invalid"),
        ([result("a", "genuine", q=0.5)] * 3, "failed", CONTROL, "invalid"),
        (PASSING, "missing", CONTROL, "pass_pending_controls"),
        ([result("a", "genuine", q=0.5)] * 3, "missing", CONTROL, "fail_pending_controls"),
        (PASSING[:2], "passed", CONTROL, "not_evaluable"),
        (PASSING[:2], "missing", CONTROL, "not_evaluable"),
        (PASSING, "not_evaluable", CONTROL, "not_evaluable"),
        (PASSING, "passed", CONTROL[:4], "not_evaluable"),
        (PASSING, "failed", CONTROL[:4], "not_evaluable"),
    ],
)
def test_decide(genuine, controls, control, verdict):
    assert premise.decide(genuine, control, controls, FAST).verdict == verdict


# --- the whole run on a synthetic study ------------------------------------------------------

SITES = ("stool", "tongue", "plaque")
GENUINE_SPECIES = ("Alpha one", "Beta two", "Gamma three")


def study(*, genuine_allele, n_hosts=6, n_loci=30):
    loci = {
        s: frozenset(f"{s[0]}{i}" for i in range(n_loci))
        for s in (*GENUINE_SPECIES, premise.CONTROL_SPECIES, *premise.DIVERSE_SPECIES)
    }
    samples, meta = {}, {}
    for site in SITES:
        for h in range(n_hosts):
            name = f"{site}{h}"
            meta[name] = {"sample": name, "source": "hmp", "site": site}
            samples[name] = {
                locus: {genuine_allele(h, locus): 5} for s in GENUINE_SPECIES for locus in loci[s]
            }
    for r in range(n_hosts):
        name = f"run{r}"
        meta[name] = {"sample": name, "source": "salter", "site": ""}
        samples[name] = {locus: {20: 4} for locus in loci[premise.CONTROL_SPECIES]}
    return samples, meta, loci


def method_inputs(pseudo_allele):
    samples, groups = {}, {}
    for group in ("clonal", *(f"diverse:{s}" for s in premise.DIVERSE_SPECIES)):
        species = premise.CONTROL_SPECIES if group == "clonal" else group.removeprefix("diverse:")
        for i in range(6):
            name = f"sim-{group}-{i}"
            groups[name] = group
            samples[name] = {f"{species[0]}{k}": {pseudo_allele(group, i, k): 3} for k in range(30)}
    return samples, groups


def spread(h, locus):
    return diverse(h, locus)


def spread_pseudo(group, i, k):
    return 20 if group == "clonal" else diverse(i, f"{group}{k}")


def test_gate_passes_with_valid_controls():
    samples, meta, loci = study(genuine_allele=spread)
    pseudo, groups = method_inputs(spread_pseudo)
    cohorts, gate = premise.run_gate(
        samples=samples,
        meta=meta,
        species_loci=loci,
        method_samples=pseudo,
        method_groups=groups,
        options=FAST,
    )
    assert gate.verdict == "pass"
    assert (gate.n_evaluable, gate.n_significant, gate.controls) == (9, 9, "passed")
    assert sum(r.kind == "genuine" and r.evaluable for r in cohorts) == 9
    assert cohorts[0].kind == "control" and cohorts[0].median_d == 0.0
    genuine = [r for r in cohorts if r.kind == "genuine" and r.evaluable]
    assert all(r.q < 0.05 and r.diff > 0.3 and r.ci_low <= r.diff <= r.ci_high for r in genuine)


def test_gate_without_method_controls_is_pending():
    samples, meta, loci = study(genuine_allele=spread)
    _, gate = premise.run_gate(samples=samples, meta=meta, species_loci=loci, options=FAST)
    assert (gate.verdict, gate.controls) == ("pass_pending_controls", "missing")


def test_gate_fails_when_genuine_cohorts_look_clonal():
    samples, meta, loci = study(genuine_allele=lambda h, locus: 20)
    pseudo, groups = method_inputs(spread_pseudo)
    _, gate = premise.run_gate(
        samples=samples,
        meta=meta,
        species_loci=loci,
        method_samples=pseudo,
        method_groups=groups,
        options=FAST,
    )
    assert (gate.verdict, gate.n_significant) == ("fail", 0)


def test_gate_is_invalid_when_the_simulation_inflates_discordance():
    samples, meta, loci = study(genuine_allele=spread)
    pseudo, groups = method_inputs(lambda group, i, k: spread_pseudo("x", i, k))
    _, gate = premise.run_gate(
        samples=samples,
        meta=meta,
        species_loci=loci,
        method_samples=pseudo,
        method_groups=groups,
        options=FAST,
    )
    assert (gate.verdict, gate.controls, gate.genuine_verdict) == ("invalid", "failed", "pass")


def test_gate_is_not_evaluable_without_control_runs():
    samples, meta, loci = study(genuine_allele=spread)
    samples = {k: v for k, v in samples.items() if not k.startswith("run")}
    _, gate = premise.run_gate(samples=samples, meta=meta, species_loci=loci, options=FAST)
    assert gate.verdict == "not_evaluable" and not gate.control_evaluable


def test_pseudo_samples_may_not_reuse_sample_names():
    samples, meta, loci = study(genuine_allele=spread)
    with pytest.raises(ValueError, match="reuse"):
        premise.run_gate(
            samples=samples,
            meta=meta,
            species_loci=loci,
            method_samples={"run0": {}},
            method_groups={"run0": "clonal"},
            options=FAST,
        )


def test_unknown_control_group_is_an_error():
    samples, meta, loci = study(genuine_allele=spread)
    with pytest.raises(ValueError, match="control group"):
        premise.run_gate(
            samples=samples,
            meta=meta,
            species_loci=loci,
            method_samples={"x": {}},
            method_groups={"x": "other"},
            options=FAST,
        )


def test_output_tables_have_the_documented_columns(tmp_path):
    samples, meta, loci = study(genuine_allele=spread)
    cohorts, gate = premise.run_gate(samples=samples, meta=meta, species_loci=loci, options=FAST)
    out = {k: tmp_path / f"{k}.tsv" for k in ("samples", "cohorts", "gate")}
    premise.write_outputs(
        cohorts,
        gate,
        3,
        FAST,
        out_samples=out["samples"],
        out_cohorts=out["cohorts"],
        out_gate=out["gate"],
    )
    header = lambda k: out[k].read_text().splitlines()[0].split("\t")  # noqa: E731
    assert header("samples") == ["cohort", "kind", "sample", "eligible_loci", "D"]
    assert header("cohorts") == list(premise.COHORT_COLUMNS)
    assert header("gate") == list(premise.GATE_COLUMNS)
    row = dict(
        zip(header("gate"), out["gate"].read_text().splitlines()[1].split("\t"), strict=True)
    )
    assert row["verdict"] == "pass_pending_controls" and row["n_loci_multispecies"] == "3"
    assert (row["L"], row["R"]) == ("10", "50")
