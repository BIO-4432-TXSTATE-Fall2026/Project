import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project.explore import summary


def frame(rng, genera, per_genus, shift, feature="x"):
    rows = []
    for genus in genera:
        offset = rng.normal(0, 0.3)
        rows += [
            {"genus": genus, feature: rng.normal(shift + offset, 1), "rep_length": 30.0}
            for _ in range(per_genus)
        ]
    return rows


def contrast(positive, negative, n_boot=50, seed=0):
    return summary.contrast_rows(
        "panel",
        positive,
        negative,
        ["x"],
        "rep_length",
        n_boot=n_boot,
        rng=np.random.default_rng(seed),
    )


def test_auc_swap_gives_complement():
    rng = np.random.default_rng(0)
    a, b = rng.normal(1, 1, 40), rng.normal(0, 1, 60)
    assert summary.auc(a, b) == pytest.approx(1 - summary.auc(b, a))
    assert summary.auc(a, b) > 0.5


def test_contrast_swap_gives_complement_with_ties():
    rng = np.random.default_rng(1)
    pos = frame(rng, "ABCDE", 6, 1.0)
    neg = frame(rng, "FGHIJ", 6, 0.0)
    pos[0]["x"] = neg[0]["x"]
    forward = contrast(pos, neg)[0]
    backward = contrast(neg, pos)[0]
    assert forward["auc"] == pytest.approx(1 - backward["auc"])
    assert forward["stratum"] == "all"
    assert forward["n_contaminant"] == 30 and forward["n_genera_g"] == 5


def test_strata_follow_length_bins():
    rng = np.random.default_rng(2)
    pos, neg = frame(rng, "AB", 5, 1.0), frame(rng, "CD", 5, 0.0)
    for row in pos[:5]:
        row["rep_length"] = 50.0
    # The genuine rows are all in 25-36, so 37-60 has no contrast.
    assert {r["stratum"] for r in contrast(pos, neg)} == {"all", "25-36"}
    assert {r["n_contaminant"] for r in contrast(pos, neg) if r["stratum"] == "25-36"} == {5}


def test_bootstrap_resamples_genera_not_loci():
    rng = np.random.default_rng(3)
    pos = frame(rng, ["A"], 30, 1.0)
    neg = frame(rng, ["B"], 30, 0.0)
    row = contrast(pos, neg, n_boot=100)[0]
    # One genus per class: every resample is the data itself, so the interval is a point.
    assert row["auc_lo"] == row["auc_hi"] == pytest.approx(row["auc"])
    many = contrast(frame(rng, "ABCDEFGH", 4, 1.0), frame(rng, "STUVWXYZ", 4, 0.0), n_boot=200)[0]
    assert many["auc_lo"] < many["auc_hi"]


def test_nmi_of_a_feature_with_itself_is_one():
    x = np.random.default_rng(4).normal(size=2000)
    value, n = summary.nmi(x, x, 8)
    assert value == pytest.approx(1.0)
    assert n == 2000


def test_nmi_of_independent_features_is_near_zero():
    rng = np.random.default_rng(5)
    value, _ = summary.nmi(rng.normal(size=20000), rng.normal(size=20000), 8)
    assert value < 0.01


def test_nmi_of_a_constant_is_na():
    value, _ = summary.nmi(np.ones(50), np.arange(50.0), 8)
    assert np.isnan(value)


def test_conditional_mi_is_zero_when_the_bin_explains_the_class():
    rng = np.random.default_rng(6)
    strata = np.array(["a"] * 5000 + ["b"] * 5000)
    labels = np.array([0] * 5000 + [1] * 5000)
    values = np.where(strata == "a", 0.0, 5.0) + rng.normal(0, 0.1, 10000)
    assert summary.mutual_information(summary.quantile_codes(values, 8), labels) > 0.9
    assert summary.conditional_mi(values, labels, strata, 8) < 0.01
