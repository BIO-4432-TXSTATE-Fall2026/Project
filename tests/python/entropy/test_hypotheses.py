import numpy as np
import pytest

from hmp_project.entropy import hypotheses


def row(cohort, genus, role, value, depth=100, shared="false", metric="jsd_excess"):
    return {
        "cohort": cohort,
        "genus": genus,
        "role": role,
        "shared": shared,
        "motif_length": 6,
        "median_depth": depth,
        metric: value,
    }


def rows(rng, gap):
    out = []
    for g in range(8):
        for _ in range(10):
            out.append(row("hmp:tongue", f"G{g}", "target", 0.8 + rng.normal(0, 0.05)))
    for g in range(6):
        for _ in range(10):
            out.append(row("salter:all", f"K{g}", "kit", 0.8 - gap + rng.normal(0, 0.05)))
    return out


def test_classify():
    assert hypotheses.classify(row("hmp:stool", "G", "target", 0)) == "genuine"
    assert hypotheses.classify(row("spike:b1@1000", "K", "kit", 0)) == "contaminant"
    assert hypotheses.classify(row("salter:CAMBIO", "S", "bongori", 0)) == "control"
    assert hypotheses.classify(row("hmp:stool", "G", "target", 0, shared="true")) is None
    assert hypotheses.classify(row("hmp:stool", "G", "kit", 0)) is None


def test_headline_separates_clear_gap_and_not_a_null():
    rng = np.random.default_rng(0)
    gap = hypotheses.headline(rows(rng, 0.6), "jsd_excess", rng=rng, n_boot=300)
    assert gap["auc"] == 1.0 and gap["p"] < 0.01 and gap["auc_lo"] > 0.8
    null = hypotheses.headline(rows(rng, 0.0), "jsd_excess", rng=rng, n_boot=300)
    assert 0.2 < null["auc"] < 0.8 and null["p"] > 0.05
    assert null["auc_lo"] <= null["auc"] <= null["auc_hi"]


def test_headline_without_one_class_is_nan():
    only = [row("hmp:stool", "G", "target", 0.5)]
    assert np.isnan(hypotheses.headline(only, "jsd_excess")["auc"])


def test_mixed_model_recovers_class_effect():
    pytest.importorskip("statsmodels")
    rng = np.random.default_rng(1)
    data = rows(rng, 0.4)
    offsets = {r["genus"]: rng.normal(0, 0.1) for r in data}
    for r in data:
        r["jsd_excess"] += offsets[r["genus"]]
        r["median_depth"] = float(rng.integers(20, 200))
        r["motif_length"] = int(rng.integers(2, 7))
    fit = hypotheses.mixed_model(data, "jsd_excess")
    assert fit["status"] in ("ok", "not converged")
    assert fit["coef_contaminant"] == pytest.approx(-0.4, abs=0.1)
    assert hypotheses.mixed_model([], "jsd_excess")["status"].startswith("too few")


def test_titration_reports_auc_per_fraction():
    rng = np.random.default_rng(2)

    def rows_for(fraction):
        out = rows(rng, 0.6 * fraction**2)
        for r in out:
            r["median_depth"] = 100 * fraction
        return out

    result = hypotheses.titration(rows_for, [1.0, 0.1], "jsd_excess", rng=rng, n_boot=50)
    assert [r["fraction"] for r in result] == [1.0, 0.1]
    assert result[0]["median_depth"] == 100 and result[1]["median_depth"] == 10
    assert result[0]["auc"] > result[1]["auc"]


def synthetic_distances(rng, n_per, groups, shift):
    labels = [g for g in range(groups) for _ in range(n_per)]
    points = np.array([[shift * g + rng.normal(0, 1)] for g in labels])
    return np.abs(points - points.T), [f"g{g}" for g in labels]


def test_permanova_detects_structure_and_not_noise():
    rng = np.random.default_rng(0)
    d, labels = synthetic_distances(rng, 10, 3, 5.0)
    out = hypotheses.permanova(d, labels, n_perm=199, rng=rng)
    assert out["p"] == pytest.approx(1 / 200) and out["r2"] > 0.7 and out["pseudo_f"] > 20
    assert out["gap"] > 0 and out["n_groups"] == 3
    d, labels = synthetic_distances(rng, 10, 3, 0.0)
    out = hypotheses.permanova(d, labels, n_perm=199, rng=rng)
    assert out["p"] > 0.05 and out["r2"] < 0.3


def test_permanova_matches_hand_computed_pseudo_f():
    # Two groups on a line at 0,1 and 10,11: SS_W = 0.5 + 0.5, SS_T = 122.
    pts = np.array([0.0, 1.0, 10.0, 11.0])
    d = np.abs(pts[:, None] - pts[None, :])
    out = hypotheses.permanova(d, ["a", "a", "b", "b"], n_perm=10, rng=np.random.default_rng(0))
    ss_t = 0.5 * ((pts - pts.mean()) ** 2).sum() * 2 / 1
    assert out["pseudo_f"] == pytest.approx(((ss_t - 1.0) / 1) / (1.0 / 2))
    assert out["r2"] == pytest.approx(1 - 1.0 / ss_t)


def test_strata_confine_permutations():
    rng = np.random.default_rng(0)
    d, labels = synthetic_distances(rng, 6, 2, 8.0)
    strata = ["s" if i % 2 else "t" for i in range(len(labels))]
    out = hypotheses.permanova(d, labels, strata=strata, n_perm=99, rng=rng)
    assert out["p"] <= 0.1


def make_loci(rng, allele_for, n_loci=30, depth=30):
    out = {}
    for locus in range(n_loci):
        counts = {allele_for(locus): depth}
        out[f"L{locus}"] = counts
    return out


def test_h2_separates_kits_but_not_duplicate_kit_batches():
    rng = np.random.default_rng(0)
    samples, kit, dup = {}, {}, {}
    for k, shift in (("A", 0), ("B", 6)):
        for i in range(5):
            name = f"{k}{i}"
            samples[name] = make_loci(rng, lambda locus, s=shift: 12 + s)
            kit[name] = k
    for i in range(5):
        for k in ("A", "A2"):
            name = f"{k}d{i}"
            dup[name] = make_loci(rng, lambda locus: 12)
    kit_result = hypotheses.h2(samples, kit, n_perm=99, rng=rng)
    assert kit_result["p"] <= 0.02 and kit_result["r2"] > 0.9
    dup_result = hypotheses.h2(dup, {n: n[:-2] for n in dup}, n_perm=99, rng=rng)
    assert dup_result["gap"] == pytest.approx(0)


def test_sample_distances_use_only_loci_seen_in_two_groups():
    samples = {
        "a1": {"L1": {12: 9}, "only_a": {12: 9}},
        "a2": {"L1": {12: 9}, "only_a": {18: 9}},
        "b1": {"L1": {18: 9}},
    }
    groups = {"a1": "A", "a2": "A", "b1": "B"}
    names, d, info = hypotheses.sample_distances(samples, groups)
    assert names == ["a1", "a2", "b1"] and info["loci"] == 1
    assert d[0, 1] == pytest.approx(0)
    assert d[0, 2] == pytest.approx(np.log(2))
