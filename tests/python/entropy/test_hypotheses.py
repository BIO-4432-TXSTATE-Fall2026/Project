import itertools
import math

import numpy as np
import pytest

from hmp_project.entropy import hypotheses

_LOCI = itertools.count()


def row(cohort, genus, role, value, depth=100, shared="false", metric="jsd_excess"):
    return {
        "cohort": cohort,
        "locus_id": f"L{next(_LOCI)}",
        "genus": genus,
        "role": role,
        "shared": shared,
        "motif_length": 6,
        "median_depth": depth,
        "n_samples": 4,
        "reads": 40,
        metric: value,
    }


def rows(rng, gap):
    out = []
    for g in range(8):
        for _ in range(10):
            out.append(row("hmp:tongue", f"G{g}", "target", 0.8 + rng.normal(0, 0.05)))
    for g in range(6):
        for _ in range(10):
            out.append(row("salter:KitA", f"K{g}", "kit", 0.8 - gap + rng.normal(0, 0.05)))
    return out


def test_classify():
    assert hypotheses.classify(row("hmp:stool", "G", "target", 0)) == "genuine"
    assert hypotheses.classify(row("spike:b1@1000", "K", "kit", 0)) == "contaminant"
    assert hypotheses.classify(row("salter:KitA", "K", "kit", 0)) == "contaminant"
    assert hypotheses.classify(row("salter:all", "S", "bongori", 0)) == "control"
    assert hypotheses.classify(row("salter:all", "K", "kit", 0)) is None
    assert hypotheses.classify(row("salter:KitA", "S", "bongori", 0)) is None
    assert hypotheses.classify(row("spike:b1@1000", "S", "bongori", 0)) is None
    assert hypotheses.classify(row("hmp:stool", "S", "bongori", 0)) is None
    assert hypotheses.classify(row("hmp:stool", "G", "target", 0, shared="true")) is None
    assert hypotheses.classify(row("hmp:stool", "G", "kit", 0)) is None
    assert hypotheses.classify(row("clone:Spyogenes-SF370", "G", "target", 0)) == "isolate"
    assert (
        hypotheses.classify(row("clone:Spyogenes-SF370", "G", "target", 0, shared="true")) is None
    )
    assert hypotheses.classify(row("clone:Spyogenes-SF370", "G", "kit", 0)) is None


def test_headline_separates_clear_gap_and_not_a_null():
    rng = np.random.default_rng(0)
    gap = hypotheses.headline(rows(rng, 0.6), "jsd_excess", rng=rng, n_boot=300)
    assert gap["auc"] == 1.0 and gap["p"] < 0.01 and gap["auc_lo"] > 0.8
    null = hypotheses.headline(rows(rng, 0.0), "jsd_excess", rng=rng, n_boot=300)
    assert 0.2 < null["auc"] < 0.8 and null["p"] > 0.05
    assert null["auc_lo"] <= null["auc"] <= null["auc_hi"]


def test_headline_p_is_exact_and_nan_below_two_genera():
    rng = np.random.default_rng(0)
    data = [row("hmp:stool", f"G{i}", "target", 1.0 + i) for i in range(6)]
    data.append(row("salter:all", "S", "bongori", 0.0))
    one = hypotheses.headline(data, "jsd_excess", other="control", rng=rng)
    assert one["auc"] == 1.0 and one["n_other"] == 1
    assert all(np.isnan(one[k]) for k in ("p", "u", "auc_lo", "auc_hi"))
    data.append(row("salter:all", "S2", "bongori", 0.5))
    two = hypotheses.headline(data, "jsd_excess", other="control", rng=rng, n_boot=20)
    # 6 genuine vs 2 control, complete separation: exact two-sided p = 2 / C(8, 2).
    assert two["p"] == pytest.approx(2 / 28)


def test_headline_without_one_class_is_nan():
    only = [row("hmp:stool", "G", "target", 0.5)]
    assert np.isnan(hypotheses.headline(only, "jsd_excess")["auc"])


def tiered_rows(rng):
    """Genuine loci near 0.8; catalog contaminants far below, species ones overlapping."""
    out = [r for r in rows(rng, 0.0) if r["role"] == "target"]
    for tier, level, n_samples in (("catalog", 0.1, 4), ("species", 0.8, 1), ("strain", 0.5, 4)):
        for g in range(5):
            for _ in range(6):
                r = row("spike:b1@1000", f"{tier[0]}{g}", "kit", level + rng.normal(0, 0.05))
                out.append({**r, "tier": tier, "n_samples": n_samples})
    out.append({**row("salter:KitA", "S", "kit", 0.0), "tier": ""})
    return out


def test_only_tier_keeps_genuine_rows_and_the_tiers_contaminants():
    data = tiered_rows(np.random.default_rng(0))
    kept = hypotheses.only_tier(data, "catalog")
    assert {r["tier"] for r in kept if hypotheses.classify(r) == "contaminant"} == {"catalog"}
    assert sum(hypotheses.classify(r) == "genuine" for r in kept) == 80


def test_headline_per_tier_differs_by_tier():
    rng = np.random.default_rng(0)
    data = tiered_rows(rng)
    auc = {
        t: hypotheses.headline(hypotheses.only_tier(data, t), "jsd_excess", rng=rng, n_boot=50)
        for t in ("catalog", "strain", "species")
    }
    assert auc["catalog"]["auc"] == auc["strain"]["auc"] == 1.0
    assert 0.2 < auc["species"]["auc"] < 0.8
    assert {a["n_other"] for a in auc.values()} == {5}


def test_tier_measurable_counts_rows_by_tier_and_depth():
    from hmp_project.entropy import analysis

    data = tiered_rows(np.random.default_rng(0))
    data += [{**r, "cohort": "spike:b1@100"} for r in data if r.get("tier") == "species"]
    out = {
        (r["tier"], r["spike_depth"]): r for r in analysis.tier_measurable_rows(data, min_samples=3)
    }
    catalog = out[("catalog", 1000)]
    assert (catalog["n_cohort_loci"], catalog["n_measurable"]) == (30, 30)
    assert catalog["n_genera_measurable"] == 5
    species = out[("species", 1000)]
    assert (species["n_cohort_loci"], species["n_measurable"]) == (30, 0)
    assert species["n_genera_measurable"] == 0
    assert out[("species", 100)]["n_cohort_loci"] == 30
    assert out[("catalog", 100)]["n_cohort_loci"] == 0
    assert {r["analysis"] for r in out.values()} == {"tier_measurable"}


def test_mixed_model_recovers_class_effect():
    pytest.importorskip("statsmodels")
    rng = np.random.default_rng(1)
    data = rows(rng, 0.4)
    offsets = {r["genus"]: rng.normal(0, 0.1) for r in data}
    for r in data:
        r["jsd_excess"] += offsets[r["genus"]]
        r["n_samples"] = 5
        r["reads"] = float(rng.integers(100, 1000))
        r["median_depth"] = 1e7 if r["role"] == "target" else 1e3
        r["motif_length"] = int(rng.integers(2, 7))
    fit = hypotheses.mixed_model(data, "jsd_excess")
    assert fit["status"] in ("ok", "not converged")
    assert fit["coef_contaminant"] == pytest.approx(-0.4, abs=0.1)
    assert "coef_log_fragments" in fit and "coef_log_depth" not in fit
    assert hypotheses.mixed_model([], "jsd_excess")["status"].startswith("too few")


def test_mixed_model_covariate_is_fragments_per_sample_not_depth():
    pytest.importorskip("statsmodels")
    rng = np.random.default_rng(3)
    data = rows(rng, 0.3)
    for r in data:
        r["n_samples"] = 4
        r["motif_length"] = int(rng.integers(2, 7))
        r["reads"] = float(rng.integers(40, 400))
        r["median_depth"] = 1e7 if r["role"] == "target" else 1e3
        r["jsd_excess"] += 0.1 * math.log(r["reads"] / r["n_samples"])
    fit = hypotheses.mixed_model(data, "jsd_excess")
    assert fit["coef_log_fragments"] == pytest.approx(0.1, abs=0.05)
    empty = [{**r, "reads": 0} for r in data]
    assert hypotheses.mixed_model(empty, "jsd_excess")["n_loci"] == 0
    assert (
        hypotheses.mixed_model([{**r, "n_samples": 0} for r in data], "jsd_excess")["n_loci"] == 0
    )


def test_mixed_model_collapses_to_one_row_per_class_and_locus():
    pytest.importorskip("statsmodels")
    rng = np.random.default_rng(4)
    data = []
    for g in range(4):
        for locus in range(5):
            for cohort in ("hmp:stool", "hmp:tongue", "hmp:gut"):
                data.append(
                    {
                        **row(cohort, f"G{g}", "target", 0.8 + rng.normal(0, 0.05)),
                        "locus_id": f"T{g}.{locus}",
                        "motif_length": 3 + locus,
                    }
                )
            for cohort in ("spike:b1@1000", "spike:b2@1000", "salter:KitA"):
                data.append(
                    {
                        **row(cohort, f"K{g}", "kit", 0.2 + rng.normal(0, 0.05)),
                        "locus_id": f"K{g}.{locus}",
                        "motif_length": 3 + locus,
                    }
                )
    fit = hypotheses.mixed_model(data, "jsd_excess")
    assert fit["n_loci"] == 40


def test_headline_all_ties_has_no_interval():
    tied = [row("hmp:stool", f"G{i}", "target", 0.5) for i in range(3)]
    tied += [row("salter:KitA", f"K{i}", "kit", 0.5) for i in range(3)]
    out = hypotheses.headline(tied, "jsd_excess", n_boot=20, rng=np.random.default_rng(0))
    assert out["auc"] == 0.5
    assert np.isnan(out["auc_lo"]) and np.isnan(out["auc_hi"])


def test_titration_reports_auc_per_fraction():
    rng = np.random.default_rng(2)

    def rows_for(fraction):
        out = rows(rng, 0.6 * fraction**2)
        for r in out:
            genuine = r["role"] == "target"
            r["median_depth"] = 100 * fraction if genuine else 1e6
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


def test_permanova_without_data_is_nan():
    out = hypotheses.permanova(np.zeros((4, 4)), ["a", "a", "b", "b"], n_perm=9)
    assert out["n"] == 4 and out["n_groups"] == 2
    assert all(np.isnan(out[k]) for k in ("pseudo_f", "r2", "p"))
    one_group = hypotheses.permanova(np.ones((3, 3)) - np.eye(3), ["a"] * 3, n_perm=9)
    assert np.isnan(one_group["p"])
    no_df = hypotheses.permanova(np.ones((2, 2)) - np.eye(2), ["a", "b"], n_perm=9)
    assert np.isnan(no_df["pseudo_f"])


def test_h2_without_loci_is_nan():
    samples = {"a1": {}, "a2": {}, "b1": {}, "b2": {}}
    out, rows = hypotheses.h2(samples, dict(zip(samples, "AABB", strict=True)), n_perm=9)
    assert rows == [] or all(np.isnan(r["pc1"]) for r in rows)
    assert out["loci"] == 0 and np.isnan(out["pseudo_f"]) and np.isnan(out["p"])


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
            dup[name] = make_loci(rng, lambda locus: 12 + int(rng.integers(0, 2)))
    kit_result, kit_rows = hypotheses.h2(samples, kit, n_perm=99, rng=rng)
    assert kit_result["p"] <= 0.02 and kit_result["r2"] > 0.9
    assert {r["group"] for r in kit_rows} == {"A", "B"} and len(kit_rows) == 10
    pc1 = {k: [r["pc1"] for r in kit_rows if r["group"] == k] for k in "AB"}
    assert (min(pc1["A"]) > max(pc1["B"])) or (min(pc1["B"]) > max(pc1["A"]))
    dup_result, _ = hypotheses.h2(dup, {n: n[:-2] for n in dup}, n_perm=99, rng=rng)
    assert abs(dup_result["gap"]) < 0.05 * kit_result["gap"] and dup_result["p"] > 0.05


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
    assert d[0, 2] == pytest.approx(np.sqrt(np.log(2)))


def test_sample_distances_are_jensen_shannon_distances():
    samples = {"a1": {"L1": {12: 9}}, "b1": {"L1": {18: 9}}, "b2": {"L1": {12: 9, 18: 9}}}
    groups = {"a1": "A", "b1": "B", "b2": "B"}
    _, d, info = hypotheses.sample_distances(samples, groups)
    assert info["n_dropped"] == 0
    assert d[0, 1] == pytest.approx(math.sqrt(math.log(2)))
    m = np.array([0.75, 0.25])
    jsd = -(m * np.log(m)).sum() - 0.5 * math.log(2)
    assert d[0, 2] == pytest.approx(math.sqrt(jsd))
    assert np.allclose(d, d.T)


def test_sample_distances_drop_samples_instead_of_imputing():
    # c1 shares no locus with a1 or b1; a1 and b1 share L1, and c1 pairs with c2 on L2.
    samples = {
        "a1": {"L1": {12: 9}},
        "b1": {"L1": {18: 9}},
        "c1": {"L2": {12: 9}},
        "c2": {"L2": {18: 9}},
    }
    groups = {"a1": "A", "b1": "B", "c1": "A", "c2": "B"}
    names, d, info = hypotheses.sample_distances(samples, groups)
    assert not np.isnan(d).any()
    assert len(names) == 2 and info["n_dropped"] == 2
    # Every sample misses two pairs; the name breaks the tie (a1, then b1).
    assert names == ["c1", "c2"]
    assert info["loci"] == 2


def test_h2_reports_samples_tested_and_dropped():
    rng = np.random.default_rng(0)
    samples = {}
    groups = {}
    for k, shift in (("A", 0), ("B", 6)):
        for i in range(4):
            samples[f"{k}{i}"] = make_loci(rng, lambda locus, s=shift: 12 + s, n_loci=5)
            groups[f"{k}{i}"] = k
    samples["Z0"] = {"other": {12: 30}}
    groups["Z0"] = "A"
    out, _ = hypotheses.h2(samples, groups, n_perm=99, rng=rng)
    assert out["n"] == 8 and out["n_dropped"] == 1
    assert out["pseudo_f"] > 0 and out["r2"] > 0.9


def test_pcoa_recovers_planar_distances():
    pts = np.random.default_rng(1).normal(size=(8, 2)) * [5, 2]
    d = np.linalg.norm(pts[:, None] - pts[None, :], axis=2)
    coords, share = hypotheses.pcoa(d)
    back = np.linalg.norm(coords[:, None] - coords[None, :], axis=2)
    assert np.allclose(back, d)
    assert (share > 0).all() and share.sum() == pytest.approx(1.0) and share[0] > share[1]


def test_pcoa_non_euclidean_drops_negative_eigenvalues():
    d = np.array([[0, 1, 1, 3], [1, 0, 1, 1], [1, 1, 0, 1], [3, 1, 1, 0]], dtype=float)
    coords, share = hypotheses.pcoa(d, n_axes=3)
    assert (share[np.isfinite(share)] > 0).all() and np.nansum(share) <= 1.0 + 1e-12
    assert coords.shape == (4, 3)


def test_pcoa_pads_missing_axes_and_fixes_signs():
    pts = np.array([0.0, 1.0, 3.0, 7.0])
    d = np.abs(pts[:, None] - pts[None, :])
    coords, share = hypotheses.pcoa(d)
    assert share[0] == pytest.approx(1.0) and np.isnan(share[1]) and np.isnan(coords[:, 1]).all()
    assert coords[np.abs(coords[:, 0]).argmax(), 0] > 0
    again, _ = hypotheses.pcoa(d[::-1, ::-1])
    assert np.allclose(again[::-1, 0], coords[:, 0])
