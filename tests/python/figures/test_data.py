from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from hmp_project.figures import data


def _h1(rows: list[dict]) -> pd.DataFrame:
    base = {
        "analysis": "", "loci": "polymorphic", "metric": "jsd_excess", "other": "control",
        "cohort": "", "genus": "", "fraction": np.nan,
        "median_genuine": np.nan, "median_other": np.nan,
    }  # fmt: skip
    return pd.DataFrame([{**base, **row} for row in rows])


def _locus(rows: list[dict]) -> pd.DataFrame:
    base = {
        "cohort": "", "genus": "", "role": "target", "shared": False,
        "poly_status": "polymorphic", "n_samples": 10, "jsd_excess": 0.0,
    }  # fmt: skip
    return pd.DataFrame([{**base, **row} for row in rows])


def test_labels():
    assert data.site_label("hmp:tongue-dorsum", "Prevotella") == "*Prevotella* (tongue)"
    assert data.clone_label("clone:Spyogenes-SF370") == "*S. pyogenes* SF370"


def test_h1_clone_sorts_and_appends_clone():
    h1 = _h1(
        [
            {"analysis": "clone_by_genus", "cohort": "hmp:tongue-dorsum", "genus": "A",
             "median_genuine": 0.1, "median_other": 0.02},
            {"analysis": "clone_by_genus", "cohort": "hmp:subgingival-plaque", "genus": "B",
             "median_genuine": 0.3, "median_other": 0.02},
            {"analysis": "clone_by_genus", "loci": "all", "cohort": "hmp:x", "genus": "C",
             "median_genuine": 0.9},
        ]
    )  # fmt: skip
    out = data.h1_clone(h1)
    assert out["label"].tolist() == ["*B* (plaque)", "*A* (tongue)", data.BONGORI]
    assert out["value"].tolist() == [0.3, 0.1, 0.02]
    assert out["kind"].tolist() == ["genuine", "genuine", "clone"]


def test_h1_isolates_clone_median_filters():
    h1 = _h1(
        [
            {"analysis": "isolate_clone_by_genus", "cohort": "hmp:tongue-dorsum",
             "genus": "Streptococcus", "median_genuine": 0.2},
            {"analysis": "isolate_clone_by_genus", "cohort": "hmp:tongue-dorsum",
             "genus": "pooled", "median_genuine": 0.9},
        ]
    )  # fmt: skip
    rows = []
    for cohort, genus, jsd, n, shared in [
        ("clone:Spyogenes-SF370", "Streptococcus", 0.1, 9, False),
        ("clone:Spyogenes-SF370", "Streptococcus", 0.3, 9, False),
        ("clone:Spyogenes-SF370", "Streptococcus", 0.9, 2, False),
        ("clone:Spyogenes-SF370", "Streptococcus", 0.9, 9, True),
        ("clone:Pgingivalis-W50", "Porphyromonas", 0.5, 9, False),
    ]:
        rows.append({"cohort": cohort, "genus": genus, "jsd_excess": jsd, "n_samples": n,
                     "shared": shared})  # fmt: skip
    out = data.h1_isolates(h1, _locus(rows), min_samples=5)
    assert out["label"].tolist() == ["*Streptococcus* (tongue)", "*S. pyogenes* SF370"]
    assert out["value"].tolist() == pytest.approx([0.2, 0.2])


def test_h1_depth_sorted_with_missing():
    h1 = _h1(
        [
            {"analysis": "titration", "fraction": 0.5, "median_genuine": 0.1, "median_other": 0.0},
            {"analysis": "titration", "fraction": 1.0, "median_genuine": 0.2},
        ]
    )  # fmt: skip
    out = data.h1_depth(h1)
    assert out["fraction"].tolist() == [1.0, 0.5]
    assert np.isnan(out["clone"].iloc[0]) and out["clone"].iloc[1] == 0.0


def test_simulated_means_and_top_depth():
    locus = _locus(
        [
            {"cohort": "hmp:a", "genus": "X", "jsd_excess": 0.1},
            {"cohort": "hmp:b", "genus": "X", "jsd_excess": 0.3},
            {"cohort": "hmp:a", "genus": "Y", "jsd_excess": 0.5},
            {"cohort": "hmp:a", "genus": "Z", "jsd_excess": 0.9, "n_samples": 1},
            {"cohort": "spike:k@1000", "genus": "K1", "role": "kit", "jsd_excess": 0.9},
            {"cohort": "spike:k@5000", "genus": "K1", "role": "kit", "jsd_excess": 0.02},
            {"cohort": "spike:k@5000", "genus": "K2", "role": "kit", "jsd_excess": 0.04},
        ]
    )  # fmt: skip
    out = data.simulated(locus, min_samples=5)
    assert out["label"].tolist() == ["*Y*", "*X*", "2 kit genera (simulated)"]
    assert out["value"].tolist() == pytest.approx([0.5, 0.2, 0.03])


def test_youden_threshold():
    scores = np.array([0.1, 0.2, 0.6, 0.8])
    assert data.youden_threshold(scores, np.array([0, 0, 1, 1])) == 0.6
    assert np.isnan(data.youden_threshold(scores, np.zeros(4)))


def test_classifier_groups_and_orders():
    rows = [
        ("hmp:tongue-dorsum", "A", "train", 0, 0.1),
        ("hmp:tongue-dorsum", "A", "train", 0, 0.5),
        ("hmp:subgingival-plaque", "B", "train", 0, 0.2),
        ("spike:k@1", "K", "train", 1, 0.9),
        ("salter:all", "Salmonella", "salter_bongori", np.nan, 0.7),
        ("hmp:x", "Q", "test", 0, 0.99),
        ("hmp:x", "R", "train", 0, np.nan),
    ]
    scores = pd.DataFrame(rows, columns=["cohort", "genus", "split", "label", "score_gb"])
    out, threshold = data.classifier(scores)
    assert out["label"].tolist() == [
        "*K* (k@1)", "*S. bongori* (Salter)", "*A* (tongue)", "*B* (plaque)",
    ]  # fmt: skip
    assert out["value"].tolist() == pytest.approx([0.9, 0.7, 0.3, 0.2])
    assert threshold == 0.9


def test_format_prints_negative_zero_unsigned():
    pytest.importorskip("matplotlib")
    from hmp_project.figures.plots import _format

    assert _format(-1.9e-06, 3) == "0.000"
    assert _format(0.126, 3) == "0.126"


def _ladder(rows: list[dict]) -> pd.DataFrame:
    base = {"analysis": "arm", "arm": "", "arm_b": np.nan, "depth": 0, "loci": "selected",
            "binned": "false", "median_jsd_excess": np.nan, "frac_p05": np.nan,
            "p_acat": np.nan, "n_measurable": np.nan, "n_informative": np.nan,
            "median_informative_excess": np.nan, "auc": np.nan, "auc_lo": np.nan,
            "auc_hi": np.nan}  # fmt: skip
    return pd.DataFrame([{**base, **row} for row in rows])


def _arm(arm: str, depth: int, p: float, m: float, n: int = 10) -> dict:
    return {
        "arm": arm,
        "depth": depth,
        "p_acat": p,
        "median_informative_excess": m,
        "n_informative": n,
    }


def _quiet(depth: int) -> list[dict]:
    return [_arm("shared_mix", depth, 0.6, 0.0), _arm("shared_single", depth, 0.6, 0.0)]


def test_ladder_rows_filters_locus_set_and_binning():
    ladder = _ladder(
        [_arm("per_host", 100, 0.01, 0.1),
         {**_arm("per_host", 100, 0.01, 0.1), "loci": "polymorphic"},
         {**_arm("per_host", 100, 0.01, 0.1), "binned": "true"},
         {"analysis": "other", "arm": "x"}]
    )  # fmt: skip
    assert len(data.ladder_rows(ladder)) == 1
    assert len(data.ladder_rows(ladder, "polymorphic")) == 1


def test_candidate_limit_lowest_depth_where_only_per_host_detects():
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.01, 0.1),
                _arm("shared_mix", 100, 0.01, 0.1),
                _arm("shared_single", 100, 0.6, 0.0),
                _arm("per_host", 1000, 0.01, 0.1),
                *_quiet(1000),
                _arm("per_host", 10000, 0.01, 0.1),
                *_quiet(10000),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) == 1000
    assert data.candidate_limit(rows, 0.001, 10, 0.05) is None


def test_candidate_limit_none_when_no_depth_qualifies():
    # per_host never detects; negative excess does not count; a shared_mix hit disqualifies
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.5, 0.1),
                *_quiet(100),
                _arm("per_host", 1000, 0.01, -0.1),
                *_quiet(1000),
                _arm("per_host", 10000, 0.01, 0.1),
                _arm("shared_mix", 10000, 0.01, 0.1),
                _arm("shared_single", 10000, 0.6, 0.0),
                _arm("per_host", 0, 0.01, 0.1),
                *_quiet(0),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) is None
    assert data.candidate_limit(rows.iloc[0:0], 0.05, 10, 0.05) is None


def test_candidate_limit_needs_enough_informative_loci():
    # per_host is rejected at 100 on 9 loci and at 1000 on 10; shared_mix has 9 at 10000
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.01, 0.1, n=9),
                *_quiet(100),
                _arm("per_host", 1000, 0.01, 0.1),
                _arm("shared_mix", 1000, 0.6, 0.0, n=9),
                _arm("shared_single", 1000, 0.6, 0.0),
                _arm("per_host", 10000, 0.01, 0.1),
                *_quiet(10000),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) == 10000
    assert data.candidate_limit(rows, 0.05, 9, 0.05) == 100
    assert data.candidate_limit(rows.assign(n_informative=np.nan), 0.05, 10, 0.05) is None


def test_candidate_limit_needs_excess_above_minimum():
    # per_host is significant at 100 but its excess is below min_excess; at 1000 the
    # shared_single is significant with a negligible excess, so it is not rejected
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.01, 0.04),
                *_quiet(100),
                _arm("per_host", 1000, 0.01, 0.4),
                _arm("shared_mix", 1000, 0.6, 0.0),
                _arm("shared_single", 1000, 0.01, 0.005),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) == 1000
    assert data.candidate_limit(rows, 0.05, 10, 0.5) is None
    # a shared arm with a real excess is rejected
    rows.loc[
        (rows["arm"] == "shared_single") & (rows["depth"] == 1000), "median_informative_excess"
    ] = 0.2
    assert data.candidate_limit(rows, 0.05, 10, 0.05) is None


def test_candidate_limit_needs_shared_single_measured_and_not_rejected():
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.01, 0.1),  # shared_single absent
                _arm("shared_mix", 100, 0.6, 0.0),
                _arm("per_host", 1000, 0.01, 0.1),  # shared_single rejected
                _arm("shared_mix", 1000, 0.6, 0.0),
                _arm("shared_single", 1000, 0.01, 0.1),
                _arm("per_host", 10000, 0.01, 0.1),  # shared_single unmeasurable
                _arm("shared_mix", 10000, 0.6, 0.0),
                _arm("shared_single", 10000, float("nan"), float("nan")),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) is None


def test_ladder_background():
    rows = data.ladder_rows(
        _ladder([{"analysis": "background", "arm": "no_spike", "median_jsd_excess": 0.004}])
    )
    assert data.ladder_background(rows) == 0.004
    assert data.ladder_background(rows.iloc[0:0]) is None


def test_subjects_pairs_frac_diff_and_annotation():
    pairs = pd.DataFrame(
        [
            {"site": "s", "genus": "G", "sample_a": "a", "sample_b": "b", "same_subject": "true",
             "jsd": v}
            for v in (0.0, 0.2, 0.9, 0.0)
        ]
        + [{"site": "s", "genus": "G", "sample_a": "a", "sample_b": "c", "same_subject": "false",
            "jsd": 0.5}]
    )  # fmt: skip
    subjects = pd.DataFrame(
        [
            {"site": "s", "genus": "G", "metric": "frac_diff", "loci": "selected", "auc": 0.8,
             "p_subject_perm": 0.03, "q": 0.06},
            {"site": "s", "genus": "G", "metric": "frac_diff", "loci": "polymorphic", "auc": 0.3,
             "p_subject_perm": 0.7, "q": 0.7},
            {"site": "s", "genus": "G", "metric": "mean_jsd_excess", "loci": "selected",
             "auc": 0.1, "p_subject_perm": 0.9, "q": 0.9},
            {"site": "s", "genus": "all", "metric": "frac_diff", "loci": "selected", "auc": 0.5,
             "p_subject_perm": 0.5, "q": float("nan")},
        ]
    )  # fmt: skip
    out = data.subjects_pairs(pairs, subjects)
    assert out["value"].tolist() == pytest.approx([0.5, 1.0])
    assert out["same_subject"].tolist() == [True, False]
    assert (out["auc"] == 0.8).all() and (out["q"] == 0.06).all()
    assert (out["p_subject_perm"] == 0.03).all()


def test_entropy_by_length_points_and_null_medians():
    n = 12
    points = pd.DataFrame(
        {
            "source": ["hmp"] * n, "class": ["genuine"] * n, "by_construction": [0] * n,
            "rep_length": list(range(10, 10 + n)), "modal_allele": [np.nan] * n,
            "chao_shen_units": [1.0] * n, "within_null": [2.0] * (n - 1) + [4.0],
        }
    )  # fmt: skip
    out = data.entropy_by_length(points, "rep_length", n_bins=2)
    assert (out["kind"] == "point").sum() == n
    null = out[out["kind"] == "null_median"]
    assert null["y"].tolist() == [2.0, 2.0] and null["n"].tolist() == [6, 6]
    assert (data.entropy_by_length(points, "modal_allele")["kind"] == "null_median").sum() == 0


def test_panel_ecdf_reaches_one_per_feature_and_class():
    panel = pd.DataFrame(
        {"class": ["genuine"] * 3 + ["contaminant"] * 2, "rep_length": [3, 1, 2, 5, 4],
         "motif_length": 2, "purity": 1.0, "rep_over_motif": 1, "motif_gc": 0.5}
    )  # fmt: skip
    out = data.panel_ecdf(panel)
    part = out[(out["feature"] == "rep_length") & (out["class"] == "genuine")]
    assert part["value"].tolist() == [1, 2, 3]
    assert part["ecdf"].tolist() == pytest.approx([1 / 3, 2 / 3, 1.0])
    assert out.groupby(["feature", "class"])["ecdf"].max().eq(1.0).all()


def test_nmi_matrices_symmetric_and_conditional_apart():
    mi = pd.DataFrame(
        [
            {"source": "hmp", "class": "genuine", "feature_a": "a", "feature_b": "b",
             "nmi": 0.3, "n": 10},
            {"source": "hmp", "class": "conditional_on_length_bin", "feature_a": "e",
             "feature_b": "class", "nmi": 0.05, "n": 10},
        ]
    )  # fmt: skip
    cells, conditional = data.nmi_matrices(mi)
    got = {(r.feature_a, r.feature_b): r.nmi for r in cells.itertuples()}
    assert got == {("a", "b"): 0.3, ("b", "a"): 0.3, ("a", "a"): 1.0, ("b", "b"): 1.0}
    assert conditional["nmi"].tolist() == [0.05]
    assert set(data.nmi_figure_table(mi)["kind"]) == {"heatmap", "conditional"}


def test_forest_rows_order_and_drops_missing_auc():
    contrasts = pd.DataFrame(
        {"source": "hmp", "feature": "f", "stratum": [">60", "all", "<=24", "all"],
         "auc": [0.6, 0.5, np.nan, 0.7], "auc_lo": 0.4, "auc_hi": 0.8}
    )  # fmt: skip
    assert data.forest_rows(contrasts)["stratum"].tolist() == ["all", "all", ">60"]


def test_candidate_limit_needs_a_measured_shared_mix():
    # per_host detects at every depth; shared_mix is absent at 100 and unmeasurable at 1000
    rows = data.ladder_rows(
        _ladder(
            [
                _arm("per_host", 100, 0.01, 0.1),
                _arm("shared_single", 100, 0.6, 0.0),
                _arm("per_host", 1000, 0.01, 0.1),
                _arm("shared_mix", 1000, float("nan"), float("nan")),
                _arm("shared_single", 1000, 0.6, 0.0),
                _arm("per_host", 10000, 0.01, 0.1),
                *_quiet(10000),
            ]
        )
    )
    assert data.candidate_limit(rows, 0.05, 10, 0.05) == 10000


def test_entropy_by_length_keeps_isolate_rows():
    n = 12
    points = pd.DataFrame(
        {
            "source": ["isolate"] * n, "class": ["isolate"] * n, "by_construction": [0] * n,
            "rep_length": list(range(10, 10 + n)), "modal_allele": range(10, 10 + n),
            "chao_shen_units": [1.0] * n, "within_null": [2.0] * n,
        }
    )  # fmt: skip
    out = data.entropy_by_length(points, "rep_length", n_bins=2)
    assert set(out["source"]) == {"isolate"}
    assert (out[out["kind"] == "point"]["class"] == "isolate").all()
    assert (out["kind"] == "null_median").sum() == 2


def test_isolate_facet_draws_its_points():
    pytest.importorskip("matplotlib")
    from hmp_project.figures import plots

    rows = [
        {"source": src, "class": cls, "by_construction": 0, "rep_length": 10 + i % 20,
         "modal_allele": 10 + i % 20, "chao_shen_units": 1.0 + i % 5, "within_null": 1.0}
        for src, cls in (("hmp", "genuine"), ("isolate", "isolate")) for i in range(40)
    ]  # fmt: skip
    fig = plots.draw_entropy_by_length(
        data.entropy_by_length(pd.DataFrame(rows), "rep_length"), "x"
    )
    isolate = next(ax for ax in fig.axes if ax.get_title("left").startswith("isolate"))
    assert len(isolate.collections) == 1
    assert "isolate" in [t.get_text() for t in fig.legends[0].get_texts()]
