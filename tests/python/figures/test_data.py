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
