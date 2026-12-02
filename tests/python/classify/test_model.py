import numpy as np
import pytest

pytest.importorskip("sklearn")
pytest.importorskip("lightgbm")
pytest.importorskip("shap")

from hmp_project.classify import features, model


def synthetic_rows(n_genera=6, loci=12, seed=0, signal=3.0):
    """Label-1 genera are clones (low diversity, one batch); label-0 genera are populations."""
    rng = np.random.default_rng(seed)
    rows = []
    groups = ((1, "K", "spike:b@1000", "kit"), (0, "T", "hmp:x", "target"))
    for label, prefix, cohort, role in groups:
        for g in range(n_genera):
            for i in range(loci):
                shift = -signal if label else signal
                row = {
                    "cohort": cohort,
                    "locus_id": f"{prefix}{g}_{i}",
                    "genus": f"{prefix}{g}",
                    "role": role,
                    "split": "train",
                    "label": label,
                }
                for name in ("log_fragments", *features.HEADLINE, *features.INTRINSIC):
                    row[name] = float(rng.normal())
                row["jsd_excess"] += shift
                rows.append(row)
    held_out = (
        ("hmp:x", "Other", "other", "hmp_other", 0.0),
        ("salter:all", "Sb", "bongori", "salter_bongori", -signal),
    )
    for cohort, genus, role, split, shift in held_out:
        for i in range(5):
            row = {
                k: rng.normal() for k in ("log_fragments", *features.HEADLINE, *features.INTRINSIC)
            }
            row["jsd_excess"] += shift
            rows.append(
                {
                    **row,
                    "cohort": cohort,
                    "locus_id": f"{genus}{i}",
                    "genus": genus,
                    "role": role,
                    "split": split,
                    "label": None,
                }
            )
    return rows


def test_planted_clones_separate_from_populations():
    result = model.train(synthetic_rows(), n_boot=50)
    pooled = {r["model"]: r for r in result.cv if r["unit"] == "pooled"}
    assert pooled["gb"]["auroc"] > 0.95
    assert pooled["gb"]["auroc_lo"] <= pooled["gb"]["auroc"] <= pooled["gb"]["auroc_hi"]
    assert pooled["isolation_forest"]["auroc"] > 0.8
    assert result.headline == "gb"
    assert result.shap_summary[0]["feature"] == "jsd_excess"
    assert {r["feature"] for r in result.shap_summary} == set(features.HEADLINE)
    calls = {(r["cohort"], r["genus"]): r["flagged"] for r in result.genus_calls}
    assert calls[("spike:b@1000", "K0")] == "true"
    assert calls[("hmp:x", "T0")] == "false"
    assert ("hmp:x", "Other") in calls
    assert calls[("salter:all", "Sb")] == "true"
    assert any(r["split"] == "salter_bongori" for r in result.scores)
    assert {r["score_kind"] for r in result.scores if r["split"] == "train"} == {"oof"}
    assert {r["score_kind"] for r in result.scores if r["split"] != "train"} == {"final"}
    assert [r["variant"] for r in result.ablation] == ["gb_headline", "gb_with_intrinsic"]


def test_small_classes_make_the_isolation_forest_the_headline():
    result = model.train(synthetic_rows(n_genera=3, loci=4), n_boot=10)
    assert result.headline == "isolation_forest"
    assert {r["headline"] for r in result.cv if r["model"] == "isolation_forest"} == {"true"}


def test_leave_one_genus_out_never_shares_a_genus(monkeypatch):
    seen = []
    real = model._boosting

    class Spy:
        def __init__(self, seed):
            self.inner = real(seed)

        def fit(self, x, y):
            self.train = set(x[:, 0])
            self.inner.fit(x, y)
            return self

        def predict_proba(self, x):
            seen.append((self.train, set(x[:, 0])))
            return self.inner.predict_proba(x)

    monkeypatch.setattr(model, "_boosting", Spy)
    rows = synthetic_rows(n_genera=4, loci=6)
    genera = np.array([r["genus"] for r in rows if r["split"] == "train"])
    y = np.array([r["label"] for r in rows if r["split"] == "train"])
    x = np.column_stack([np.unique(genera, return_inverse=True)[1], np.zeros(len(y))]).astype(float)
    scores = model.gb_out_of_fold(x, y, genera, seed=1)
    assert len(seen) == len(set(genera)) and np.isfinite(scores).all()
    assert all(not (train & test) for train, test in seen)


def test_one_positive_genus_falls_back_to_the_isolation_forest():
    rows = [r for r in synthetic_rows() if r["label"] != 1 or r["genus"] == "K0"]
    result = model.train(rows, n_boot=10)
    assert result.headline == "isolation_forest"
    pooled = {r["model"]: r for r in result.cv if r["unit"] == "pooled"}
    assert "isolation forest is the headline" in pooled["isolation_forest"]["note"]
    assert "class 1 has 12 rows and 1 genera" in pooled["isolation_forest"]["note"]
    assert "not cross-validated" in pooled["gb"]["note"]
    assert np.isnan(pooled["gb"]["auroc"]) and np.isfinite(pooled["isolation_forest"]["auroc"])
    assert all(np.isnan(r["score_gb"]) for r in result.scores)
    assert result.shap == [] and result.ablation == []
    assert {r["model"] for r in result.genus_calls} == {"isolation_forest"}


def test_no_positive_rows_still_scores_with_the_isolation_forest():
    rows = [r for r in synthetic_rows() if r["label"] != 1]
    result = model.train(rows, n_boot=10)
    assert result.headline == "isolation_forest"
    assert {r["flagged"] for r in result.genus_calls} == {"NA"}
    assert all(np.isfinite(r["score"]) for r in result.scores)


def test_missing_label_zero_rows_are_rejected():
    rows = [r for r in synthetic_rows() if r["label"] != 0]
    with pytest.raises(ValueError, match="label-0"):
        model.train(rows)


def test_all_missing_feature_column_is_filled_without_a_warning(recwarn):
    rows = synthetic_rows()
    for r in rows:
        r["p_perm"] = float("nan")
    model.train(rows, n_boot=5)
    assert not [w for w in recwarn if issubclass(w.category, RuntimeWarning)]


def test_same_seed_gives_identical_results():
    a = model.train(synthetic_rows(), seed=3, n_boot=20)
    b = model.train(synthetic_rows(), seed=3, n_boot=20)
    assert a.scores == b.scores and a.cv == b.cv and a.shap == b.shap
