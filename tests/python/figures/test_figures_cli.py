from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("matplotlib")

from hmp_project.cli import main

OLD_NAMES = ["h1-clone", "h1-isolates", "h1-depth", "simulated", "classifier", "h2-pcoa"]
NEW_NAMES = [
    "ladder", "subjects", "explore-entropy-length", "explore-entropy-allele", "explore-panel",
    "explore-nmi", "explore-auc",
]  # fmt: skip
NAMES = OLD_NAMES + NEW_NAMES


def _write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="NA")


def _fixture(results: Path) -> None:
    h1 = {"loci": "polymorphic", "metric": "jsd_excess", "other": "control"}
    tongue = {"cohort": "hmp:tongue-dorsum", "genus": "Prevotella"}
    _write(
        results / "entropy/h1.tsv",
        [
            {
                **h1,
                **tongue,
                "analysis": "clone_by_genus",
                "median_genuine": 0.2,
                "median_other": 0,
            },
            {**h1, **tongue, "analysis": "isolate_clone_by_genus", "median_genuine": 0.2},
            {
                **h1,
                "analysis": "titration",
                "fraction": 1.0,
                "median_genuine": 0.2,
                "median_other": 0,
            },
            {**h1, "analysis": "titration", "fraction": 0.5, "median_genuine": 0.1},
        ],
    )
    base = {"role": "target", "shared": "false", "poly_status": "polymorphic", "n_samples": 8}
    clone = {"cohort": "clone:Spyogenes-SF370", "genus": "Prevotella"}
    kit = {"cohort": "spike:k@5000", "genus": "K", "role": "kit"}
    _write(
        results / "entropy/locus-entropy.tsv",
        [
            {**base, **tongue, "jsd_excess": 0.2},
            {**base, **clone, "jsd_excess": 0.0},
            {**base, **kit, "jsd_excess": 0.01},
        ],
    )
    test = "hmp_target_by_center"
    _write(results / "entropy/h2.tsv", [{"test": test, "n": 4, "r2": 0.22, "p": 0.02}])
    _write(
        results / "entropy/h2-pcoa.tsv",
        [
            {
                "test": test, "sample": f"s{i}", "group": "WUGSC" if i % 2 else "BI",
                "stratum": "tongue_dorsum" if i < 2 else "buccal_mucosa",
                "pc1": i - 1.5, "pc2": (i % 2) - 0.5, "pc1_share": 0.4, "pc2_share": 0.2,
            }
            for i in range(4)
        ],
    )  # fmt: skip
    _write(
        results / "classify/scores.tsv",
        [
            {**tongue, "split": "train", "label": 0, "score_gb": 0.1},
            {"cohort": "spike:k@5000", "genus": "K", "split": "train", "label": 1, "score_gb": 0.9},
        ],
    )


def _fixture_v2(results: Path) -> None:
    ladder = []
    for arm, depths in [
        ("per_host", [1000, 10000]), ("shared_mix", [1000, 10000]),
        ("shared_single", [1000, 10000]), ("no_spike", [0]),
    ]:  # fmt: skip
        for depth in depths:
            strong = arm == "per_host" and depth == 10000
            ladder.append({
                "analysis": "arm", "arm": arm, "depth": depth, "loci": "selected",
                "binned": "false", "n_measurable": 12, "n_informative": 12,
                "median_jsd_excess": 0.2 if strong else 0.01,
                "median_informative_excess": 0.2 if strong else 0.01,
                "frac_p05": 0.6 if strong else 0.05, "p_acat": 0.001 if strong else 0.5,
            })  # fmt: skip
    for depth in (1000, 10000):
        ladder.append({
            "analysis": "contrast", "arm": "per_host", "arm_b": "no_spike", "depth": depth,
            "loci": "selected", "binned": "false", "auc": 0.7, "auc_lo": 0.6, "auc_hi": 0.8,
        })  # fmt: skip
    ladder.append({
        "analysis": "background", "arm": "no_spike", "depth": 0, "loci": "selected",
        "binned": "false", "median_jsd_excess": 0.005,
    })  # fmt: skip
    _write(results / "ladder/ladder.tsv", ladder)

    pairs, subjects = [], []
    for genus, auc in (("Prevotella", 0.7), ("Veillonella", 0.6)):
        subjects.append({"site": "tongue-dorsum", "genus": genus, "metric": "frac_diff",
                         "loci": "selected", "auc": auc, "p_subject_perm": 0.02,
                         "q": 0.04})  # fmt: skip
        for i, same in enumerate([True, True, False, False, False]):
            for locus in ("l1", "l2"):
                pairs.append({
                    "site": "tongue-dorsum", "genus": genus, "locus_id": locus,
                    "sample_a": f"a{i}", "sample_b": f"b{i}", "same_subject": str(same).lower(),
                    "jsd": 0.1 * i + (0.0 if same else 0.2),
                })  # fmt: skip
    _write(results / "entropy/subjects.tsv", subjects)
    _write(results / "entropy/subjects-pairs.tsv", pairs)

    panel = [
        {"locus_id": f"l{i}", "class": "contaminant" if i % 2 else "genuine",
         "rep_length": 20 + i, "motif_length": 2 + i % 3, "purity": 0.9 - i / 100,
         "rep_over_motif": 10 + i, "motif_gc": i / 20}
        for i in range(20)
    ]  # fmt: skip
    _write(results / "entropy/explore-panel.tsv", panel)
    points = [
        {"source": src, "class": "contaminant" if i % 2 else "genuine",
         "by_construction": int(src == "spike"), "modal_allele": 18 + i % 40,
         "rep_length": 20 + i % 40, "chao_shen_units": 1 + (i % 7) / 3,
         "within_null": 0.5 + (i % 40) / 40}
        for src in ("hmp", "spike") for i in range(60)
    ]  # fmt: skip
    _write(results / "entropy/explore-points.tsv", points)
    contrasts = [
        {"source": "hmp", "feature": f, "stratum": st, "auc": 0.6, "auc_lo": 0.5, "auc_hi": 0.7}
        for f in ("rep_length", "purity") for st in ("all", "<=24", "25-36")
    ]  # fmt: skip
    _write(results / "entropy/explore-contrasts.tsv", contrasts)
    mi = [
        {"source": "hmp", "class": c, "feature_a": "rep_length", "feature_b": "purity",
         "nmi": 0.3, "n": 40}
        for c in ("contaminant", "genuine", "all")
    ] + [
        {"source": "hmp", "class": "conditional_on_length_bin", "feature_a": "chao_shen_units",
         "feature_b": "class", "nmi": 0.04, "n": 40}
    ]  # fmt: skip
    _write(results / "entropy/explore-mi.tsv", mi)


def test_writes_all_figures(tmp_path):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture(results)
    _fixture_v2(results)
    main(["figures", "--results", str(results), "--out", str(out)])
    for name in NAMES:
        for suffix in ("png", "svg", "tsv"):
            assert (out / f"{name}.{suffix}").stat().st_size > 0


def test_skips_when_inputs_missing(tmp_path, capsys):
    main(["figures", "--results", str(tmp_path), "--out", str(tmp_path / "out")])
    printed = capsys.readouterr().out
    assert all(f"skip {name}" in printed for name in NAMES)


def test_pcoa_frame_is_prettified_and_annotated(tmp_path):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture(results)
    main(["figures", "--results", str(results), "--out", str(out)])
    frame = pd.read_csv(out / "h2-pcoa.tsv", sep="\t")
    assert set(frame["stratum"]) == {"Tongue dorsum", "Buccal mucosa"}
    assert (frame["r2"] == 0.22).all() and (frame["n"] == 4).all()


def test_v2_figures_skip_alone(tmp_path, capsys):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture(results)
    main(["figures", "--results", str(results), "--out", str(out)])
    printed = capsys.readouterr().out
    assert all(f"skip {name}" in printed for name in NEW_NAMES)
    assert all((out / f"{name}.png").is_file() for name in OLD_NAMES)


def test_ladder_candidate_and_alpha(tmp_path):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture_v2(results)
    main(["figures", "--results", str(results), "--out", str(out)])
    frame = pd.read_csv(out / "ladder.tsv", sep="\t")
    assert (frame["candidate_depth"] == 10000).all()
    main(["figures", "--results", str(results), "--out", str(out), "--ladder-alpha", "0.0001"])
    assert pd.read_csv(out / "ladder.tsv", sep="\t")["candidate_depth"].isna().all()
    main(["figures", "--results", str(results), "--out", str(out), "--ladder-min-excess", "0.3"])
    frame = pd.read_csv(out / "ladder.tsv", sep="\t")
    assert frame["candidate_depth"].isna().all() and (frame["min_excess"] == 0.3).all()
    main(
        ["figures", "--results", str(results), "--out", str(out), "--ladder-min-informative", "13"]
    )
    frame = pd.read_csv(out / "ladder.tsv", sep="\t")
    assert frame["candidate_depth"].isna().all() and (frame["min_informative"] == 13).all()


def test_nmi_tsv_keeps_conditional_rows(tmp_path):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture_v2(results)
    main(["figures", "--results", str(results), "--out", str(out)])
    frame = pd.read_csv(out / "explore-nmi.tsv", sep="\t")
    assert set(frame["kind"]) == {"heatmap", "conditional"}
    assert frame.loc[frame["kind"] == "conditional", "nmi"].tolist() == [0.04]
