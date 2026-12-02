from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("matplotlib")

from hmp_project.cli import main

NAMES = ["h1-clone", "h1-isolates", "h1-depth", "simulated", "classifier", "h2-pcoa"]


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


def test_writes_all_figures(tmp_path):
    results, out = tmp_path / "results", tmp_path / "figures"
    _fixture(results)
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
