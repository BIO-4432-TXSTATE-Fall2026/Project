import csv

import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project.cli import main
from hmp_project.entropy import subjects

LOCI = [f"L{i}" for i in range(6)]


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def design(tmp_path, groups, planted, seed=0, reads=8):
    """``groups`` is the list of sample counts per subject. With ``planted`` the samples of a
    subject share an allele distribution per locus and subjects differ; otherwise every
    sample is drawn from one distribution."""
    rng = np.random.default_rng(seed)
    alleles = np.arange(5) * 3 + 20
    shared = {locus: rng.dirichlet(np.full(5, 0.05)) for locus in LOCI}
    meta, alleles_rows, depths = [], [], []
    for s, size in enumerate(groups):
        own = {locus: rng.dirichlet(np.full(5, 0.05)) for locus in LOCI}
        for k in range(size):
            name = f"SRS{s}_{k}"
            meta.append((name, "hmp", "stool", "BI", "", "", f"P{s}"))
            depths.append((name, 1000))
            for locus in LOCI:
                p = own[locus] if planted else shared[locus]
                for allele, n in zip(alleles, rng.multinomial(reads, p), strict=True):
                    if n:
                        alleles_rows.append((name, locus, allele, n))
    meta.append(("ERR1", "salter", "", "UBP", "QIAGEN", "3", ""))
    depths.append(("ERR1", 1000))
    write(tmp_path / "alleles.tsv", ["sample", "locus_id", "allele_bp", "reads"], alleles_rows)
    write(
        tmp_path / "samples.tsv",
        ["sample", "source", "site", "center", "kit", "dilution", "subject"],
        meta,
    )
    write(tmp_path / "filter.tsv", ["sample", "reads_seen"], depths)
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "motif_length", "genera", "role", "shared"],
        [(locus, 3, "G1" if i < 3 else "G2", "target", "false") for i, locus in enumerate(LOCI)],
    )
    return tmp_path


def run(tmp_path, **options):
    settings = {
        "min_reads": 3,
        "n_perm": 20,
        "n_subject_perm": 200,
        "seed": 1,
        "sites": None,
        "bin_stutter": False,
    } | options
    return subjects.run_subjects(
        tmp_path / "alleles.tsv",
        tmp_path / "samples.tsv",
        tmp_path / "panel.tsv",
        tmp_path / "filter.tsv",
        **settings,
    )


def pick(rows, genus, metric, loci="selected"):
    return next(
        r for r in rows if r["genus"] == genus and r["metric"] == metric and r["loci"] == loci
    )


def test_planted_same_subject_pairs_are_closer(tmp_path):
    design(tmp_path, [2] * 8, planted=True)
    pairs, summary = run(tmp_path)
    assert {r["genus"] for r in pairs} == {"G1", "G2"}
    assert {r["genus"] for r in summary} == {"G1", "G2", "all"}
    assert all(r["site"] == "stool" for r in summary)
    assert {(r["metric"], r["loci"]) for r in summary} == {
        (m, loci) for m in subjects.METRICS for loci in subjects.LOCUS_SETS
    }
    assert {r["poly_status"] for r in pairs} == {"polymorphic"}
    for metric in subjects.METRICS:
        row = pick(summary, "all", metric)
        assert row["n_within_pairs"] == 8
        assert row["n_between_pairs"] == 16 * 15 // 2 - 8
        assert row["auc"] > 0.9
        assert row["p_subject_perm"] < 0.05
        assert row["median_within"] < row["median_between"]
    same = [r for r in pairs if r["same_subject"] == "true"]
    assert same and all(r["subject_a"] == r["subject_b"] for r in same)
    assert all(r["sample_a"] < r["sample_b"] for r in pairs)


def test_null_design_has_auc_near_half(tmp_path):
    design(tmp_path, [2] * 10, planted=False, seed=3)
    _, summary = run(tmp_path)
    row = pick(summary, "all", "frac_diff")
    assert 0.3 < row["auc"] < 0.7
    assert row["p_subject_perm"] > 0.05


def test_no_within_pairs_gives_na(tmp_path):
    design(tmp_path, [1] * 6, planted=True)
    _, summary = run(tmp_path)
    for row in summary:
        assert row["n_within_pairs"] == 0
        assert np.isnan(row["auc"]) and np.isnan(row["p_subject_perm"])


def test_permutation_keeps_subject_sizes():
    pairs = [("a", "b"), ("a", "c"), ("b", "c"), ("c", "d")]
    values = np.array([0.1, 0.9, 0.8, 0.7])
    subject_of = {"a": "P", "b": "P", "c": "Q", "d": "Q"}
    shuffles = []

    class Recorder:
        def __init__(self):
            self.rng = np.random.default_rng(0)

        def permutation(self, labels):
            shuffled = self.rng.permutation(labels)
            shuffles.append(shuffled.tolist())
            return shuffled

    p = subjects.subject_permutation_p(pairs, values, subject_of, 1.0, 50, Recorder())
    assert len(shuffles) == 50
    assert all(sorted(s) == ["P", "P", "Q", "Q"] for s in shuffles)
    assert 1 / 51 <= p <= 1


def test_sites_option_filters_and_missing_subject_column_is_rejected(tmp_path):
    design(tmp_path, [2] * 3, planted=True)
    pairs, summary = run(tmp_path, sites=["tongue-dorsum"])
    assert pairs == [] and summary == []
    write(
        tmp_path / "samples.tsv",
        ["sample", "source", "site", "center", "kit", "dilution"],
        [(f"SRS{s}_{k}", "hmp", "stool", "", "", "") for s in range(3) for k in range(2)]
        + [("ERR1", "salter", "", "UBP", "QIAGEN", "3")],
    )
    with pytest.raises(ValueError, match="subject column"):
        run(tmp_path)


def test_cli_round_trip(tmp_path):
    design(tmp_path, [2] * 6, planted=True)
    main(
        [
            "entropy", "subjects",
            "--alleles", str(tmp_path / "alleles.tsv"),
            "--samples", str(tmp_path / "samples.tsv"),
            "--panel", str(tmp_path / "panel.tsv"),
            "--filter-summary", str(tmp_path / "filter.tsv"),
            "--n-perm", "10",
            "--n-subject-perm", "50",
            "--out-pairs", str(tmp_path / "pairs.tsv"),
            "--out", str(tmp_path / "out.tsv"),
        ]
    )  # fmt: skip
    pairs = read(tmp_path / "pairs.tsv")
    out = read(tmp_path / "out.tsv")
    assert list(pairs[0]) == list(subjects.PAIR_COLUMNS)
    assert list(out[0]) == list(subjects.SUMMARY_COLUMNS)
    assert len(out) == 3 * 2 * 2
    assert float(pick(out, "all", "frac_diff")["auc"]) > 0.8


def test_frac_diff_of_identical_and_disjoint_distributions():
    rows = [
        {"sample_a": "a", "sample_b": "b", "jsd": 0.0, "jsd_excess": -0.01},
        {"sample_a": "a", "sample_b": "b", "jsd": 1e-17, "jsd_excess": 0.0},
        {"sample_a": "c", "sample_b": "d", "jsd": 0.7, "jsd_excess": 0.6},
        {"sample_a": "c", "sample_b": "d", "jsd": 0.9, "jsd_excess": 0.8},
        {"sample_a": "e", "sample_b": "f", "jsd": 0.9, "jsd_excess": 0.8},
        {"sample_a": "e", "sample_b": "f", "jsd": 0.0, "jsd_excess": 0.0},
    ]
    expected = {("a", "b"): 0, ("c", "d"): 1, ("e", "f"): 0.5}
    assert subjects.pair_values(rows, "frac_diff") == expected
    assert subjects.pair_values(rows, "mean_jsd_excess")[("c", "d")] == pytest.approx(0.7)
    rng = np.random.default_rng(0)
    same, _ = subjects.pair_metrics({1: 5, 2: 5}, {1: 10, 2: 10}, 5, rng)
    assert same == pytest.approx(0, abs=1e-12)
    assert subjects.pair_metrics({1: 5}, {2: 5}, 5, rng)[0] == pytest.approx(np.log(2))


def test_polymorphic_row_uses_only_polymorphic_loci(tmp_path):
    design(tmp_path, [2] * 6, planted=True)
    panel = (tmp_path / "panel.tsv").read_text().splitlines()
    rows = [line.split("\t") for line in panel]
    write(
        tmp_path / "panel.tsv",
        [*rows[0], "poly_status"],
        [[*r, "polymorphic" if i % 2 else "ineligible"] for i, r in enumerate(rows[1:])],
    )
    pairs, summary = run(tmp_path)
    assert {r["poly_status"] for r in pairs} == {"polymorphic", "ineligible"}
    assert pick(summary, "all", "frac_diff")["n_loci"] == 6
    assert pick(summary, "all", "frac_diff", "polymorphic")["n_loci"] == 3


def test_q_is_bh_over_genera_and_na_with_p():
    pytest.importorskip("scipy")
    rows = [
        {"site": "s", "genus": g, "metric": "frac_diff", "loci": "selected", "p_subject_perm": p}
        for g, p in (("A", 0.01), ("B", 0.04), ("C", 0.03), ("D", float("nan")))
    ] + [
        {"site": "s", "genus": "all", "metric": "frac_diff", "loci": "selected",
         "p_subject_perm": 0.001}
    ]  # fmt: skip
    for r in rows:
        r["q"] = float("nan")
    subjects.add_q(rows)
    q = {r["genus"]: r["q"] for r in rows}
    assert q["A"] == pytest.approx(0.03)
    assert q["B"] == pytest.approx(0.04) and q["C"] == pytest.approx(0.04)
    assert np.isnan(q["D"]) and np.isnan(q["all"])


def test_q_at_least_p(tmp_path):
    design(tmp_path, [2] * 6, planted=True)
    _, summary = run(tmp_path)
    for r in summary:
        if r["genus"] != "all":
            assert r["q"] >= r["p_subject_perm"]
        else:
            assert np.isnan(r["q"])
