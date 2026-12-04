import argparse
import csv

import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project.entropy import subjects

LOCI = [f"L{i}" for i in range(6)]


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def design(tmp_path, groups, planted, seed=0, reads=80):
    """``groups`` is the list of sample counts per subject. With ``planted`` the samples of a
    subject share an allele distribution per locus and subjects differ; otherwise every
    sample is drawn from one distribution."""
    rng = np.random.default_rng(seed)
    alleles = np.arange(5) * 3 + 20
    shared = {locus: rng.dirichlet(np.full(5, 0.3)) for locus in LOCI}
    meta, alleles_rows, depths = [], [], []
    for s, size in enumerate(groups):
        own = {locus: rng.dirichlet(np.full(5, 0.3)) for locus in LOCI}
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


def pick(rows, genus, metric):
    return next(r for r in rows if r["genus"] == genus and r["metric"] == metric)


def test_planted_same_subject_pairs_are_closer(tmp_path):
    design(tmp_path, [2] * 8, planted=True)
    pairs, summary = run(tmp_path)
    assert {r["genus"] for r in pairs} == {"G1", "G2"}
    assert {r["genus"] for r in summary} == {"G1", "G2", "all"}
    assert all(r["site"] == "stool" for r in summary)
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
    row = pick(summary, "all", "jsd")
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
    parser = argparse.ArgumentParser()
    subjects.add_arguments(parser)
    args = parser.parse_args(
        [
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
    subjects.run(args)
    pairs = read(tmp_path / "pairs.tsv")
    out = read(tmp_path / "out.tsv")
    assert list(pairs[0]) == list(subjects.PAIR_COLUMNS)
    assert list(out[0]) == list(subjects.SUMMARY_COLUMNS)
    assert len(out) == 3 * 2
    assert float(pick(out, "all", "jsd")["auc"]) > 0.8
