import pytest

pytest.importorskip("scipy")

from hmp_project.entropy.tables import PanelLocus
from hmp_project.explore import points

PANEL = {
    "T1": PanelLocus("G1", "target", False, 4),
    "K1": PanelLocus("K1", "kit", False, 4),
    "B1": PanelLocus("Sb", "bongori", False, 4),
}
FEATURES = {
    locus: {
        "rep_length": 30.0,
        "motif_length": 4.0,
        "purity": 1.0,
        "rep_over_motif": 7.5,
        "motif_gc": 0.5,
    }
    for locus in PANEL
}
META = {
    "H1": {"sample": "H1", "source": "hmp", "site": "stool", "kit": ""},
    "C1": {"sample": "C1", "source": "clone", "site": "Sp", "kit": ""},
    "S1": {"sample": "S1", "source": "salter", "site": "", "kit": "KitA"},
    "W1": {"sample": "W1", "source": "salter", "site": "", "kit": ""},
}
SPIKE = {"H1+b1@10": {"batch": "b1", "depth": 10}}


def row(sample, locus, contaminant=""):
    return {
        "sample": sample,
        "locus_id": locus,
        "depth": "100",
        "reads": "20",
        "modal_allele": "30",
        "chao_shen_units": "0.5",
        "contaminant": contaminant,
    }


def test_by_construction_is_one_only_for_spike_rows():
    rows = [
        row("H1", "T1"),
        row("C1", "T1"),
        row("S1", "K1"),
        row("W1", "K1"),
        row("H1+b1@10", "K1", "true"),
        row("H1+b1@10", "K1", "false"),
        row("H1", "B1"),
    ]
    out = points.point_rows(rows, PANEL, FEATURES, META, SPIKE)
    got = {(r["source"], r["class"], r["by_construction"]) for r in out}
    assert got == {
        ("hmp", "genuine", 0),
        ("isolate", "isolate", 0),
        ("salter", "contaminant", 0),
        ("spike", "contaminant", 1),
    }
    # The water blank, the bongori locus and the host's background are all left out.
    assert len(out) == 4


def make_rows(n):
    return [
        {**row(f"s{i}", "T1"), "cohort": "hmp:stool", "sample": f"s{i}", "locus_id": "T1"}
        for i in range(n)
    ] + [{**row("k", "K1"), "cohort": "salter:KitA", "sample": "k", "locus_id": "K1"}]


def test_the_cap_is_seeded_and_per_cohort():
    rows = make_rows(50)
    first = points.cap_per_cohort(rows, 10, seed=3)
    again = points.cap_per_cohort(list(reversed(rows)), 10, seed=3)
    other = points.cap_per_cohort(rows, 10, seed=4)
    assert first == again
    assert first != other
    assert sum(r["cohort"] == "hmp:stool" for r in first) == 10
    assert sum(r["cohort"] == "salter:KitA" for r in first) == 1


def test_without_a_profile_the_null_is_na():
    import math

    import numpy as np

    rows = [{**r, "reads": 20, "motif_length": 4.0, "chao_shen_units": 1.0} for r in make_rows(2)]
    out = points.add_within_null(rows, None, rng=np.random.default_rng(0))
    assert all(math.isnan(r["within_null"]) and math.isnan(r["within_excess"]) for r in out)
