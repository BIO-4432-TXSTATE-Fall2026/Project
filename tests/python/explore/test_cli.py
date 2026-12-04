import argparse
import csv

import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project import explore
from hmp_project.entropy import stutter
from hmp_project.explore import panel, points, summary


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.fixture
def inputs(tmp_path):
    rng = np.random.default_rng(0)
    loci = []
    for genus in ("G1", "G2", "G3"):
        loci += [(f"T{genus}{i}", genus, "target", 4 + 2 * i) for i in range(2)]
    for genus in ("K1", "K2"):
        loci += [(f"K{genus}{i}", genus, "kit", 4 + 2 * i) for i in range(2)]
    loci += [("B0", "Sb", "bongori", 3)]
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "motif", "motif_length", "rep_length", "purity", "n_calls", "genera", "role",
         "shared", "poly_status"],
        [(name, "ACGT"[:motif] or "A", motif, 20 + 6 * motif, 0.9, 7, genus, role, "false",
          "polymorphic") for name, genus, role, motif in loci],
    )  # fmt: skip
    meta, entropy, labels = [], [], []

    def sample(name, source, site, kit, selection, contaminant=""):
        for locus, _, _, motif in loci:
            if locus.startswith(selection):
                mode = 30 + int(rng.integers(0, 4)) * motif
                entropy.append(
                    (name, locus, 100, int(rng.integers(8, 40)), 2, mode, 0.3, 0.3, 0.3,
                     float(rng.uniform(0, 1)), contaminant)
                )  # fmt: skip

    for i in range(6):
        meta.append((f"SRS{i}", "hmp", "stool", "UBP", "", ""))
        sample(f"SRS{i}", "hmp", "stool", "", "T")
    for i in range(3):
        meta.append((f"clone{i}", "clone", "Sp", "X", "", ""))
        sample(f"clone{i}", "clone", "Sp", "", "T")
    for i in range(3):
        meta.append((f"salterA{i}", "salter", "", "UBP", "KitA", i))
        sample(f"salterA{i}", "salter", "", "KitA", "K")
    for host in range(3):
        name = f"SRS{host}+b1@100"
        sample(name, "spike", "", "", "K", "true")
        labels += [(name, f"SRS{host}", "b1", 100, "KK10", "g", 9, 0, "true", "catalog")]
    write(tmp_path / "samples.tsv", ["sample", "source", "site", "center", "kit", "dilution"], meta)
    write(
        tmp_path / "sle.tsv",
        ["sample", "locus_id", "depth", "reads", "n_alleles", "modal_allele", "plugin",
         "miller_madow", "chao_shen", "chao_shen_units", "contaminant"],
        entropy,
    )  # fmt: skip
    write(
        tmp_path / "labels.tsv",
        ["sample", "host", "batch", "depth", "locus_id", "genome", "spike_reads", "host_reads",
         "panel_member", "tier"],
        labels,
    )  # fmt: skip
    counts = {
        f"s{i}": {"L": {30: 3900, 34: 60, 26: 40}, "M": {30: 3900, 36: 60, 24: 40}}
        for i in range(60)
    }
    profile = stutter.stutter_profile(
        counts, {"L": 4, "M": 6}, {name: {"L", "M"} for name in counts}
    )
    stutter.write_profile(tmp_path / "stutter.tsv", profile)
    return tmp_path


def arguments(d, **overrides):
    parser = argparse.ArgumentParser()
    explore.add_arguments(parser)
    argv = [
        "--panel", str(d / "panel.tsv"),
        "--sample-locus-entropy", str(d / "sle.tsv"),
        "--samples", str(d / "samples.tsv"),
        "--spike-labels", str(d / "labels.tsv"),
        "--stutter-profile", str(d / "stutter.tsv"),
        "--out-dir", str(d / "out"),
        "--n-boot", "20",
    ]  # fmt: skip
    args = parser.parse_args(argv)
    for name, value in overrides.items():
        setattr(args, name, value)
    return args


def test_round_trip_writes_all_four_tables(inputs):
    explore.run(arguments(inputs))
    out = inputs / "out"
    assert tuple(read(out / "explore-panel.tsv")[0]) == panel.COLUMNS
    assert tuple(read(out / "explore-points.tsv")[0]) == points.COLUMNS
    contrasts = read(out / "explore-contrasts.tsv")
    assert tuple(contrasts[0]) == summary.CONTRAST_COLUMNS
    assert {"panel", "isolate", "salter", "spike"} == {r["source"] for r in contrasts}
    mi = read(out / "explore-mi.tsv")
    assert tuple(mi[0]) == summary.MI_COLUMNS
    assert explore.CONDITIONAL in {r["class"] for r in mi}
    rows = read(out / "explore-panel.tsv")
    assert {(r["role"], r["class"]) for r in rows} == {
        ("target", "genuine"),
        ("kit", "contaminant"),
    }
    pts = read(out / "explore-points.tsv")
    assert {r["source"] for r in pts} == {"hmp", "isolate", "salter", "spike"}
    assert {r["by_construction"] for r in pts if r["source"] != "spike"} == {"0"}
    assert {r["by_construction"] for r in pts if r["source"] == "spike"} == {"1"}
    assert all(r["within_excess"] != "NA" for r in pts)


def test_missing_inputs_skip_sources_with_a_reason(inputs, capsys):
    explore.run(arguments(inputs, spike_labels=None, stutter_profile=None))
    printed = capsys.readouterr().out
    assert "skipped source spike" in printed
    assert "within_null is NA" in printed
    pts = read(inputs / "out" / "explore-points.tsv")
    assert "spike" not in {r["source"] for r in pts}
    assert {r["within_null"] for r in pts} == {"NA"}


def test_the_run_is_seeded(inputs):
    explore.run(arguments(inputs, max_points_per_cohort=5))
    first = (inputs / "out" / "explore-contrasts.tsv").read_text()
    pts = (inputs / "out" / "explore-points.tsv").read_text()
    explore.run(arguments(inputs, max_points_per_cohort=5))
    assert (inputs / "out" / "explore-contrasts.tsv").read_text() == first
    assert (inputs / "out" / "explore-points.tsv").read_text() == pts
