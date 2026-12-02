import csv

import numpy as np
import pytest

pytest.importorskip("scipy")

from hmp_project.cli import main
from hmp_project.entropy import params

FAST = ["--min-samples", "3", "--n-match", "3", "--n-rep", "2", "--n-perm", "20"]


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.fixture
def inputs(tmp_path):
    rng = np.random.default_rng(0)
    panel = []
    for genus in ("G1", "G2", "G3"):
        panel += [(f"T{genus}{i}", 6, genus, "target", "false") for i in range(2)]
    for genus in ("K1", "K2"):
        panel += [(f"K{genus}{i}", 4, genus, "kit", "false") for i in range(2)]
    panel += [("B0", 3, "Sb", "bongori", "false"), ("S0", 2, "G1,K1", "target", "true")]
    write(tmp_path / "panel.tsv", ["locus_id", "motif_length", "genera", "role", "shared"], panel)

    meta, alleles, depths = [], [], []

    def sample(name, source, site, center, kit, dilution, clonal):
        meta.append((name, source, site, center, kit, dilution))
        depths.append((name, 5000))
        for locus, motif, *_ in panel:
            base = 30 + int(rng.integers(0, 4)) * motif
            counts = {base: int(rng.integers(8, 12))}
            if not clonal:
                for offset in (-2, -1, 1, 2):
                    counts[base + offset * motif] = int(rng.integers(1, 6))
            for bp, reads in counts.items():
                alleles.append((name, locus, bp, reads))

    for i in range(6):
        sample(f"SRS{i}", "hmp", "stool", "AB"[i % 2], "", "", clonal=False)
    for kit in ("KitA", "KitB"):
        for step in range(1, 7):
            sample(f"{kit}{step}", "salter", "", "UBP", kit, step, clonal=True)
    write(tmp_path / "samples.tsv", ["sample", "source", "site", "center", "kit", "dilution"], meta)
    write(tmp_path / "alleles.tsv", ["sample", "locus_id", "allele_bp", "reads"], alleles)
    write(tmp_path / "summary.tsv", ["sample", "reads_seen"], depths)
    spiked, labels = [], []
    for host in range(6):
        for batch in ("b1", "b2"):
            name = f"SRS{host}+{batch}@1000"
            for locus in ("KK10", "KK11", "KK20", "KK21"):
                base = 40 if batch == "b1" else 52
                spiked.append((name, locus, base, 9))
                tier = "catalog" if batch == "b1" else "species"
                labels.append((name, f"SRS{host}", batch, 1000, locus, "g", 9, 0, "true", tier))
    write(tmp_path / "spiked.tsv", ["sample", "locus_id", "allele_bp", "reads"], spiked)
    write(
        tmp_path / "labels.tsv",
        ["sample", "host", "batch", "depth", "locus_id", "genome", "spike_reads", "host_reads",
         "panel_member", "tier"],
        labels,
    )  # fmt: skip
    write(
        tmp_path / "concentration.tsv",
        ["run", "sample", "alias", "kit", "dilution_step", "dilution_number", "input_cells"],
        [(m[0], "", "", m[4], m[5], 0, 10**8) for m in meta if m[1] == "salter"],
    )
    return tmp_path


def common(d, spike=False):
    extra = ["--spiked", str(d / "spiked.tsv"), "--labels", str(d / "labels.tsv")]
    return [*extra] * spike + [
        "--alleles", str(d / "alleles.tsv"),
        "--panel", str(d / "panel.tsv"),
        "--samples", str(d / "samples.tsv"),
        "--filter-summary", str(d / "summary.tsv"),
    ]  # fmt: skip


def run_all(d, seed=1):
    base = ["entropy"]
    main([*base, "tables", *common(d), *FAST, "--seed", str(seed),
          "--out-locus", str(d / "locus.tsv"), "--out-sample", str(d / "sample.tsv"),
          "--out-depth-match", str(d / "depth-match.tsv")])  # fmt: skip
    main([*base, "stutter", *common(d), "--min-locus-samples", "5", "--seed", str(seed),
          "--out", str(d / "stutter.tsv")])  # fmt: skip
    main([*base, "hypotheses", *common(d), *FAST, "--seed", str(seed),
          "--locus-table", str(d / "locus.tsv"), "--stutter-profile", str(d / "stutter.tsv"),
          "--concentration", str(d / "concentration.tsv"), "--thin-fractions", "1 0.5",
          "--n-sim", "20", "--out-h1", str(d / "h1.tsv"),
          "--out-h2", str(d / "h2.tsv"), "--out-h2-pcoa", str(d / "h2-pcoa.tsv")])  # fmt: skip
    main([*base, "sensitivity", *common(d), *FAST, "--seed", str(seed),
          "--grid-min-reads", "2 3", "--grid-min-samples", "3 5",
          "--out", str(d / "sensitivity.tsv")])  # fmt: skip


def test_tables_command(inputs):
    run_all(inputs)
    locus = read(inputs / "locus.tsv")
    assert {r["binned"] for r in locus} == {"false", "true"}
    assert {"hmp:stool", "salter:KitA", "salter:KitB", "salter:all"} <= {r["cohort"] for r in locus}
    sample = read(inputs / "sample.tsv")
    assert len(sample) == 18 * 12
    assert set(sample[0]) >= {"sample", "locus_id", "chao_shen", "chao_shen_units", "modal_allele"}


def test_stutter_command_needs_enough_bongori(inputs):
    run_all(inputs)
    rows = read(inputs / "stutter.tsv")
    # 12 Salter runs at steps 1-3 of 2 kits give 6 bongori locus-samples: enough at 5.
    assert set(rows[0]) >= {"motif_length", "length_bin", "n_locus_samples"}
    assert "source" not in rows[0]
    with pytest.raises(SystemExit, match="informative locus-samples"):
        main(["entropy", "stutter", *common(inputs), "--out", str(inputs / "strict.tsv")])
    assert params.STUTTER_MIN_LOCUS_SAMPLES == 50


def test_hypotheses_and_sensitivity_commands(inputs):
    run_all(inputs)
    h1 = read(inputs / "h1.tsv")
    analyses = {r["analysis"] for r in h1}
    assert {"headline", "titration", "measurable", "clone_by_genus"} <= analyses
    headline = [r for r in h1 if r["analysis"] == "headline" and r["metric"] == "jsd_excess"]
    assert {r["binned"] for r in headline} == {"false", "true"}
    assert {r["loci"] for r in h1} == {"all", "polymorphic"}
    assert {r["loci"] for r in h1 if r["analysis"] == "measurable"} == {"all"}
    assert {r["fraction"] for r in h1 if r["analysis"] == "titration"} == {"1", "0.5"}
    assert {r["other"] for r in h1 if r["analysis"] == "titration"} == {"contaminant", "control"}
    clone = [r for r in h1 if r["analysis"] == "clone_by_genus"]
    assert {r["metric"] for r in clone} == {"jsd_excess", "modal_entropy", "within_median"}
    assert all(r["cohort"].startswith("hmp:") and r["other"] == "control" for r in clone)
    measurable = [r for r in h1 if r["analysis"] == "measurable"]
    assert {r["kit"] for r in measurable} == {"KitA", "KitB"}
    h2 = {r["test"]: r for r in read(inputs / "h2.tsv")}
    assert set(h2) == {"salter_kit_by_kit", "spike_by_batch", "hmp_target_by_center"}
    assert h2["salter_kit_by_kit"]["n"] == "12"
    assert h2["hmp_target_by_center"]["n_groups"] == "2"
    assert "single center" in h2["hmp_target_by_center"]["note"]
    pcoa = read(inputs / "h2-pcoa.tsv")
    assert {r["test"] for r in pcoa} >= {"salter_kit_by_kit", "hmp_target_by_center"}
    assert sum(r["test"] == "salter_kit_by_kit" for r in pcoa) == 12
    assert h2["spike_by_batch"]["pseudo_f"] == "NA"
    assert "n_dropped" in h2["spike_by_batch"] and "pairs_filled" not in h2["spike_by_batch"]
    grid = read(inputs / "sensitivity.tsv")
    assert {(r["min_reads"], r["min_samples"]) for r in grid} == {
        ("2", "3"), ("2", "5"), ("3", "3"), ("3", "5"),
    }  # fmt: skip


def add_clones(d):
    """Two deep isolate samples of genus G1 added to the inputs."""
    with (d / "samples.tsv").open("a") as f:
        f.write("CL1\tclone\tSpyo-A\tX\t\t\nCL2\tclone\tSpyo-A\tX\t\t\n")
    with (d / "summary.tsv").open("a") as f:
        f.write("CL1\t90000\nCL2\t90000\n")
    with (d / "alleles.tsv").open("a") as f:
        for name in ("CL1", "CL2"):
            for i in range(2):
                f.write(f"{name}\tTG1{i}\t30\t400\n{name}\tTG1{i}\t36\t100\n")


def test_clone_samples_are_depth_matched_before_every_table(inputs):
    add_clones(inputs)
    run_all(inputs)
    matched = read(inputs / "depth-match.tsv")
    assert [r["sample"] for r in matched] == ["CL1", "CL2"]
    assert {r["cohort"] for r in matched} == {"clone:Spyo-A"}
    assert all(float(r["fraction"]) < 0.1 for r in matched)
    assert all(float(r["median_fragments_after"]) < 40 for r in matched)
    locus = read(inputs / "locus.tsv")
    clone = [r for r in locus if r["cohort"] == "clone:Spyo-A"]
    assert clone and {r["role"] for r in clone} == {"target"}
    sample = [r for r in read(inputs / "sample.tsv") if r["sample"] == "CL1"]
    assert sample and all(int(r["reads"]) < 100 for r in sample)
    assert {r["analysis"] for r in read(inputs / "h1.tsv")} >= {"isolate_clone_by_genus"}


def test_spike_cohorts_enter_the_tables_and_h2(inputs):
    d = inputs
    main(["entropy", "tables", *common(d, spike=True), *FAST,
          "--out-locus", str(d / "locus.tsv"), "--out-sample", str(d / "sample.tsv"),
          "--out-depth-match", str(d / "depth-match.tsv")])  # fmt: skip
    cohorts = {r["cohort"] for r in read(d / "locus.tsv")}
    assert {"spike:b1@1000", "spike:b2@1000"} <= cohorts
    main(["entropy", "stutter", *common(d), "--min-locus-samples", "5",
          "--out", str(d / "stutter.tsv")])  # fmt: skip
    main(["entropy", "hypotheses", *common(d, spike=True), *FAST,
          "--locus-table", str(d / "locus.tsv"), "--stutter-profile", str(d / "stutter.tsv"),
          "--concentration", str(d / "concentration.tsv"), "--thin-fractions", "1",
          "--n-sim", "20", "--out-h1", str(d / "h1.tsv"),
          "--out-h2", str(d / "h2.tsv"), "--out-h2-pcoa", str(d / "h2-pcoa.tsv")])  # fmt: skip
    locus_tier = {
        r["cohort"]: r["tier"] for r in read(d / "locus.tsv") if r["cohort"][:5] == "spike"
    }
    assert locus_tier == {"spike:b1@1000": "catalog", "spike:b2@1000": "species"}
    assert {r["tier"] for r in read(d / "locus.tsv") if r["cohort"][:5] != "spike"} == {""}
    h1 = read(d / "h1.tsv")
    tiered = [r for r in h1 if r["analysis"] == "headline_tier"]
    assert {(r["tier"], r["metric"]) for r in tiered} == {
        (t, m)
        for t in ("catalog", "strain", "species")
        for m in ("jsd_excess", "modal_entropy", "within_median", "within_excess")
    }
    assert {r["tier"] for r in h1 if r["analysis"] == "headline"} == {""}
    counts = {
        r["tier"]: r
        for r in h1
        if r["analysis"] == "tier_measurable" and r["spike_depth"] == "1000"
    }
    assert counts["catalog"]["n_cohort_loci"] == "4" and counts["species"]["n_cohort_loci"] == "4"
    assert counts["strain"]["n_cohort_loci"] == "0"
    spike = {r["test"]: r for r in read(d / "h2.tsv")}["spike_by_batch"]
    assert spike["n"] == "12" and spike["n_groups"] == "2"
    assert float(spike["r2"]) > 0.9 and float(spike["p"]) < 0.2


def test_depth_match_is_empty_without_clones(inputs):
    run_all(inputs)
    assert read(inputs / "depth-match.tsv") == []


def test_seed_makes_the_tables_reproducible(inputs):
    run_all(inputs, seed=7)
    first = (inputs / "locus.tsv").read_text()
    run_all(inputs, seed=7)
    assert (inputs / "locus.tsv").read_text() == first
    run_all(inputs, seed=8)
    assert (inputs / "locus.tsv").read_text() != first


def test_spiked_needs_labels(inputs):
    with pytest.raises(SystemExit, match="go together"):
        main(["entropy", "tables", *common(inputs), "--spiked", str(inputs / "alleles.tsv")])


def test_defaults_are_the_preregistered_values():
    import argparse

    from hmp_project.cli import entropy

    top = argparse.ArgumentParser()
    entropy.add_parser(top.add_subparsers(dest="command"))
    args = top.parse_args(
        ["entropy", "hypotheses", "--alleles", "a", "--panel", "p", "--samples", "s",
         "--filter-summary", "f", "--locus-table", "l", "--stutter-profile", "t",
         "--concentration", "c"]
    )  # fmt: skip
    assert (args.min_reads, args.min_samples, args.n_match, args.n_rep, args.n_perm) == (
        params.MIN_READS, params.MIN_SAMPLES, params.N_MATCH, params.N_REP, params.N_PERM,
    )  # fmt: skip
    assert args.thin_fractions == list(params.THIN_FRACTIONS)
    assert args.seed == params.SEED
