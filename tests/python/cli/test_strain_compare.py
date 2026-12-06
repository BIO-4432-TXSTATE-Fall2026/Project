from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path

import pytest

from hmp_project.cli import strain_compare as sc


def parse(*argv: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    sc.add_parser(parser.add_subparsers(dest="command"))
    return parser.parse_args(["strain-compare", *argv])


GENOME_WIDE = (
    "genome\tname1\tname2\tcoverage_overlap\tcompared_bases_count\tconsensus_SNPs\t"
    "population_SNPs\tpopANI\tconANI\tpercent_compared\n"
    "g\ta\tb\t1\t900000\t0\t0\t1.0\t1.0\t0.9\n"
    "g\ta\tc\t1\t800000\t5\t5\t0.99998\t0.99998\t0.8\n"
    "g\tb\tc\t1\t300000\t0\t0\t1.0\t1.0\t0.3\n"
    "g\ta\td\t\t0\t\t\tNaN\tNaN\t0\n"
)


def rows_of(text: str) -> list[dict[str, str]]:
    return list(csv.DictReader(text.splitlines(), delimiter="\t"))


def test_same_strain_rule():
    row = sc.summarize(rows_of(GENOME_WIDE), arm="per_host", depth=100, n_profiles=4)
    assert row == {
        "arm": "per_host",
        "depth": "100",
        "n_pairs": "6",
        "n_pairs_compared": "3",
        # a-b same; a-c below popANI; b-c same popANI but only 30 % compared.
        "median_popANI": "1",
        "frac_same_strain": "0.3333333333",
        "median_compared_frac": "0.8",
    }


def test_thresholds_are_parameters():
    row = sc.summarize(
        rows_of(GENOME_WIDE),
        arm="x",
        depth=1,
        n_profiles=4,
        popani_threshold=0.9999,
        min_compared_frac=0.2,
    )
    assert row["frac_same_strain"] == "1"
    strict = sc.summarize(
        rows_of(GENOME_WIDE), arm="x", depth=1, n_profiles=4, popani_threshold=1.0
    )
    assert strict["frac_same_strain"] == "0.3333333333"


def test_threshold_is_inclusive():
    rows = rows_of(
        "name1\tname2\tcompared_bases_count\tpopANI\tpercent_compared\na\tb\t10\t0.99999\t0.5\n"
    )
    row = sc.summarize(rows, arm="x", depth=1, n_profiles=2)
    assert row["frac_same_strain"] == "1"


def test_nothing_compared_is_na():
    header = "name1\tname2\tcompared_bases_count\tpopANI\tpercent_compared\n"
    for text in (header, header + "a\tb\t0\tNaN\t0\n", header + "a\tb\t\t\t\n"):
        row = sc.summarize(rows_of(text), arm="x", depth=0, n_profiles=3)
        assert row["n_pairs"] == "3"
        assert row["n_pairs_compared"] == "0"
        assert (row["median_popANI"], row["frac_same_strain"], row["median_compared_frac"]) == (
            "NA",
            "NA",
            "NA",
        )


def test_single_profile_has_no_pairs():
    row = sc.summarize([], arm="x", depth=0, n_profiles=1)
    assert row["n_pairs"] == "0" and row["n_pairs_compared"] == "0"


def test_duplicate_pair_rows_count_once():
    rows = rows_of(
        "name1\tname2\tcompared_bases_count\tpopANI\tpercent_compared\n"
        "a\tb\t10\t1\t0.9\nb\ta\t10\t1\t0.9\n"
    )
    assert sc.summarize(rows, arm="x", depth=1, n_profiles=2)["n_pairs_compared"] == "1"


def test_commands():
    args = parse(
        "profile", "--bam", "m.bam", "--fasta", "r.fna", "--stb", "r.stb",
        "--out-dir", "m.IS", "--threads", "3", "--min-cov", "7",
    )  # fmt: skip
    command = sc.profile_command(args)
    assert command[:4] == ["inStrain", "profile", "m.bam", "r.fna"]
    assert command[command.index("-c") + 1] == "7"
    assert command[command.index("-l") + 1] == "0.95"
    assert command[command.index("--pairing_filter") + 1] == "all_reads"
    assert "--skip_plot_generation" in command

    args = parse(
        "compare", "--arm", "a", "--depth", "5", "--profiles", "p1", "p2", "--stb", "s",
        "--out", "o.tsv",
    )  # fmt: skip
    command = sc.compare_command(args, Path("work"))
    assert command[:5] == ["inStrain", "compare", "-i", "p1", "p2"]
    assert command[command.index("-o") + 1] == "work"
    assert (args.popani_threshold, args.min_compared_frac) == (0.99999, 0.5)


def test_compare_passes_genome_and_summarises_that_genome_only(tmp_path, monkeypatch):
    profiles = []
    for name in "ab":
        profiles.append(tmp_path / f"{name}.IS")
        profiles[-1].mkdir()
    work = tmp_path / "work"
    commands = []
    other = "other\ta\tb\t1\t10\t0\t0\t0.9\t0.9\t0.01\nother\ta\tc\t1\t10\t0\t0\t0.9\t0.9\t0.01\n"

    def fake_run(command, **kwargs):
        commands.append(command)
        (work / "output").mkdir(parents=True)
        (work / "output" / "work_genomeWide_compare.tsv").write_text(GENOME_WIDE + other)

    monkeypatch.setattr(subprocess, "run", fake_run)
    out = tmp_path / "x.tsv"
    args = parse(
        "compare", "--arm", "x", "--depth", "1", "--profiles", *map(str, profiles),
        "--stb", "s", "--out", str(out), "--work-dir", str(work), "--genome", "g",
    )  # fmt: skip
    sc.run(args)
    command = commands[0]
    assert command[command.index("--genome") + 1] == "g"
    row = rows_of(out.read_text())[0]
    assert row["n_pairs_compared"] == "3"
    assert row["median_compared_frac"] == "0.8"


def test_genome_rows_ignores_other_genomes():
    rows = rows_of(GENOME_WIDE + "other\ta\tb\t1\t10\t0\t0\t0.9\t0.9\t0.01\n")
    assert len(sc.genome_rows(rows, "g")) == 4
    assert (
        sc.summarize(sc.genome_rows(rows, "other"), arm="x", depth=1, n_profiles=2)[
            "median_compared_frac"
        ]
        == "0.01"
    )


def test_compare_without_genome_has_no_genome_flag():
    args = parse(
        "compare", "--arm", "a", "--depth", "5", "--profiles", "p1", "p2", "--stb", "s",
        "--out", "o.tsv",
    )  # fmt: skip
    assert "--genome" not in sc.compare_command(args, Path("work"))


def test_compare_runs_instrain_and_writes_row(tmp_path, monkeypatch):
    profiles = []
    for name in "abc":
        profiles.append(tmp_path / f"{name}.IS")
        profiles[-1].mkdir()
    work = tmp_path / "work"

    def fake_run(command, **kwargs):
        assert command[1] == "compare"
        (work / "output").mkdir(parents=True)
        (work / "output" / "work_genomeWide_compare.tsv").write_text(GENOME_WIDE)

    monkeypatch.setattr(subprocess, "run", fake_run)
    out = tmp_path / "x.tsv"
    args = parse(
        "compare", "--arm", "per_host", "--depth", "100", "--profiles", *map(str, profiles),
        "--stb", "s", "--out", str(out), "--work-dir", str(work),
    )  # fmt: skip
    sc.run(args)
    rows = rows_of(out.read_text())
    assert list(rows[0]) == list(sc.COLUMNS)
    assert rows[0]["n_pairs"] == "3"
    assert rows[0]["n_pairs_compared"] == "3"


def test_compare_with_one_profile_skips_instrain(tmp_path, monkeypatch):
    profile = tmp_path / "a.IS"
    profile.mkdir()
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: pytest.fail("ran inStrain"))
    out = tmp_path / "x.tsv"
    args = parse(
        "compare", "--arm", "a", "--depth", "0", "--profiles", str(profile),
        "--stb", "s", "--out", str(out),
    )  # fmt: skip
    sc.run(args)
    assert rows_of(out.read_text())[0]["median_popANI"] == "NA"


def test_instrain_failure_exits(tmp_path, monkeypatch):
    def fail(command, **kwargs):
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(subprocess, "run", fail)
    for name in ("m.bam", "r.fna", "r.stb"):
        (tmp_path / name).write_text("")
    args = parse(
        "profile", "--bam", str(tmp_path / "m.bam"), "--fasta", str(tmp_path / "r.fna"),
        "--stb", str(tmp_path / "r.stb"), "--out-dir", str(tmp_path / "o"),
    )  # fmt: skip
    with pytest.raises(SystemExit, match="failed"):
        sc.run(args)


def test_merge_concatenates_sorted(tmp_path):
    tables = []
    for arm, depth in (("per_host", 100), ("no_spike", 0), ("per_host", 20)):
        path = tmp_path / f"{arm}{depth}.tsv"
        sc.write_table(path, [sc.summarize([], arm=arm, depth=depth, n_profiles=3)])
        tables.append(str(path))
    out = tmp_path / "baseline-ladder.tsv"
    sc.run(parse("merge", "--tables", *tables, "--out", str(out)))
    rows = rows_of(out.read_text())
    assert [(r["arm"], r["depth"]) for r in rows] == [
        ("no_spike", "0"),
        ("per_host", "20"),
        ("per_host", "100"),
    ]
    assert out.read_text().splitlines()[0] == "\t".join(sc.COLUMNS)


def test_merge_rejects_wrong_columns(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("arm\tdepth\n")
    with pytest.raises(SystemExit, match="columns"):
        sc.run(parse("merge", "--tables", str(bad), "--out", str(tmp_path / "o.tsv")))


def test_profile_of_an_empty_bam_writes_a_marker(tmp_path, monkeypatch):
    def fake_run(command, **kwargs):
        assert command[:2] == ["samtools", "view"], f"ran {command}"
        return subprocess.CompletedProcess(command, 0, stdout="0\n")

    monkeypatch.setattr(subprocess, "run", fake_run)
    for name in ("m.bam", "r.fna", "r.stb"):
        (tmp_path / name).write_text("")
    out = tmp_path / "m.IS"
    args = parse(
        "profile", "--bam", str(tmp_path / "m.bam"), "--fasta", str(tmp_path / "r.fna"),
        "--stb", str(tmp_path / "r.stb"), "--out-dir", str(out),
    )  # fmt: skip
    sc.run(args)
    assert (out / sc.EMPTY).is_file()


def _profile_inputs(tmp_path):
    for name in ("m.bam", "r.fna"):
        (tmp_path / name).write_text("")
    (tmp_path / "r.stb").write_text("NC_1.1\tREF\nNC_2.1\tREF\nNZ_9.1\tOTHER\n")
    return [
        "profile", "--bam", str(tmp_path / "m.bam"), "--fasta", str(tmp_path / "r.fna"),
        "--stb", str(tmp_path / "r.stb"), "--out-dir", str(tmp_path / "m.IS"),
    ]  # fmt: skip


def test_bin_scaffolds_lists_one_bin(tmp_path):
    _profile_inputs(tmp_path)
    assert sc.bin_scaffolds(tmp_path / "r.stb", "REF") == ["NC_1.1", "NC_2.1"]


def test_profile_with_genome_profiles_that_bin_only(tmp_path, monkeypatch):
    seen = []

    def fake_run(command, **kwargs):
        seen.append(command)
        if command[:2] == ["samtools", "view"]:
            return subprocess.CompletedProcess(command, 0, stdout="12\n")
        listing = Path(command[command.index("--scaffolds_to_profile") + 1])
        assert listing.read_text() == "NC_1.1\nNC_2.1\n"
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(subprocess, "run", fake_run)
    sc.run(parse(*_profile_inputs(tmp_path), "--genome", "REF"))
    assert seen[0][-2:] == ["NC_1.1", "NC_2.1"]
    assert seen[1][:2] == ["inStrain", "profile"]
    assert not list(tmp_path.glob(".m.IS.scaffolds.txt"))


def test_reads_only_on_competitors_give_an_empty_profile(tmp_path, monkeypatch):
    def fake_run(command, **kwargs):
        assert command[:2] == ["samtools", "view"], f"ran {command}"
        return subprocess.CompletedProcess(command, 0, stdout="0\n")

    monkeypatch.setattr(subprocess, "run", fake_run)
    sc.run(parse(*_profile_inputs(tmp_path), "--genome", "REF"))
    assert (tmp_path / "m.IS" / sc.EMPTY).is_file()


def test_profile_with_an_unknown_genome_fails(tmp_path):
    with pytest.raises(SystemExit, match="no scaffold in bin"):
        sc.run(parse(*_profile_inputs(tmp_path), "--genome", "MISSING"))


def test_compare_leaves_empty_profiles_out(tmp_path, monkeypatch):
    profiles = []
    for name in "abcd":
        profiles.append(tmp_path / f"{name}.IS")
        profiles[-1].mkdir()
    (profiles[3] / sc.EMPTY).write_text("")
    work = tmp_path / "work"
    seen = []

    def fake_run(command, **kwargs):
        seen.append(command)
        (work / "output").mkdir(parents=True)
        (work / "output" / "work_genomeWide_compare.tsv").write_text(GENOME_WIDE)

    monkeypatch.setattr(subprocess, "run", fake_run)
    out = tmp_path / "x.tsv"
    args = parse(
        "compare", "--arm", "no_spike", "--depth", "0", "--profiles", *map(str, profiles),
        "--stb", "s", "--out", str(out), "--work-dir", str(work),
    )  # fmt: skip
    sc.run(args)
    assert str(profiles[3]) not in seen[0]
    row = rows_of(out.read_text())[0]
    assert (row["n_pairs"], row["n_pairs_compared"]) == ("6", "3")


def test_compare_with_one_nonempty_profile_skips_instrain(tmp_path, monkeypatch):
    profiles = []
    for name in "ab":
        profiles.append(tmp_path / f"{name}.IS")
        profiles[-1].mkdir()
    (profiles[1] / sc.EMPTY).write_text("")
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: pytest.fail("ran inStrain"))
    out = tmp_path / "x.tsv"
    args = parse(
        "compare", "--arm", "no_spike", "--depth", "0", "--profiles", *map(str, profiles),
        "--stb", "s", "--out", str(out),
    )  # fmt: skip
    sc.run(args)
    row = rows_of(out.read_text())[0]
    assert (row["n_pairs"], row["n_pairs_compared"], row["median_popANI"]) == ("1", "0", "NA")
