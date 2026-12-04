from __future__ import annotations

import argparse
import csv
import gzip

import pytest

from hmp_project.cli import ladder_design as ladder
from hmp_project.cli import main

POOL = 500  # read pairs per pool, every one a spanning fragment
RUNS_A = [f"RA{i:02d}" for i in range(12)]
RUNS_B = [f"RB{i:02d}" for i in range(12)]
RUNS_H = [f"RH{i:02d}" for i in range(12)]
HOSTS = [f"SRS{i:03d}" for i in range(15)]


@pytest.fixture(autouse=True)
def _in_tmp_path(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def rows(path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text)
    return path


@pytest.fixture
def inputs(tmp_path):
    clone_runs = (
        "run\tstrain\tclone\n"
        + "".join(f"{r}\tx\tSpyogenes-SF370\n" for r in reversed(RUNS_A))
        + "".join(f"{r}\ty\tSpyogenes-M3B\n" for r in RUNS_B)
    )
    host_strains = "run\tstrain\n" + "".join(f"{r}\tstrain{i}\n" for i, r in enumerate(RUNS_H))
    alleles = (
        "sample\tlocus_id\tallele_bp\treads\n"
        + "".join(f"{h}\tL000009\t50\t2\n" for h in HOSTS)
        + "ERR1\tL000009\t50\t2\n"
    )
    summary = "sample\treads_seen\n" + "".join(f"{r}\t{POOL}\n" for r in RUNS_A + RUNS_B + RUNS_H)
    return {
        "clone_runs": write(tmp_path, "clone-runs.tsv", clone_runs),
        "host_strains": write(tmp_path, "host-strains.tsv", host_strains),
        "alleles": write(tmp_path, "alleles.tsv", alleles),
        "summary": write(tmp_path, "filter-summary.tsv", summary),
    }


def design(tmp_path, inputs, *extra: str, depths: str = "10,20"):
    out = tmp_path / "ladder-design.tsv"
    parser = argparse.ArgumentParser()
    ladder.add_parser(parser.add_subparsers())
    args = parser.parse_args(
        [
            "ladder-design",
            f"--clone-runs={inputs['clone_runs']}",
            f"--host-strains={inputs['host_strains']}",
            f"--alleles={inputs['alleles']}",
            f"--filter-summary={inputs['summary']}",
            f"--depths={depths}",
            f"--out={out}",
            *extra,
        ]
    )
    args.handler(args)
    return rows(out)


def test_columns_and_row_counts(tmp_path, inputs):
    out = design(tmp_path, inputs, "--sigma=0.5")
    assert list(out[0]) == list(ladder.DESIGN_COLUMNS)
    count = {arm: sum(r["arm"] == arm for r in out) for arm in ladder.ARMS}
    # 12 hosts x 2 depths per strain drawn; no_spike has one row per host.
    assert count == {"shared_single": 24, "shared_mix": 48, "per_host": 24, "no_spike": 12}


def test_multiplier_is_one_per_host_across_arms_and_depths(tmp_path, inputs):
    out = design(tmp_path, inputs, "--sigma=0.5")
    by_host: dict[str, set[str]] = {}
    for r in out:
        by_host.setdefault(r["host"], set()).add(r["multiplier"])
    assert all(len(m) == 1 for m in by_host.values())
    assert len({next(iter(m)) for m in by_host.values()}) > 1
    sigma0 = design(tmp_path, inputs, "--sigma=0")
    assert {r["multiplier"] for r in sigma0} == {"1.000000"}


def test_pairs_follow_depth_times_multiplier_times_weight(tmp_path, inputs):
    out = design(tmp_path, inputs, "--sigma=0.3", "--mix-weights=1,3", depths="20")
    for r in out:
        if r["arm"] == "no_spike":
            continue
        assert int(r["pairs"]) == round(
            int(r["depth"]) * float(r["multiplier"]) * float(r["weight"])
        )
    mix = [r for r in out if r["arm"] == "shared_mix"]
    assert {r["weight"] for r in mix} == {"0.250000", "0.750000"}
    assert all(r["pool"] == f"{r['run']}@{POOL}" for r in mix)


def test_hosts_take_runs_in_sorted_order(tmp_path, inputs):
    out = design(tmp_path, inputs, depths="10")
    hosts = sorted({r["host"] for r in out})
    assert len(hosts) == 12 and set(hosts) <= set(HOSTS)
    for i, host in enumerate(hosts):
        mine = {(r["arm"], r["strain"]): r["run"] for r in out if r["host"] == host}
        assert mine[("shared_single", "Spyogenes-SF370")] == RUNS_A[i]
        assert mine[("shared_mix", "Spyogenes-SF370")] == RUNS_A[i]
        assert mine[("shared_mix", "Spyogenes-M3B")] == RUNS_B[i]
        assert mine[("per_host", f"strain{i}")] == RUNS_H[i]
    assert not any(r["host"] == "ERR1" for r in out)


def test_no_spike_rows_are_depth_zero_and_empty(tmp_path, inputs):
    out = [r for r in design(tmp_path, inputs) if r["arm"] == "no_spike"]
    assert len(out) == 12
    for r in out:
        assert (r["depth"], r["pool"], r["strain"], r["run"], r["weight"], r["pairs"]) == (
            "0", "", "", "", "", "0",
        )  # fmt: skip


def test_the_design_is_seeded(tmp_path, inputs):
    first = design(tmp_path, inputs, "--sigma=0.5", "--seed=3")
    assert design(tmp_path, inputs, "--sigma=0.5", "--seed=3") == first
    assert design(tmp_path, inputs, "--sigma=0.5", "--seed=4") != first


def test_site_restricts_the_hosts(tmp_path, inputs):
    samples = "sample\tsource\tsite\n" + "".join(
        f"{h}\thmp\t{'tongue' if i < 12 else 'stool'}\n" for i, h in enumerate(HOSTS)
    )
    out = design(
        tmp_path, inputs, f"--samples={write(tmp_path, 's.tsv', samples)}", "--site=tongue"
    )
    assert {r["host"] for r in out} == set(HOSTS[:12])


def test_errors(tmp_path, inputs):
    with pytest.raises(SystemExit, match="only 3 candidates"):
        design(tmp_path, inputs, "--n-hosts=12", "--host-pattern=^SRS00[0-2]")
    short = write(
        tmp_path,
        "short.tsv",
        "run\tstrain\n" + "".join(f"{r}\ts\n" for r in RUNS_H[:5]),
    )
    with pytest.raises(SystemExit, match="only 5 per_host runs"):
        design(tmp_path, {**inputs, "host_strains": short})
    partial = write(tmp_path, "p.tsv", "sample\treads_seen\n" + f"{RUNS_A[0]}\t{POOL}\n")
    with pytest.raises(SystemExit, match="not in the filter summary"):
        design(tmp_path, {**inputs, "summary": partial})
    with pytest.raises(SystemExit, match="exceed run"):
        design(tmp_path, inputs, depths=str(POOL + 1))
    with pytest.raises(SystemExit, match="unknown arm"):
        design(tmp_path, inputs, "--arms=bogus")


def write_pool(tmp_path, run: str, locus: str, allele: int, pairs: int = POOL):
    with gzip.open(tmp_path / f"{run}@{pairs}.fragments.tsv.gz", "wt") as f:
        f.write("fragment\tlocus_id\tallele_bp\n")
        for i in range(pairs):  # every pair spans the locus
            f.write(f"f{i:03d}\t{locus}\t{allele}\n")


def test_ladder_design_then_spike_mix_design_round_trip(tmp_path, inputs):
    design(tmp_path, inputs, "--sigma=0.4", "--seed=2", depths="10,30")
    plan = rows(tmp_path / "ladder-design.tsv")
    for r in RUNS_A + RUNS_B + RUNS_H:
        write_pool(tmp_path, r, "L000001", 30)
    pools = sorted(map(str, tmp_path.glob("*.fragments.tsv.gz")))
    main(
        [
            "spike-mix",
            f"--hosts={inputs['alleles']}",
            f"--design={tmp_path / 'ladder-design.tsv'}",
            f"--out={tmp_path / 'spiked.tsv'}",
            f"--labels={tmp_path / 'labels.tsv'}",
            "--seed=5",
            "--fragments",
            *pools,
        ]
    )
    alleles = rows(tmp_path / "spiked.tsv")
    labels = rows(tmp_path / "labels.tsv")
    hosts = sorted({r["host"] for r in plan})
    expected = {f"{h}+ladder-no_spike@0" for h in hosts} | {
        f"{h}+ladder-{arm}@{d}"
        for h in hosts
        for arm in ("shared_single", "shared_mix", "per_host")
        for d in (10, 30)
    }
    assert {r["sample"] for r in alleles} == expected
    # The pool is entirely spanning fragments, so spike reads equal the pairs drawn.
    for sample in expected:
        host, rest = sample.split("+")
        arm, depth = rest.removeprefix("ladder-").split("@")
        want = sum(
            int(r["pairs"]) for r in plan if (r["host"], r["arm"], r["depth"]) == (host, arm, depth)
        )
        total = sum(int(r["reads"]) for r in alleles if r["sample"] == sample)
        assert total == 2 + want
    nospike = [r for r in labels if r["sample"].endswith("ladder-no_spike@0")]
    assert {(r["batch"], r["depth"], r["genome"], r["tier"]) for r in nospike} == {
        ("ladder-no_spike", "0", "", "")
    }
    spiked = [r for r in labels if r["genome"]]
    assert {r["tier"] for r in spiked} == {"isolate"}
    assert {r["panel_member"] for r in spiked} == {"false"}
    assert {r["batch"] for r in labels} == {f"ladder-{a}" for a in ladder.ARMS}
    mix = [r for r in spiked if r["batch"] == "ladder-shared_mix"]
    assert {r["genome"][:2] for r in mix} == {"RA", "RB"}


def test_spike_mix_design_rejects_stutter_and_unknown_pool(tmp_path, inputs):
    design(tmp_path, inputs, depths="10")
    common = [
        "spike-mix",
        f"--hosts={inputs['alleles']}",
        f"--design={tmp_path / 'ladder-design.tsv'}",
    ]
    with pytest.raises(SystemExit, match="--stutter"):
        main([*common, "--stutter=x.tsv", "--fragments", "a@1.fragments.tsv.gz"])
    with pytest.raises(SystemExit, match="no --fragments file for pool"):
        main([*common, "--fragments", "a@1.fragments.tsv.gz"])
