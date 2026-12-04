from __future__ import annotations

import argparse
import shutil
import subprocess
from pathlib import Path

import pytest

from hmp_project.cli import strain_mix

HEADER = "arm\thost\tdepth\tpool\tstrain\trun\tmultiplier\tweight\tpairs\n"


def parse(*argv: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    strain_mix.add_parser(parser.add_subparsers(dest="command"))
    return parser.parse_args(["strain-mix", *argv])


def design(tmp_path: Path, rows: list[str]) -> Path:
    path = tmp_path / "ladder-design.tsv"
    path.write_text(HEADER + "".join(row + "\n" for row in rows))
    return path


ROWS = [
    "shared_mix\tH1\t100\tR1@1000\tA\tR1\t1\t0.5\t50",
    "shared_mix\tH1\t100\tR2@2000\tB\tR2\t1\t0.5\t50",
    "shared_mix\tH2\t100\tR3@1000\tA\tR3\t1\t0.5\t50",
    "shared_mix\tH2\t100\tR4@2000\tB\tR4\t1\t0.5\t50",
    "shared_mix\tH1\t200\tR1@1000\tA\tR1\t1\t0.5\t100",
    "no_spike\tH1\t0\t\t\t\t1\t\t0",
    "no_spike\tH2\t0\t\t\t\t1\t\t0",
]


def test_fan_out_groups_by_arm_host_depth(tmp_path):
    mixes = strain_mix.read_design(design(tmp_path, ROWS))
    assert [m.sample for m in mixes] == [
        "H1+ladder-shared_mix@100",
        "H2+ladder-shared_mix@100",
        "H1+ladder-shared_mix@200",
        "H1+ladder-no_spike@0",
        "H2+ladder-no_spike@0",
    ]
    assert mixes[0].sources == (
        strain_mix.Source("R1", 50, 1000),
        strain_mix.Source("R2", 50, 2000),
    )
    assert mixes[3].sources == ()


def test_select_filters(tmp_path):
    mixes = strain_mix.read_design(design(tmp_path, ROWS))
    assert len(strain_mix.select(mixes, arm="shared_mix", depth=100)) == 2
    assert len(strain_mix.select(mixes, arm="no_spike")) == 2
    assert [m.host for m in strain_mix.select(mixes, host="H2", depth=0)] == ["H2"]


def test_pool_gives_total_pairs():
    assert strain_mix.parse_pool("SRR123@4567") == 4567
    for bad in ("SRR123", "SRR123@", "SRR123@0", "SRR123@x"):
        with pytest.raises(SystemExit):
            strain_mix.parse_pool(bad)


def test_fraction_and_overdraw():
    assert strain_mix.fraction(50, 200) == 0.25
    assert strain_mix.fraction(0, 200) == 0
    with pytest.raises(SystemExit, match="requested"):
        strain_mix.fraction(201, 200)


def test_row_seed_is_deterministic_and_distinct():
    a = strain_mix.row_seed(1, "H1", "per_host", "R1", 100)
    assert a == strain_mix.row_seed(1, "H1", "per_host", "R1", 100)
    assert 0 <= a < 2**31
    others = {
        strain_mix.row_seed(2, "H1", "per_host", "R1", 100),
        strain_mix.row_seed(1, "H2", "per_host", "R1", 100),
        strain_mix.row_seed(1, "H1", "shared_mix", "R1", 100),
        strain_mix.row_seed(1, "H1", "per_host", "R2", 100),
        strain_mix.row_seed(1, "H1", "per_host", "R1", 200),
    }
    assert a not in others and len(others) == 5


def test_commands():
    sub = strain_mix.subsample_command(Path("r.bam"), Path("o.bam"), frac=0.25, seed=9, threads=2)
    assert sub[:2] == ["samtools", "view"]
    assert sub[sub.index("--subsample") + 1] == "0.25"
    assert sub[sub.index("--subsample-seed") + 1] == "9"
    assert sub[-1] == "r.bam"
    merge = strain_mix.merge_command(Path("m.bam"), [Path("h.bam"), Path("i.bam")], threads=2)
    assert merge[:4] == ["samtools", "merge", "-f", "-r"]
    assert merge[-3:] == ["m.bam", "h.bam", "i.bam"]


def test_missing_bam_fails(tmp_path):
    (tmp_path / "hosts").mkdir()
    mix = strain_mix.read_design(design(tmp_path, ROWS))[0]
    with pytest.raises(SystemExit, match="no such BAM"):
        strain_mix.make_mix(mix, tmp_path / "hosts", tmp_path / "iso", tmp_path, seed=0, threads=1)


def test_overdraw_fails_before_any_work(tmp_path, monkeypatch):
    rows = ["per_host\tH1\t100\tR1@10\tA\tR1\t1\t1\t11"]
    mix = strain_mix.read_design(design(tmp_path, rows))[0]
    for name in ("hosts/H1.bam", "iso/R1.bam"):
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).write_bytes(b"")
    calls = []
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: calls.append(a))
    with pytest.raises(SystemExit, match="requested"):
        strain_mix.make_mix(mix, tmp_path / "hosts", tmp_path / "iso", tmp_path, seed=0, threads=1)
    assert calls == []


def test_make_mix_runs_subsample_merge_index(tmp_path, monkeypatch):
    rows = ["per_host\tH1\t100\tR1@1000\tA\tR1\t1\t1\t250"]
    mix = strain_mix.read_design(design(tmp_path, rows))[0]
    for name in ("hosts/H1.bam", "iso/R1.bam"):
        (tmp_path / name).parent.mkdir(exist_ok=True)
        (tmp_path / name).write_bytes(b"x")
    calls = []
    monkeypatch.setattr(subprocess, "run", lambda cmd, **k: calls.append(cmd))
    out = strain_mix.make_mix(
        mix, tmp_path / "hosts", tmp_path / "iso", tmp_path, seed=3, threads=1
    )
    assert out.name == "H1+ladder-per_host@100.bam"
    assert [c[1] for c in calls] == ["view", "merge", "index"]
    assert calls[0][calls[0].index("--subsample") + 1] == "0.25"


def test_parser_defaults():
    args = parse("--design", "d", "--host-bams", "h", "--isolate-bams", "i", "--out-dir", "o")
    assert (args.seed, args.threads, args.arm, args.depth) == (0, 4, None, None)


# A real round trip through samtools.

needs_samtools = pytest.mark.skipif(shutil.which("samtools") is None, reason="needs samtools")


def write_bam(path: Path, prefix: str, pairs: int) -> None:
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr\tLN:10000"]
    for i in range(pairs):
        pos = 100 + i
        name = f"{prefix}{i}"
        for flag, p, mate in ((99, pos, pos + 200), (147, pos + 200, pos)):
            seq, qual = "A" * 20, "I" * 20
            lines.append(f"{name}\t{flag}\tchr\t{p}\t60\t20M\t=\t{mate}\t220\t{seq}\t{qual}")
    sam = path.with_suffix(".sam")
    sam.write_text("\n".join(lines) + "\n")
    subprocess.run(["samtools", "sort", "-o", str(path), str(sam)], check=True)
    sam.unlink()


def count_pairs(bam: Path) -> int:
    out = subprocess.run(
        ["samtools", "view", "-c", "-f", "64", str(bam)], check=True, capture_output=True, text=True
    )
    return int(out.stdout)


@needs_samtools
def test_round_trip_counts_and_read_groups(tmp_path):
    hosts, iso, out = tmp_path / "hosts", tmp_path / "iso", tmp_path / "out"
    hosts.mkdir()
    iso.mkdir()
    write_bam(hosts / "H1.bam", "host", 30)
    write_bam(iso / "R1.bam", "ra", 2000)
    rows = [
        "per_host\tH1\t1000\tR1@2000\tA\tR1\t1\t1\t1000",
        "no_spike\tH1\t0\t\t\t\t1\t\t0",
    ]
    path = design(tmp_path, rows)
    args = parse(
        "--design", str(path), "--host-bams", str(hosts), "--isolate-bams", str(iso),
        "--out-dir", str(out), "--seed", "5", "--threads", "1",
    )  # fmt: skip
    strain_mix.run(args)

    mixed = out / "H1+ladder-per_host@1000.bam"
    assert (out / f"{mixed.name}.bai").is_file()
    # Half the run's pairs in expectation (a name hash, so within sampling noise).
    kept = count_pairs(mixed) - 30
    assert 850 <= kept <= 1150
    # The subsample is pair-aware: every kept read has its mate.
    total = int(
        subprocess.run(
            ["samtools", "view", "-c", str(mixed)], check=True, capture_output=True, text=True
        ).stdout
    )
    assert total == 2 * count_pairs(mixed)
    header = subprocess.run(
        ["samtools", "view", "-H", str(mixed)], check=True, capture_output=True, text=True
    ).stdout
    assert "ID:H1" in header and "ID:R1" in header
    # no_spike is the host alone.
    assert count_pairs(out / "H1+ladder-no_spike@0.bam") == 30

    # Re-running reproduces the draw.
    again = tmp_path / "again"
    args.out_dir = again
    strain_mix.run(args)
    assert count_pairs(again / mixed.name) == count_pairs(mixed)
