"""``strain-mix``: mix isolate reads into a host's mapped reads at BAM level, for the inStrain
baseline of the real-read ladder.

For every arm x host x depth of ``ladder-design.tsv`` the isolate run's mapped BAM is
subsampled to the design's ``pairs`` out of the run's ``P`` total read pairs (``P`` is the
number after ``@`` in the ``pool`` column), and merged with the host's own BAM::

    samtools view --subsample (pairs/P) --subsample-seed S  -> subsampled isolate BAM
    samtools merge -r host.bam isolate*.bam                  -> samtools index

The isolate BAMs hold only reads that mapped, but the fraction is taken against the run's
*total* pairs, so the expected load is exactly ``pairs`` drawn from ``P``, as on the TR side
(where ``spike-mix`` draws ``pairs`` from the pool). ``--subsample`` hashes the read name
with the seed, so both mates of a pair are kept or dropped together. The per-row seed is
derived from ``(seed, host, arm, run, depth)`` by a hash, so a row's draw does not depend on
which other rows are run, and Nextflow can fan out by ``--arm`` and ``--depth``.

``no_spike`` rows output the host BAM alone as ``<host>+ladder-no_spike@0.bam``.

**Read groups.** ``samtools merge -r`` gives every merged record an ``RG`` tag named after
the source file's stem (the host name, or the run accession), and adds the matching
``@RG`` header lines, so sources cannot collide. inStrain does not read read groups; the
tag only keeps the provenance of each read.

Failures are loud: a missing BAM, a pool without ``@P``, or ``pairs > P`` exits non-zero.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

NO_SPIKE = "no_spike"


@dataclass(frozen=True)
class Source:
    run: str
    pairs: int
    total: int  # P, the run's total read pairs


@dataclass(frozen=True)
class Mix:
    arm: str
    host: str
    depth: int
    sources: tuple[Source, ...]

    @property
    def sample(self) -> str:
        return f"{self.host}+ladder-{self.arm}@{self.depth}"


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "strain-mix",
        help="mix subsampled isolate BAMs into host BAMs at the ladder design's pair loads",
    )
    parser.add_argument("--design", type=Path, required=True, metavar="TSV")
    parser.add_argument("--host-bams", type=Path, required=True, metavar="DIR")
    parser.add_argument("--isolate-bams", type=Path, required=True, metavar="DIR")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--arm", help="only this arm")
    parser.add_argument("--depth", type=int, help="only this nominal depth")
    parser.add_argument("--host", help="only this host")
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    mixes = select(read_design(args.design), arm=args.arm, depth=args.depth, host=args.host)
    if not mixes:
        raise SystemExit("no design rows match --arm/--depth/--host")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for mix in mixes:
        out = make_mix(
            mix,
            args.host_bams,
            args.isolate_bams,
            args.out_dir,
            seed=args.seed,
            threads=args.threads,
        )
        print(f"{mix.sample}: {out}")


def parse_pool(pool: str) -> int:
    """``P`` from a pool name ``<run>@<P>``."""
    _, at, total = pool.rpartition("@")
    if not at or not total.isdigit() or int(total) <= 0:
        raise SystemExit(f"pool {pool!r} is not <run>@<P> with a positive P")
    return int(total)


def fraction(pairs: int, total: int) -> float:
    """The subsampling fraction ``pairs / P``; more pairs than the run has is an error."""
    if pairs > total:
        raise SystemExit(f"{pairs} pairs requested from a run of {total} pairs")
    return pairs / total


def row_seed(seed: int, host: str, arm: str, run: str, depth: int) -> int:
    """A 31-bit seed from ``(seed, host, arm, run, depth)``, stable across processes."""
    key = "\x1f".join([str(seed), host, arm, run, str(depth)])
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:4], "big") & 0x7FFFFFFF


def read_design(path: Path) -> list[Mix]:
    """One ``Mix`` per arm x host x depth, in design order."""
    groups: dict[tuple[str, str, int], list[Source]] = defaultdict(list)
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["arm"], row["host"], int(row["depth"]))
            groups.setdefault(key, [])
            if row["arm"] == NO_SPIKE:
                continue
            run = row["run"]
            if not run:
                raise SystemExit(f"{path}: {row['arm']} row of {row['host']} has no run")
            groups[key].append(Source(run, int(row["pairs"]), parse_pool(row["pool"])))
    return [Mix(arm, host, depth, tuple(src)) for (arm, host, depth), src in groups.items()]


def select(
    mixes: list[Mix], *, arm: str | None = None, depth: int | None = None, host: str | None = None
) -> list[Mix]:
    return [
        m
        for m in mixes
        if (arm is None or m.arm == arm)
        and (depth is None or m.depth == depth)
        and (host is None or m.host == host)
    ]


def subsample_command(bam: Path, out: Path, *, frac: float, seed: int, threads: int) -> list[str]:
    return [
        "samtools", "view", "-b", "-@", str(threads),
        "--subsample", repr(frac), "--subsample-seed", str(seed),
        "-o", str(out), str(bam),
    ]  # fmt: skip


def merge_command(out: Path, bams: list[Path], *, threads: int) -> list[str]:
    return ["samtools", "merge", "-f", "-r", "-@", str(threads), str(out), *map(str, bams)]


def require(path: Path) -> Path:
    if not path.is_file():
        raise SystemExit(f"{path}: no such BAM")
    return path


def make_mix(
    mix: Mix, host_dir: Path, isolate_dir: Path, out_dir: Path, *, seed: int, threads: int
) -> Path:
    """Write ``<sample>.bam`` and its index under ``out_dir``; return the BAM path."""
    host_bam = require(host_dir / f"{mix.host}.bam")
    isolates = [(s, require(isolate_dir / f"{s.run}.bam")) for s in mix.sources]
    out = out_dir / f"{mix.sample}.bam"
    # Validate every fraction before any work.
    fractions = [fraction(s.pairs, s.total) for s, _ in isolates]
    if mix.arm == NO_SPIKE:
        shutil.copyfile(host_bam, out)
    else:
        with tempfile.TemporaryDirectory(prefix="strain-mix-", dir=out_dir) as scratch:
            parts = []
            for (source, bam), frac in zip(isolates, fractions, strict=True):
                if source.pairs == 0:
                    continue
                part = Path(scratch) / f"{source.run}.bam"
                if part in parts:
                    raise SystemExit(f"{mix.sample}: run {source.run} drawn twice")
                s = row_seed(seed, mix.host, mix.arm, source.run, mix.depth)
                sub = subsample_command(bam, part, frac=frac, seed=s, threads=threads)
                subprocess.run(sub, check=True)
                parts.append(part)
            # The host BAM keeps its own name so its read group is the host.
            host_copy = Path(scratch) / f"{mix.host}.bam"
            shutil.copyfile(host_bam, host_copy)
            subprocess.run(merge_command(out, [host_copy, *parts], threads=threads), check=True)
    subprocess.run(["samtools", "index", "-@", str(threads), str(out)], check=True)
    return out
