"""``ladder-design``: lay out the real-read mixing ladder for ``spike-mix --design``.

The ladder mixes real isolate reads of one species (*S. pyogenes*) into the same HMP hosts in
four arms that differ only in how strains are arranged across hosts:

- ``shared_single``: strain A in every host.
- ``shared_mix``: strains A and B in every host, in the proportions ``--mix-weights``.
- ``per_host``: a different strain in each host, from ``--host-strains``.
- ``no_spike``: the host alone, at depth 0.

**Hosts.** ``--n-hosts`` (at most the runs each shared strain has) are a seeded choice of the
samples in ``--alleles`` that match ``--host-pattern``, optionally restricted to ``--site``
through ``--samples``, then sorted. Host *i* takes run *i* (runs sorted by accession) of each
shared strain and row *i* of the host-strain table (sorted by run), so the run varies in
every arm.

**Load.** Each host has one load multiplier, lognormal with median 1 and log-sd ``--sigma``,
drawn from ``(--seed, host)`` and reused in every arm and depth. A row draws
``pairs = round(depth * multiplier * weight)`` read pairs from its run's pool
``<run>@<P>``, where ``P`` is the run's ``reads_seen`` in ``filter-summary.tsv``. A design
that would draw more than ``P`` fails rather than truncates.

Output, ``--out`` (``ladder-design.tsv``), one row per arm x host x depth x strain drawn:
``arm, host, depth, pool, strain, run, multiplier, weight, pairs``. ``weight`` is the
strain's proportion in the arm (1 for ``shared_single`` and ``per_host``). ``no_spike`` has
one row per host with depth 0, empty ``pool``, ``strain``, ``run`` and ``weight``, and
``pairs`` 0.
"""

from __future__ import annotations

import argparse
import csv
import random
import re
from collections.abc import Mapping, Sequence
from pathlib import Path

from hmp_project.cli.spike_mix import HOST_PATTERN

ARMS = ("shared_single", "shared_mix", "per_host", "no_spike")
DESIGN_COLUMNS = (
    "arm",
    "host",
    "depth",
    "pool",
    "strain",
    "run",
    "multiplier",
    "weight",
    "pairs",
)
MAX_HOSTS = 12


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "ladder-design", help="design the real-read mixing ladder for spike-mix --design"
    )
    parser.add_argument("--clone-runs", type=Path, required=True, metavar="TSV")
    parser.add_argument("--shared-a", default="Spyogenes-SF370", help="clone of strain A")
    parser.add_argument("--shared-b", default="Spyogenes-M3B", help="clone of strain B")
    parser.add_argument(
        "--host-strains",
        type=Path,
        required=True,
        metavar="TSV",
        help="one strain per host for the per_host arm: columns run, strain",
    )
    parser.add_argument("--alleles", type=Path, required=True, metavar="TSV", help="alleles.tsv")
    parser.add_argument("--host-pattern", default=HOST_PATTERN, metavar="REGEX")
    parser.add_argument("--samples", type=Path, metavar="TSV", help="samples.tsv, for --site")
    parser.add_argument("--site", help="keep only hosts from this body site (needs --samples)")
    parser.add_argument("--filter-summary", type=Path, required=True, metavar="TSV")
    parser.add_argument("--n-hosts", type=int, default=MAX_HOSTS)
    parser.add_argument(
        "--depths", required=True, help="comma-separated read pairs, e.g. 1000,3000,10000"
    )
    parser.add_argument(
        "--sigma", type=float, default=0.0, help="log-sd of the lognormal load multiplier"
    )
    parser.add_argument("--mix-weights", default="0.5,0.5", help="proportions of A,B in shared_mix")
    parser.add_argument("--arms", default=",".join(ARMS), help="comma-separated arms")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--out", type=Path, default=Path("ladder-design.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    try:
        arms = [a.strip() for a in args.arms.split(",")]
        if bad := [a for a in arms if a not in ARMS]:
            raise ValueError(f"unknown arm: {', '.join(bad)}")
        depths = [int(d) for d in args.depths.split(",")]
        mix = [float(w) for w in args.mix_weights.split(",")]
        if len(mix) != 2 or min(mix) < 0 or sum(mix) <= 0:
            raise ValueError("--mix-weights takes two non-negative proportions, A,B")
        if not 1 <= args.n_hosts <= MAX_HOSTS:
            raise ValueError(f"--n-hosts must be between 1 and {MAX_HOSTS}")
        if args.site and not args.samples:
            raise ValueError("--site needs --samples")
        runs = {
            "a": clone_runs(args.clone_runs, args.shared_a),
            "b": clone_runs(args.clone_runs, args.shared_b),
        }
        candidates = candidate_hosts(args.alleles, args.host_pattern, args.samples, args.site)
        hosts = choose_hosts(candidates, args.n_hosts, args.seed)
        rows = design(
            hosts,
            arms,
            depths,
            runs,
            (args.shared_a, args.shared_b),
            read_host_strains(args.host_strains),
            read_pool_sizes(args.filter_summary),
            [w / sum(mix) for w in mix],
            args.sigma,
            args.seed,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    with args.out.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(DESIGN_COLUMNS)
        writer.writerows([row[c] for c in DESIGN_COLUMNS] for row in rows)
    print(f"{len(rows)} design rows for {len(hosts)} hosts -> {args.out}")


def _tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def clone_runs(path: Path, clone: str) -> list[str]:
    """The sorted run accessions of ``clone`` in ``clone-runs.tsv``."""
    found = sorted({row["run"] for row in _tsv(path) if row["clone"] == clone})
    if not found:
        raise ValueError(f"no runs of clone {clone} in {path}")
    return found


def read_host_strains(path: Path) -> list[tuple[str, str]]:
    """``(run, strain)`` per host for ``per_host``, sorted by run."""
    return sorted((row["run"], row["strain"]) for row in _tsv(path))


def read_pool_sizes(path: Path) -> dict[str, int]:
    """Each run's pool size ``P``, its ``reads_seen`` in ``filter-summary.tsv``."""
    return {row["sample"]: int(row["reads_seen"]) for row in _tsv(path)}


def candidate_hosts(
    alleles: Path, pattern: str, samples: Path | None = None, site: str | None = None
) -> list[str]:
    """Samples of ``alleles.tsv`` matching ``pattern``, and in ``site`` when given."""
    with alleles.open(newline="") as f:
        found = {row["sample"] for row in csv.DictReader(f, delimiter="\t")}
    found = {s for s in found if re.search(pattern, s)}
    if site and samples:
        found &= {row["sample"] for row in _tsv(samples) if row["site"] == site}
    return sorted(found)


def choose_hosts(candidates: Sequence[str], n: int, seed: int) -> list[str]:
    """A seeded choice of ``n`` hosts, sorted."""
    if len(candidates) < n:
        raise ValueError(f"{n} hosts wanted but only {len(candidates)} candidates")
    return sorted(random.Random(f"ladder-hosts|{seed}").sample(sorted(candidates), n))


def load_multiplier(host: str, sigma: float, seed: int) -> float:
    """The host's lognormal load multiplier (median 1), from ``(seed, host)`` alone, to six
    decimals."""
    if sigma == 0:
        return 1.0
    return round(random.Random(f"ladder-load|{seed}|{host}").lognormvariate(0.0, sigma), 6)


def design(
    hosts: Sequence[str],
    arms: Sequence[str],
    depths: Sequence[int],
    runs: Mapping[str, Sequence[str]],
    shared: tuple[str, str],
    per_host: Sequence[tuple[str, str]],
    pool_size: Mapping[str, int],
    mix: Sequence[float],
    sigma: float,
    seed: int,
) -> list[dict[str, object]]:
    """The design rows (see the module doc). ``runs`` holds the sorted runs of strains
    ``a`` and ``b``, ``shared`` their labels, ``per_host`` the ``(run, strain)`` per host."""
    for name, available in (("a", runs["a"]), ("b", runs["b"]), ("per_host", per_host)):
        if len(hosts) > len(available):
            raise ValueError(f"{len(hosts)} hosts but only {len(available)} {name} runs")
    multipliers = {host: load_multiplier(host, sigma, seed) for host in hosts}
    rows: list[dict[str, object]] = []
    for arm in arms:
        for i, host in enumerate(hosts):
            multiplier = multipliers[host]
            if arm == "no_spike":
                rows.append(_row(arm, host, 0, "", "", "", multiplier, None, 0))
                continue
            if arm == "shared_single":
                parts = [(shared[0], runs["a"][i], 1.0)]
            elif arm == "shared_mix":
                parts = [(shared[0], runs["a"][i], mix[0]), (shared[1], runs["b"][i], mix[1])]
            else:
                parts = [(per_host[i][1], per_host[i][0], 1.0)]
            for depth in depths:
                for strain, run, weight in parts:
                    if run not in pool_size:
                        raise ValueError(f"run {run} is not in the filter summary")
                    pairs = round(depth * multiplier * weight)
                    if pairs > pool_size[run]:
                        raise ValueError(
                            f"{arm} {host} depth {depth}: {pairs} pairs exceed run {run}'s "
                            f"pool of {pool_size[run]}"
                        )
                    pool = f"{run}@{pool_size[run]}"
                    rows.append(
                        _row(arm, host, depth, pool, strain, run, multiplier, weight, pairs)
                    )
    return rows


def _row(
    arm: str,
    host: str,
    depth: int,
    pool: str,
    strain: str,
    run: str,
    multiplier: float,
    weight: float | None,
    pairs: int,
) -> dict[str, object]:
    return {
        "arm": arm,
        "host": host,
        "depth": depth,
        "pool": pool,
        "strain": strain,
        "run": run,
        "multiplier": f"{multiplier:.6f}",
        "weight": "" if weight is None else f"{weight:.6f}",
        "pairs": pairs,
    }
