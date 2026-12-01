"""``split``: the discovery and confirmation samples of an HMP body-site lock.

The premise gate reads the discovery samples only. Samples are the ``SRS`` ids of the
lock's tarball keys, sorted; ``round(0.3 * n)`` of them are drawn without replacement with
``numpy.random.default_rng(1).choice(sorted_ids, size=k, replace=False)`` and are the
discovery samples, the rest are the confirmation samples. Each lock gets a fresh generator,
so a site's draw does not depend on the others. Only ids are handled here.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

SEED = 1
FRACTION = 0.3


def sample_ids(lock: Path) -> list[str]:
    files = json.loads(lock.read_text())["files"]
    return sorted({Path(f["key"]).name.split(".")[0] for f in files})


def split_samples(ids: list[str]) -> tuple[list[str], list[str]]:
    """Return the sorted discovery and confirmation ids of the given sample ids."""
    ordered = sorted(ids)
    size = round(FRACTION * len(ordered))
    drawn = set(np.random.default_rng(SEED).choice(ordered, size=size, replace=False).tolist())
    discovery = [i for i in ordered if i in drawn]
    return discovery, [i for i in ordered if i not in drawn]


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "split", help="print the discovery and confirmation samples of a body-site lock"
    )
    parser.add_argument("lock", type=Path, help="a manifests/hmp/<site>.lock.json")
    parser.add_argument(
        "--part",
        choices=("discovery", "confirmation"),
        help="print only that part's ids, one per line",
    )
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    discovery, confirmation = split_samples(sample_ids(args.lock))
    parts = {"discovery": discovery, "confirmation": confirmation}
    if args.part:
        print("\n".join(parts[args.part]))
        return
    for part, ids in parts.items():
        for sample in ids:
            print(f"{sample}\t{part}")
