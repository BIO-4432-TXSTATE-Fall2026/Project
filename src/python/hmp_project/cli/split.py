"""``split``: the discovery and confirmation samples of the HMP body-site locks.

The premise gate reads the discovery samples only, and the split is by subject, not by
sample: HMP1 sampled some people at more than one visit and at more than one site, and a
person's samples must not sit on both sides. The rule:

1. The samples are the ``SRS`` ids of the tarball keys of the stool and tongue-dorsum locks
   (the subgingival-plaque lock is descriptive only and is not drawn). A sample's subject is
   its ``subject_id`` in the subject table ``hmp/subjects``; a sample absent from the table
   is its own subject, named by its ``SRS`` id, and ``split`` reports how many there were.
2. The subjects of all the locks are drawn together, so a person is discovery at every
   site or confirmation at every site.
3. Stratum A holds the subjects with at least 2 samples at any one site, stratum B the
   rest. Each stratum's subject ids are sorted, and one generator
   ``numpy.random.default_rng(1)`` draws ``round(0.3 * len(A))`` subjects from A and then
   ``round(0.3 * len(B))`` from B, each by ``choice(ids, size=k, replace=False)``.
4. A drawn subject's samples are all discovery; every other sample is confirmation.

Only ids are handled here.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

SEED = 1
FRACTION = 0.3
SUBJECT_TABLE = Path("data/hmp/subjects/inst/curated/HMP_2012/HMP_2012_sample.tsv")


def sample_ids(lock: Path) -> list[str]:
    files = json.loads(lock.read_text())["files"]
    return sorted({Path(f["key"]).name.split(".")[0] for f in files})


def site_name(lock: Path) -> str:
    return lock.name.removesuffix(".lock.json")


def read_subjects(table: Path) -> dict[str, str]:
    """The sample id to subject id map of the ``hmp/subjects`` table."""
    with table.open(newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    subjects: dict[str, str] = {}
    for row in rows:
        sample, subject = row["sample_id"], row["subject_id"]
        if subjects.setdefault(sample, subject) != subject:
            raise ValueError(f"{sample} is listed under two subjects in {table}")
    return subjects


def split_subjects(
    sites: dict[str, list[str]], subjects: dict[str, str]
) -> tuple[dict[str, str], set[str], int]:
    """Return the subject of every sample, the drawn discovery subjects, and the number of
    samples that were absent from ``subjects`` and so are their own subject.
    """
    subject_of: dict[str, str] = {}
    unmapped = 0
    for ids in sites.values():
        for sample in ids:
            if sample in subjects:
                subject_of[sample] = subjects[sample]
            else:
                subject_of[sample] = sample
                unmapped += 1
    repeated: set[str] = set()
    for ids in sites.values():
        counts = Counter(subject_of[sample] for sample in ids)
        repeated |= {subject for subject, n in counts.items() if n >= 2}
    everyone = set(subject_of.values())
    # numpy is imported here, not at module level: every command shares the CLI, and the
    # stage images that run the others (filter) do not carry it.
    import numpy as np

    generator = np.random.default_rng(SEED)
    drawn: set[str] = set()
    for stratum in (sorted(repeated), sorted(everyone - repeated)):
        size = round(FRACTION * len(stratum))
        drawn |= set(generator.choice(stratum, size=size, replace=False).tolist())
    return subject_of, drawn, unmapped


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "split", help="print the discovery and confirmation samples of the body-site locks"
    )
    parser.add_argument(
        "locks",
        nargs="+",
        type=Path,
        help="the manifests/hmp/<site>.lock.json files drawn together: stool and tongue-dorsum",
    )
    parser.add_argument(
        "--subjects", type=Path, default=SUBJECT_TABLE, help="the synced hmp/subjects table"
    )
    parser.add_argument("--site", help="print only this lock's samples, e.g. stool")
    parser.add_argument(
        "--part",
        choices=("discovery", "confirmation"),
        help="print only that part's ids, one per line",
    )
    parser.add_argument(
        "--subject-map",
        action="store_true",
        help="print `site, sample, subject` of the discovery samples instead",
    )
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    sites = {site_name(lock): sample_ids(lock) for lock in args.locks}
    if args.site and args.site not in sites:
        raise SystemExit(f"--site {args.site!r} is not one of {sorted(sites)}")
    subject_of, drawn, unmapped = split_subjects(sites, read_subjects(args.subjects))
    print(
        f"{unmapped} samples absent from the subject table, each its own subject", file=sys.stderr
    )
    for site, ids in sites.items():
        if args.site and site != args.site:
            continue
        rows = [(s, "discovery" if subject_of[s] in drawn else "confirmation") for s in ids]
        if args.subject_map:
            for sample, part in rows:
                if part == "discovery":
                    print(f"{site}\t{sample}\t{subject_of[sample]}")
        elif args.part:
            for sample, part in rows:
                if part == args.part:
                    print(sample)
        else:
            for sample, part in rows:
                print(f"{site}\t{sample}\t{part}")
