"""``samples``: the sample metadata table the entropy stage groups by.

One row per sample, ``sample, source, site, center, kit, dilution, subject``:

- **HMP** (``--hmp-lock``, a lockfile per body site): the sample is the ``SRS`` id of each
  tarball key and the site is the lock's spec name without a
  ``-discovery`` or ``-confirmation`` suffix.``center`` is the majority sequencing
  center over the sample's WGS Illumina runs of study ``SRP002163`` in ``--hmp-runs``
  (the alphabetically first on a tie), blank when it has none. ``subject`` is the sample's
  ``subject_id`` in ``--subjects`` (default ``split.SUBJECT_TABLE`` when it exists), or the
  sample's own ``SRS`` id when it is absent from the table, as ``split`` does. Without a
  table every HMP sample is its own subject. It is blank outside HMP.
- **Salter** (``--salter-lock``): the sample is the run accession, with ``kit`` and
  ``dilution`` from ``--salter-runs``. Runs with no kit are the blanks.
- **Clone** (``--clone-lock``): repeated runs of one bacterial strain. The sample is the run
  accession, ``site`` holds the clone label (``Spyogenes-SF370``) from ``--clone-runs`` so
  the runs of a strain form one cohort, and ``kit`` and ``dilution`` are blank.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

from hmp_project.cli import split

COLUMNS = ("sample", "source", "site", "center", "kit", "dilution", "subject")
HMP_STUDY = "SRP002163"
SPLIT_SUFFIX = re.compile(r"-(discovery|confirmation)$")


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "samples", help="join lockfiles and run tables into the entropy stage's sample table"
    )
    parser.add_argument("--hmp-lock", type=Path, nargs="+", default=[], metavar="LOCK")
    parser.add_argument("--hmp-runs", type=Path, metavar="TSV", help="hmp-sra-runs.tsv")
    parser.add_argument("--salter-lock", type=Path, metavar="LOCK")
    parser.add_argument("--salter-runs", type=Path, metavar="TSV", help="salter-runs.tsv")
    parser.add_argument("--clone-lock", type=Path, metavar="LOCK")
    parser.add_argument("--clone-runs", type=Path, metavar="TSV", help="clone-runs.tsv")
    parser.add_argument(
        "--subjects",
        type=Path,
        metavar="TSV",
        help=f"the hmp/subjects table (default {split.SUBJECT_TABLE} if it exists)",
    )
    parser.add_argument("--out", type=Path, default=Path("samples.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    try:
        if args.hmp_lock and args.hmp_runs is None:
            raise ValueError("--hmp-lock needs --hmp-runs")
        if args.salter_lock and args.salter_runs is None:
            raise ValueError("--salter-lock needs --salter-runs")
        if bool(args.clone_lock) != bool(args.clone_runs):
            raise ValueError("--clone-lock and --clone-runs go together")
        table = args.subjects
        if table is None and split.SUBJECT_TABLE.exists():
            table = split.SUBJECT_TABLE
        subjects = split.read_subjects(table) if table is not None else {}
        rows = hmp_rows(args.hmp_lock, args.hmp_runs, subjects) if args.hmp_lock else []
        if args.salter_lock:
            rows += salter_rows(args.salter_lock, args.salter_runs)
        if args.clone_lock:
            rows += clone_rows(args.clone_lock, args.clone_runs)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    with args.out.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    print(f"{len(rows)} samples -> {args.out}")


def _tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _lock(path: Path) -> tuple[str, list[str]]:
    lock = json.loads(path.read_text())
    return SPLIT_SUFFIX.sub("", Path(lock["spec"]).stem), [file["key"] for file in lock["files"]]


def majority_centers(runs: Path) -> dict[str, str]:
    """Per sample, the commonest center of its WGS Illumina ``SRP002163`` runs."""
    centers: dict[str, Counter[str]] = defaultdict(Counter)
    for row in _tsv(runs):
        if (
            row["study"] == HMP_STUDY
            and row["assay_type"] == "WGS"
            and row["platform"] == "ILLUMINA"
        ):
            centers[row["sample"]][row["center"]] += 1
    return {
        sample: min(count, key=lambda center: (-count[center], center))
        for sample, count in centers.items()
    }


def hmp_rows(locks: list[Path], runs: Path, subjects: dict[str, str]) -> list[list[str]]:
    centers = majority_centers(runs)
    rows = []
    for path in locks:
        site, keys = _lock(path)
        for key in keys:
            sample = Path(key).name.split(".")[0]
            rows.append(
                [sample, "hmp", site, centers.get(sample, ""), "", "", subjects.get(sample, sample)]
            )
    return rows


def salter_rows(lock: Path, runs: Path) -> list[list[str]]:
    by_run = {row["run"]: row for row in _tsv(runs)}
    rows = []
    for key in _lock(lock)[1]:
        run = Path(key).name
        if run not in by_run:
            raise ValueError(f"{run} is in {lock} but not in {runs}")
        row = by_run[run]
        rows.append([run, "salter", "", row["center"], row["kit"], row["dilution"], ""])
    return rows


def clone_rows(lock: Path, runs: Path) -> list[list[str]]:
    by_run = {row["run"]: row for row in _tsv(runs)}
    rows = []
    for key in _lock(lock)[1]:
        run = Path(key).name
        if run not in by_run:
            raise ValueError(f"{run} is in {lock} but not in {runs}")
        rows.append([run, "clone", by_run[run]["clone"], by_run[run]["center"], "", "", ""])
    return rows
