"""``strain-compare``: the inStrain strain-sharing baseline on the mixed BAMs of ``strain-mix``.

One top-level command with three modes (so Nextflow runs each as its own task)::

    strain-compare profile --bam X.bam --fasta REF.fna --stb REF.stb --out-dir X.IS
    strain-compare compare --arm A --depth D --profiles X.IS Y.IS ... --out A@D.tsv
    strain-compare merge   --tables A@D.tsv ... --out baseline-ladder.tsv

``profile`` runs ``inStrain profile`` on one mixed BAM. ``compare`` runs ``inStrain compare``
over the profiles of one arm x depth (one profile per host) and summarises its genome-wide
table (``*_genomeWide_compare.tsv``, written because ``--stb`` is given) into one row of
``baseline-ladder.tsv``: ``arm, depth, n_pairs, n_pairs_compared, median_popANI,
frac_same_strain, median_compared_frac``. ``merge`` concatenates those rows, sorted by arm
and depth.

* ``--genome BIN`` restricts ``compare`` to one bin of the ``.stb`` (inStrain compare's own
  ``--genome``, in 1.12) and the summary to that bin's rows, so a reference index with
  competitor genomes still reports on the reference alone: ``percent_compared`` is then a
  share of that genome.
* ``n_pairs`` is n choose 2 of the profiles. A pair inStrain leaves out of its table, or
  reports with no popANI (nothing compared), is not compared; so is a pair with no compared
  bases.
* ``median_popANI`` and ``median_compared_frac`` (inStrain's ``percent_compared``, a
  fraction) are medians over compared pairs; ``NA`` when no pair is compared.
* A compared pair is the same strain when ``popANI >= --popani-threshold`` and
  ``percent_compared >= --min-compared-frac``; ``frac_same_strain`` is their share of the
  compared pairs (``NA`` when none).

Defaults follow inStrain's strain-sharing convention and are parameters, not frozen:
``--popani-threshold 0.99999`` (99.999 % popANI) and ``--min-compared-frac 0.5``. inStrain's
own thresholds are passed through with its defaults: ``--min-cov 5`` (profile and compare,
``-c``), ``--min-freq 0.05`` (``-f``), ``--fdr 1e-6`` (``-fdr``), ``--min-read-ani 0.95``
(profile ``-l``), ``--min-mapq -1`` (profile). Plots are skipped. inStrain 1.12+ is assumed
(``--min_base_quality`` and the genome-wide compare table).

* ``profile`` keeps unpaired reads (``--pairing-filter all_reads``): ``strain-map`` maps an
  HMP sample single-ended, because its mates arrive one after the other in the stream, so a
  host's reads are unpaired and inStrain's default ``paired_only`` would drop them all.
* A BAM with no mapped reads (a host carrying none of the species, as a ``no_spike`` host
  may) gets an ``EMPTY`` marker in its profile directory instead of an inStrain profile,
  which inStrain cannot make from no reads. ``compare`` leaves such profiles out of inStrain
  compare; they still count in ``n_pairs``, and their pairs are not compared.
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
import subprocess
from itertools import combinations
from pathlib import Path

COLUMNS = (
    "arm",
    "depth",
    "n_pairs",
    "n_pairs_compared",
    "median_popANI",
    "frac_same_strain",
    "median_compared_frac",
)
NA = "NA"
#: The file ``profile`` writes in place of an inStrain profile when the BAM has no reads.
EMPTY = "EMPTY"
COMPARE_TABLE = "genomeWide_compare.tsv"


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "strain-compare",
        help="inStrain baseline: profile mixed BAMs, compare them per arm x depth, merge rows",
    )
    modes = parser.add_subparsers(dest="mode", required=True)

    profile = modes.add_parser("profile", help="inStrain profile of one mixed BAM")
    profile.add_argument("--bam", type=Path, required=True)
    profile.add_argument("--fasta", type=Path, required=True, help="the reference genome")
    profile.add_argument("--stb", type=Path, required=True)
    profile.add_argument("--out-dir", type=Path, required=True, help="the inStrain profile dir")
    profile.add_argument("--threads", type=int, default=4)
    _thresholds(profile)
    profile.add_argument("--min-read-ani", type=float, default=0.95)
    profile.add_argument("--min-mapq", type=int, default=-1)
    profile.add_argument(
        "--genome",
        help="profile the scaffolds of this stb bin only (inStrain --scaffolds_to_profile); "
        "the competitor genomes of a competitive reference only take reads away",
    )
    profile.add_argument(
        "--pairing-filter",
        default="all_reads",
        choices=("paired_only", "non_discordant", "all_reads"),
        help="inStrain's --pairing_filter; all_reads because host reads are mapped single-ended",
    )
    profile.set_defaults(handler=run_profile)

    compare = modes.add_parser("compare", help="inStrain compare of one arm x depth, summarised")
    compare.add_argument("--arm", required=True)
    compare.add_argument("--depth", type=int, required=True)
    compare.add_argument("--profiles", type=Path, nargs="+", required=True, metavar="DIR")
    compare.add_argument("--stb", type=Path, required=True)
    compare.add_argument(
        "--genome",
        help="compare this stb bin only (inStrain compare --genome) and summarise its rows only; "
        "the index may hold competitor genomes whose reads are not the baseline's",
    )
    compare.add_argument("--out", type=Path, required=True, help="the one-row summary TSV")
    compare.add_argument(
        "--work-dir", type=Path, help="inStrain compare output dir (default: <out>.compare)"
    )
    compare.add_argument("--threads", type=int, default=4)
    _thresholds(compare)
    compare.add_argument("--popani-threshold", type=float, default=0.99999)
    compare.add_argument("--min-compared-frac", type=float, default=0.5)
    compare.set_defaults(handler=run_compare)

    merge = modes.add_parser("merge", help="concatenate summaries into baseline-ladder.tsv")
    merge.add_argument("--tables", type=Path, nargs="+", required=True, metavar="TSV")
    merge.add_argument("--out", type=Path, required=True)
    merge.set_defaults(handler=run_merge)


def _thresholds(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--min-cov", type=int, default=5)
    parser.add_argument("--min-freq", type=float, default=0.05)
    parser.add_argument("--fdr", type=float, default=1e-6)


def run(args: argparse.Namespace) -> None:
    args.handler(args)


def profile_command(args: argparse.Namespace, scaffolds: Path | None = None) -> list[str]:
    return [
        "inStrain", "profile", str(args.bam), str(args.fasta),
        "-o", str(args.out_dir), "-s", str(args.stb), "-p", str(args.threads),
        "-c", str(args.min_cov), "-f", str(args.min_freq), "-fdr", str(args.fdr),
        "-l", str(args.min_read_ani), "--min_mapq", str(args.min_mapq),
        "--pairing_filter", args.pairing_filter, "--skip_plot_generation",
        *(["--scaffolds_to_profile", str(scaffolds)] if scaffolds else []),
    ]  # fmt: skip


def bin_scaffolds(stb: Path, genome: str) -> list[str]:
    """The scaffolds of ``stb`` (``scaffold<TAB>bin``) whose bin is ``genome``."""
    out = []
    for line in stb.read_text().splitlines():
        scaffold, _, bin_ = line.partition("\t")
        if bin_.strip() == genome:
            out.append(scaffold)
    return out


def compare_command(
    args: argparse.Namespace, work_dir: Path, profiles: list[Path] | None = None
) -> list[str]:
    return [
        "inStrain", "compare", "-i", *map(str, profiles or args.profiles),
        "-o", str(work_dir), "-s", str(args.stb), "-p", str(args.threads),
        "-c", str(args.min_cov), "-f", str(args.min_freq), "-fdr", str(args.fdr),
        "--skip_plot_generation",
        *(["--genome", args.genome] if args.genome else []),
    ]  # fmt: skip


def run_profile(args: argparse.Namespace) -> None:
    for path in (args.bam, args.fasta, args.stb):
        if not path.is_file():
            raise SystemExit(f"{path}: no such file")
    args.out_dir.parent.mkdir(parents=True, exist_ok=True)
    scaffolds = bin_scaffolds(args.stb, args.genome) if args.genome else []
    if args.genome and not scaffolds:
        raise SystemExit(f"{args.stb}: no scaffold in bin {args.genome}")
    if mapped_reads(args.bam, scaffolds) == 0:
        args.out_dir.mkdir(parents=True, exist_ok=True)
        where = f" on {args.genome}" if args.genome else ""
        (args.out_dir / EMPTY).write_text(f"{args.bam.name} has no mapped reads{where}\n")
        print(f"{args.bam}: no mapped reads{where}; wrote an empty profile")
        return
    if not scaffolds:
        run_tool(profile_command(args))
        return
    listing = args.out_dir.parent / f".{args.out_dir.name}.scaffolds.txt"
    listing.write_text("".join(f"{name}\n" for name in scaffolds))
    try:
        run_tool(profile_command(args, listing))
    finally:
        listing.unlink(missing_ok=True)


def mapped_reads(bam: Path, regions: list[str] | None = None) -> int:
    """The mapped reads in ``bam`` (``samtools view -c -F 4``), on ``regions`` (scaffold
    names, which need the BAM's index) when given."""
    try:
        done = subprocess.run(
            ["samtools", "view", "-c", "-F", "4", str(bam), *(regions or [])],
            check=True,
            capture_output=True,
            text=True,
        )
    except (FileNotFoundError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"samtools view failed on {bam}: {error}") from None
    return int(done.stdout.strip())


def run_compare(args: argparse.Namespace) -> None:
    n = len(args.profiles)
    for profile in args.profiles:
        if not profile.is_dir():
            raise SystemExit(f"{profile}: no such inStrain profile")
    work_dir = args.work_dir or Path(f"{args.out}.compare")
    profiled = [profile for profile in args.profiles if not (profile / EMPTY).exists()]
    rows: list[dict[str, str]] = []
    if len(profiled) >= 2:
        run_tool(compare_command(args, work_dir, profiled))
        rows = read_compare_table(find_compare_table(work_dir))
        if args.genome:
            rows = genome_rows(rows, args.genome)
    row = summarize(
        rows,
        arm=args.arm,
        depth=args.depth,
        n_profiles=n,
        popani_threshold=args.popani_threshold,
        min_compared_frac=args.min_compared_frac,
    )
    write_table(args.out, [row])
    print(f"{args.arm}@{args.depth}: {row['n_pairs_compared']}/{row['n_pairs']} pairs compared")


def run_merge(args: argparse.Namespace) -> None:
    rows = []
    for table in args.tables:
        if not table.is_file():
            raise SystemExit(f"{table}: no such file")
        with table.open(newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if tuple(reader.fieldnames or ()) != COLUMNS:
                raise SystemExit(f"{table}: columns are not {', '.join(COLUMNS)}")
            rows.extend(reader)
    rows.sort(key=lambda r: (r["arm"], int(r["depth"])))
    write_table(args.out, rows)


def run_tool(command: list[str]) -> None:
    try:
        subprocess.run(command, check=True)
    except (FileNotFoundError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"{command[0]} {command[1]} failed: {error}") from None


def find_compare_table(work_dir: Path) -> Path:
    found = sorted(work_dir.glob(f"output/*{COMPARE_TABLE}"))
    if len(found) != 1:
        raise SystemExit(f"{work_dir}: expected one *{COMPARE_TABLE} in output/, found {found}")
    return found[0]


def read_compare_table(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def genome_rows(rows: list[dict[str, str]], genome: str) -> list[dict[str, str]]:
    """The rows of ``genome`` in a genome-wide compare table (its ``genome`` column). A table
    without that column is the one genome inStrain was asked for, and is kept whole."""
    return [row for row in rows if row.get("genome", genome) == genome]


def number(value: str | None) -> float | None:
    """A finite float, or ``None`` for an empty, ``NA`` or ``nan`` cell."""
    if value is None or value.strip() == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def summarize(
    rows: list[dict[str, str]],
    *,
    arm: str,
    depth: int,
    n_profiles: int,
    popani_threshold: float = 0.99999,
    min_compared_frac: float = 0.5,
) -> dict[str, str]:
    """One ``baseline-ladder.tsv`` row from the rows of a genome-wide compare table."""
    compared: dict[frozenset[str], tuple[float, float]] = {}
    for row in rows:
        popani = number(row.get("popANI"))
        frac = number(row.get("percent_compared"))
        bases = number(row.get("compared_bases_count"))
        if popani is None or frac is None or bases == 0:
            continue
        compared[frozenset((row["name1"], row["name2"]))] = (popani, frac)
    n_compared = len(compared)
    if n_compared:
        values = list(compared.values())
        same = sum(1 for a, f in values if a >= popani_threshold and f >= min_compared_frac)
        median_ani = _fmt(statistics.median(a for a, _ in values))
        frac_same = _fmt(same / n_compared)
        median_frac = _fmt(statistics.median(f for _, f in values))
    else:
        median_ani = frac_same = median_frac = NA
    return {
        "arm": arm,
        "depth": str(depth),
        "n_pairs": str(len(list(combinations(range(n_profiles), 2)))),
        "n_pairs_compared": str(n_compared),
        "median_popANI": median_ani,
        "frac_same_strain": frac_same,
        "median_compared_frac": median_frac,
    }


def _fmt(value: float) -> str:
    return f"{value:.10g}"


def write_table(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
