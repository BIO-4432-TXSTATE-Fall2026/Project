"""``screen``: count, per locus, the fragments a k-mer screen matched.

Reads the FASTA bbduk writes for the reads that matched a reference, run with
``rename=t``. That option appends the matched references to each header, tab separated,
each with the number of k-mers it hit::

    >chrT desc_100-199<TAB>L000007|a|c:0-1=16<TAB>L000009|b|c:0-1=6

A reference is a record of ``tr-loci.fa``, named ``<locus_id>|<genome>|<contig>:<l>-<r>``,
so the locus id is the name up to the first ``|``. Each locus is counted once per
fragment, however many of its records or k-mers the fragment hit.

bbduk credits a k-mer shared by several references to the first one loaded, so a fragment
is only ever credited to the loci that own the k-mers it hit. Sequence lines are skipped:
only headers carry matches.

Output is ``locus_id`` and ``fragments``, sorted by locus, for the loci that were hit; a
locus missing from it was not matched.

``mask-tracts`` prepares a reference for a screen that ignores the repeat itself. Each
record of ``tr-loci.fa`` is a locus padded with flank, and a k-mer lying wholly inside a
tract such as ``(AT)n`` hits any genome that has the same microsatellite, however unique
the flanks. The command writes the FASTA with every tract replaced by ``N``. bbduk does not
index k-mers that contain ``N``, so only k-mers that touch a flank can hit. A record's
tracts are the members of its locus, in ``tr-loci.tsv``, on the same genome and contig that
lie inside the record's coordinates.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from collections.abc import Iterable
from pathlib import Path

ID_SEPARATOR = "|"
MASK = "N"
COLUMNS = ("locus_id", "fragments")


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "screen", help="count per locus the fragments bbduk (rename=t) matched, from stdin"
    )
    parser.add_argument(
        "--in", dest="source", type=Path, help="matched-fragment FASTA; default: stdin"
    )
    parser.add_argument("--out", type=Path, default=Path("screen.tsv"))
    parser.set_defaults(handler=run)

    mask = commands.add_parser(
        "mask-tracts", help="replace each record's repeat tract in tr-loci.fa with N"
    )
    mask.add_argument("fasta", type=Path, metavar="TR_LOCI_FA", help="from `loci --out`")
    mask.add_argument("table", type=Path, metavar="TR_LOCI_TSV", help="from `loci --table`")
    mask.add_argument("--out", type=Path, default=Path("tr-loci.masked.fa"))
    mask.set_defaults(handler=run_mask)


def run(args: argparse.Namespace) -> None:
    try:
        if args.source is None:
            counts = count_fragments(sys.stdin)
        else:
            with args.source.open() as f:
                counts = count_fragments(f)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    args.out.write_text(
        "\t".join(COLUMNS)
        + "\n"
        + "".join(f"{locus}\t{n}\n" for locus, n in sorted(counts.items()))
    )
    print(f"{sum(counts.values())} fragment hits over {len(counts)} loci -> {args.out}")


def matched_loci(header: str) -> set[str]:
    """The locus ids a ``rename=t`` header names. A header with no matches names none."""
    _, *matches = header.rstrip("\n").split("\t")
    loci = set()
    for match in matches:
        name, sep, count = match.rpartition("=")
        if not sep or not count.isdigit() or not name:
            raise ValueError(f"not a matched reference, expected name=count: {match!r}")
        loci.add(name.split(ID_SEPARATOR, 1)[0])
    return loci


def count_fragments(lines: Iterable[str]) -> Counter[str]:
    """Fragments matched per locus id, over the headers in ``lines``."""
    counts: Counter[str] = Counter()
    for line in lines:
        if line.startswith(">"):
            counts.update(matched_loci(line))
    return counts


def run_mask(args: argparse.Namespace) -> None:
    try:
        records = mask_tracts(args.fasta, args.table, args.out)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(f"{records} records masked -> {args.out}")


def read_tracts(table: Path) -> dict[tuple[str, str, str], list[tuple[int, int]]]:
    """Each locus member's tract, ``(start, end)`` 0-based half-open, by (locus, genome, contig)."""
    tracts: dict[tuple[str, str, str], list[tuple[int, int]]] = {}
    with table.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["locus_id"], row["genome"], row["contig"])
            tracts.setdefault(key, []).append((int(row["start"]), int(row["end"])))
    return tracts


def masked_sequence(
    header: str, sequence: str, tracts: dict[tuple[str, str, str], list[tuple[int, int]]]
) -> str:
    """``sequence`` with the tracts its ``<locus>|<genome>|<contig>:<l>-<r>`` header covers as N."""
    try:
        locus, genome, rest = header.split(ID_SEPARATOR, 2)
        contig, _, span = rest.rpartition(":")
        left, _, right = span.partition("-")
        left, right = int(left), int(right)
    except ValueError:
        raise ValueError(
            f"not a locus record name, expected locus|genome|contig:l-r: {header!r}"
        ) from None
    if right - left != len(sequence):
        raise ValueError(f"{header} spans {right - left} bases but has {len(sequence)}")
    inside = [
        (start, end)
        for start, end in tracts.get((locus, genome, contig), [])
        if left <= start and end <= right
    ]
    if not inside:
        raise ValueError(f"no tract in the table lies inside record {header}")
    bases = list(sequence)
    for start, end in inside:
        bases[start - left : end - left] = MASK * (end - start)
    return "".join(bases)


def mask_tracts(fasta: Path, table: Path, out: Path) -> int:
    """Write ``fasta`` to ``out`` with each record's tract masked; return the record count."""
    tracts = read_tracts(table)
    out.parent.mkdir(parents=True, exist_ok=True)
    partial = out.with_name(f".{out.name}.part")
    count = 0
    header = None
    sequence: list[str] = []

    def flush(dest) -> None:
        nonlocal count
        if header is not None:
            dest.write(f">{header}\n{masked_sequence(header, ''.join(sequence), tracts)}\n")
            count += 1

    with fasta.open() as src, partial.open("w") as dest:
        for line in src:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush(dest)
                header, sequence = line[1:], []
            else:
                sequence.append(line)
        flush(dest)
    partial.replace(out)
    return count
