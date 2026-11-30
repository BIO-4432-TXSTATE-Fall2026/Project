"""``panel``: the final locus panel, after the screens.

Joins ``tr-loci.tsv`` with the two screens' fragment counts and keeps the loci a read
could be assigned to unambiguously:

- **Human screen** (``--human``): CHM13 cut into fragments and run through the gate's own
  k-mer match. A locus any human fragment hits is excluded, because a read that matches
  it cannot be told from host.
- **Mock screen** (``--mock``): the same, over the mock community's genomes. It annotates
  and never excludes. Most target genera and every kit genus are not in the mock
  community, so a locus with no mock hit is the usual case, not a failed one.

Each group is also labelled from the genome-to-taxon table (``--taxa``, from ``taxa``): the
members' genera, roles, and whether the group spans more than one genus. A genome the table
lacks is an error.

Outputs:

- ``--table``: ``tr-loci.tsv``'s columns for the kept loci, then ``human_fragments`` (always
  zero here), ``mock_fragments``, and the group's ``genera`` (sorted, ``;``-joined), ``role``
  (its members' roles, sorted and ``;``-joined, so a group of kit and target genomes reads
  ``kit;target``) and ``shared`` (``true`` if it has more than one genus). Every member row
  of a group carries the same three values.
- ``--out``: the gate's reference, the kept loci's records from ``tr-loci.fa``.

Every sequence in ``--out`` is uppercase ``ACGT`` only, and so is each anchor column of
``--table``; a record or row with any other base is an error, not dropped.

A screen that names a locus the table lacks is from a different ``tr-loci.tsv``, and is an
error.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from hmp_project.cli.loci import NON_ACGT
from hmp_project.cli.taxa import read_taxa

ID_SEPARATOR = "|"
SEQUENCE_COLUMNS = ("left_anchor", "right_anchor")
SCREEN_COLUMNS = ("human_fragments", "mock_fragments")
TAXON_COLUMNS = ("genera", "role", "shared")
GROUP_SEPARATOR = ";"


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "panel", help="drop loci the human screen hit and annotate with the mock screen"
    )
    parser.add_argument("loci", type=Path, metavar="TR_LOCI_TSV", help="from `loci --table`")
    parser.add_argument("fasta", type=Path, metavar="TR_LOCI_FA", help="from `loci --out`")
    parser.add_argument("--human", type=Path, required=True, metavar="TSV")
    parser.add_argument("--mock", type=Path, required=True, metavar="TSV")
    parser.add_argument("--taxa", type=Path, required=True, metavar="TSV", help="from `taxa`")
    parser.add_argument("--table", type=Path, default=Path("tr-panel.tsv"))
    parser.add_argument("--out", type=Path, default=Path("tr-panel.fa"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    try:
        summary = build_panel(
            args.loci,
            args.fasta,
            args.human,
            args.mock,
            args.taxa,
            table=args.table,
            out=args.out,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(
        f"{summary['groups']} groups: {summary['excluded']} excluded by the human screen, "
        f"{summary['kept']} kept ({summary['annotated']} hit by the mock screen) "
        f"-> {args.table}, {args.out}"
    )


def read_screen(path: Path) -> dict[str, int]:
    with path.open(newline="") as f:
        return {row["locus_id"]: int(row["fragments"]) for row in csv.DictReader(f, delimiter="\t")}


def group_taxa(rows: list[dict[str, str]], taxa: dict[str, dict[str, str]]) -> dict[str, list[str]]:
    """Each locus group's ``[genera, role, shared]`` columns, from its members' genomes."""
    members: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        if row["genome"] not in taxa:
            raise ValueError(
                f"genome {row['genome']} of {row['locus_id']} is not in the taxa table"
            )
        members.setdefault(row["locus_id"], []).append(taxa[row["genome"]])
    labels = {}
    for locus, group in members.items():
        genera = sorted({taxon["genus"] for taxon in group})
        roles = sorted({taxon["role"] for taxon in group})
        labels[locus] = [
            GROUP_SEPARATOR.join(genera),
            GROUP_SEPARATOR.join(roles),
            "true" if len(genera) > 1 else "false",
        ]
    return labels


def build_panel(
    loci: Path, fasta: Path, human: Path, mock: Path, taxa: Path, *, table: Path, out: Path
) -> dict[str, int]:
    """Write the panel's table and FASTA, and return counts of groups in, excluded, kept
    and kept with a mock hit.
    """
    genome_taxa = read_taxa(taxa)
    with loci.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        columns = list(reader.fieldnames or [])
        rows = list(reader)
    known = {row["locus_id"] for row in rows}
    screens = {"human": read_screen(human), "mock": read_screen(mock)}
    for name, counts in screens.items():
        unknown = sorted(counts.keys() - known)
        if unknown:
            raise ValueError(f"the {name} screen names loci not in {loci}, e.g. {unknown[0]}")

    human_hits, mock_hits = screens["human"], screens["mock"]
    excluded = {locus for locus in known if human_hits.get(locus, 0) > 0}
    kept = known - excluded
    labels = group_taxa(rows, genome_taxa)
    for row in rows:
        if row["locus_id"] in kept:
            for column in SEQUENCE_COLUMNS:
                if column in row and NON_ACGT.search(row[column]):
                    raise ValueError(
                        f"{row['locus_id']} {row['genome']}: {column} has non-ACGT bases "
                        f"{sorted(set(''.join(NON_ACGT.findall(row[column]))))}"
                    )

    table.parent.mkdir(parents=True, exist_ok=True)
    partial = table.with_name(f".{table.name}.part")
    with partial.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow([*columns, *SCREEN_COLUMNS, *TAXON_COLUMNS])
        for row in rows:
            locus = row["locus_id"]
            if locus in kept:
                writer.writerow(
                    [
                        *(row[c] for c in columns),
                        human_hits.get(locus, 0),
                        mock_hits.get(locus, 0),
                        *labels[locus],
                    ]
                )
    partial.replace(table)

    write_kept_records(fasta, kept, out)
    return {
        "groups": len(known),
        "excluded": len(excluded),
        "kept": len(kept),
        "annotated": sum(1 for locus in kept if mock_hits.get(locus, 0) > 0),
    }


def write_kept_records(fasta: Path, kept: set[str], out: Path) -> None:
    """Copy the records of ``fasta`` whose locus id is in ``kept``, in order."""
    out.parent.mkdir(parents=True, exist_ok=True)
    partial = out.with_name(f".{out.name}.part")
    keeping = False
    with fasta.open() as src, partial.open("w") as dest:
        for line in src:
            if line.startswith(">"):
                header = line[1:].strip()
                keeping = header.split(ID_SEPARATOR, 1)[0] in kept
            elif keeping and NON_ACGT.search(line.strip()):
                bad = sorted(set("".join(NON_ACGT.findall(line.strip()))))
                partial.unlink()
                raise ValueError(f"record {header} has non-ACGT bases {bad}")
            if keeping:
                dest.write(line)
    partial.replace(out)
