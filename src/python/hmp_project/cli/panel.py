"""``panel``: the final locus panel, after the screens.

Joins ``tr-loci.tsv`` with the two screens' fragment counts and keeps the loci a read
could be assigned to unambiguously:

- **Human screen** (``--human``): CHM13 cut into fragments and run through the gate's own
  k-mer match. A locus any human fragment hits is excluded, because a read that matches
  it cannot be told from host.
- **Mock screen** (``--mock``): the same, over the mock community's genomes. It annotates
  and never excludes. Most target genera and every kit genus are not in the mock
  community, so a locus with no mock hit is the usual case, not a failed one.

- **Polymorphism status** (``--min-genomes``, ``--min-presence``, ``--min-alleles``): the
  study compares allele diversity between species, which says nothing where every strain
  carries the same length. A species is *eligible* with at least ``--min-genomes`` genomes
  in the taxa table; a locus is *core* in it when at least ``--min-presence`` of its genomes
  have a ``single`` genotype call for it and *polymorphic* when those calls carry at least
  ``--min-alleles`` distinct gaps. Presence and alleles come from the genotype calls, not
  the finder's: the finder reports a tract only at three or more copies, so it misses
  contracted alleles and would count most loci as rare. It is the same rule for every species
  and role. A species is the taxa table's ``species_cluster`` (an ANI cluster, see
  ``species``), not the name-based ``species``. Each member row's ``poly_status`` is
  ``polymorphic``, ``monomorphic`` (core, too few alleles), ``rare`` (not core) or
  ``ineligible`` (species not eligible), unless a genotype override below applies. A genome's
  extra copies of a locus never count as alleles. The status
  selects nothing here: every member row stays in ``--table`` and every locus stays in the
  gate, so the gate does not change with the polymorphism rule. Analyses select the
  ``polymorphic`` (and ``ineligible``) rows from ``--table``.
  ``--species-summary`` has one row per species: ``species``, ``genomes``, ``eligible``,
  ``loci_seen``, ``core_loci``, ``polymorphic_core_loci`` and ``kept`` (loci that pass the
  human screen and are polymorphic, or of any status when the species is ineligible, and in
  either case are neither ``nonspecific`` nor ``multicopy``), and the counts of
  ``nonspecific_loci`` and ``multicopy_loci`` among the species' loci.

- **Genotype overrides** (``--genotypes``, from ``genotype`` run over every locus in every
  panel genome, without ``--taxa``): two artifacts inflate allele diversity without any
  real variation, so a locus carrying either has the same ``poly_status`` on every member
  row, and neither status is selected. ``nonspecific``: the locus's member genomes span
  more than one species, or a genome of a species that is not one of its members has a
  ``single`` or ``multi`` call for it (``edge`` is ignored), so reads of several species
  would pile onto one locus. ``multicopy`` (when not nonspecific): a genome of the locus's
  species has a ``multi`` call, or a member genome has more than one member row or
  ``rep_length`` for it, so one clone yields several alleles. Specificity is checked against
  the panel's own genomes only, not against genomes outside the panel.

Each group is also labelled from the genome-to-taxon table (``--taxa``, from ``species``): the
members' genera, roles, and whether the group spans more than one genus. A genome the table
lacks is an error.

Outputs:

- ``--table``: ``tr-loci.tsv``'s columns for the loci that pass the human screen, then
  ``human_fragments`` (always zero here), ``mock_fragments``, and the group's
  ``genera`` (sorted, ``;``-joined), ``role``
  (its members' roles, sorted and ``;``-joined, so a group of kit and target genomes reads
  ``kit;target``) and ``shared`` (``true`` if it has more than one genus). Every member row
  of a group carries the same three values. A final ``poly_status`` column is the member's
  own, as above.
- ``--gate-out``: the gate's reference, the records from ``tr-loci.fa`` of every locus that
  passes the human screen, whatever its ``poly_status``, in ``tr-loci.fa``'s order.

Every sequence in ``--gate-out`` is uppercase ``ACGT`` only, and so is each anchor column of
``--table``; a record or row with any other base is an error, not dropped.

A screen that names a locus the table lacks is from a different ``tr-loci.tsv``, and is an
error.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from hmp_project.cli.loci import NON_ACGT
from hmp_project.cli.taxa import SPECIES_CLUSTER, read_taxa

ID_SEPARATOR = "|"
SEQUENCE_COLUMNS = ("left_anchor", "right_anchor")
SCREEN_COLUMNS = ("human_fragments", "mock_fragments")
TAXON_COLUMNS = ("genera", "role", "shared")
POLY_COLUMN = "poly_status"
SELECTED_STATUSES = ("polymorphic", "ineligible")
NONSPECIFIC = "nonspecific"
MULTICOPY = "multicopy"
OVERRIDES = (NONSPECIFIC, MULTICOPY)
SUMMARY_COLUMNS = (
    "species",
    "genomes",
    "eligible",
    "loci_seen",
    "core_loci",
    "polymorphic_core_loci",
    "nonspecific_loci",
    "multicopy_loci",
    "kept",
)
GROUP_SEPARATOR = ";"


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "panel",
        help="drop loci the human screen hit, annotate with the mock screen, label polymorphism",
    )
    parser.add_argument("loci", type=Path, metavar="TR_LOCI_TSV", help="from `loci --table`")
    parser.add_argument("fasta", type=Path, metavar="TR_LOCI_FA", help="from `loci --out`")
    parser.add_argument("--human", type=Path, required=True, metavar="TSV")
    parser.add_argument("--mock", type=Path, required=True, metavar="TSV")
    parser.add_argument("--taxa", type=Path, required=True, metavar="TSV", help="from `taxa`")
    parser.add_argument(
        "--genotypes",
        type=Path,
        nargs="+",
        required=True,
        metavar="TSV",
        help="from `genotype --out` without --taxa, over every panel genome",
    )
    parser.add_argument(
        "--min-genomes",
        type=int,
        default=10,
        help="a species needs this many genomes to be filtered for polymorphism",
    )
    parser.add_argument(
        "--min-presence",
        type=float,
        default=0.5,
        help="a locus is core in a species when in this fraction of its genomes",
    )
    parser.add_argument(
        "--min-alleles",
        type=int,
        default=2,
        help="a core locus is polymorphic with this many distinct rep_length values",
    )
    parser.add_argument("--species-summary", type=Path, help="write the per-species summary here")
    parser.add_argument("--table", type=Path, default=Path("tr-panel.tsv"))
    parser.add_argument("--gate-out", type=Path, default=Path("tr-gate.fa"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    if args.min_genomes < 0 or args.min_alleles < 0 or not 0 <= args.min_presence <= 1:
        raise SystemExit(
            "--min-genomes and --min-alleles must not be negative, "
            "and --min-presence must be between 0 and 1"
        )
    try:
        summary = build_panel(
            args.loci,
            args.fasta,
            args.human,
            args.mock,
            args.taxa,
            args.genotypes,
            table=args.table,
            out=args.gate_out,
            min_genomes=args.min_genomes,
            min_presence=args.min_presence,
            min_alleles=args.min_alleles,
            species_summary=args.species_summary,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(
        f"{summary['groups']} groups: {summary['excluded']} excluded by the human screen, "
        f"{summary['kept']} kept ({summary['annotated']} hit by the mock screen, "
        f"{summary['selected']} polymorphic or ineligible) -> {args.table}, {args.gate_out}"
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


def read_genotypes(
    paths: list[Path],
) -> tuple[dict[str, dict[str, set[str]]], dict[str, dict[str, str]]]:
    """The genomes with a ``single`` or ``multi`` call, by locus then call kind, and each
    ``single`` call's gap, by locus then genome.

    ``edge`` rows are ignored: an anchor near a contig end is not a copy.
    """
    calls: dict[str, dict[str, set[str]]] = {}
    gaps: dict[str, dict[str, str]] = {}
    for path in paths:
        with path.open(newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                kind, _, gap = row["call"].partition(":")
                if kind in ("single", "multi"):
                    calls.setdefault(row["locus_id"], {}).setdefault(kind, set()).add(row["genome"])
                if kind == "single":
                    gaps.setdefault(row["locus_id"], {})[row["genome"]] = gap
    return calls, gaps


def locus_overrides(
    rows: list[dict[str, str]],
    taxa: dict[str, dict[str, str]],
    genotypes: dict[str, dict[str, set[str]]],
) -> dict[str, str]:
    """``nonspecific`` or ``multicopy`` for each locus that is one, by locus id."""
    known = {row["locus_id"] for row in rows}
    unknown = sorted(genotypes.keys() - known)
    if unknown:
        raise ValueError(f"the genotypes name loci not in the loci table, e.g. {unknown[0]}")
    species: dict[str, set[str]] = {}
    copies: dict[tuple[str, str], set[str]] = {}
    rows_per_genome: dict[tuple[str, str], int] = {}
    for row in rows:
        if row["genome"] not in taxa:
            raise ValueError(
                f"genome {row['genome']} of {row['locus_id']} is not in the taxa table"
            )
        key = (row["locus_id"], row["genome"])
        species.setdefault(row["locus_id"], set()).add(taxa[row["genome"]][SPECIES_CLUSTER])
        copies.setdefault(key, set()).add(row["rep_length"])
        rows_per_genome[key] = rows_per_genome.get(key, 0) + 1
    several_copies = {
        locus
        for (locus, genome), n in rows_per_genome.items()
        if n > 1 or len(copies[locus, genome]) > 1
    }

    def species_of(genome: str) -> str:
        if genome not in taxa:
            raise ValueError(f"genotyped genome {genome} is not in the taxa table")
        return taxa[genome][SPECIES_CLUSTER]

    overrides = {}
    for locus, own in species.items():
        calls = genotypes.get(locus, {})
        called = calls.get("single", set()) | calls.get("multi", set())
        if len(own) > 1 or any(species_of(genome) not in own for genome in called):
            overrides[locus] = NONSPECIFIC
        elif locus in several_copies or any(
            species_of(genome) in own for genome in calls.get("multi", set())
        ):
            overrides[locus] = MULTICOPY
    return overrides


def polymorphism(
    rows: list[dict[str, str]],
    taxa: dict[str, dict[str, str]],
    *,
    min_genomes: int,
    min_presence: float,
    min_alleles: int,
    excluded: set[str],
    overrides: dict[str, str],
    gaps: dict[str, dict[str, str]],
) -> tuple[list[str], list[dict[str, str | int]]]:
    """Each row's ``poly_status`` and one summary row per species.

    The rule is the same for every species: it never looks at a genome's role. A locus in
    ``overrides`` has that status on every row and in every species, and is never
    ``kept``. A locus in ``excluded`` has a status but is not counted as ``kept``.
    """
    genomes: dict[str, set[str]] = {}
    for genome, taxon in taxa.items():
        genomes.setdefault(taxon[SPECIES_CLUSTER], set()).add(genome)
    keys: set[tuple[str, str]] = set()
    for row in rows:
        if row["genome"] not in taxa:
            raise ValueError(
                f"genome {row['genome']} of {row['locus_id']} is not in the taxa table"
            )
        keys.add((row["locus_id"], taxa[row["genome"]][SPECIES_CLUSTER]))

    def status(locus: str, species: str) -> str:
        if locus in overrides:
            return overrides[locus]
        if len(genomes[species]) < min_genomes:
            return "ineligible"
        called = {
            genome: gap for genome, gap in gaps.get(locus, {}).items() if genome in genomes[species]
        }
        if len(called) < min_presence * len(genomes[species]):
            return "rare"
        return "polymorphic" if len(set(called.values())) >= min_alleles else "monomorphic"

    statuses = {key: status(*key) for key in keys}
    summary = []
    for species in sorted(genomes):
        found = [s for (_, sp), s in statuses.items() if sp == species]
        passing = [
            s for (locus, sp), s in statuses.items() if sp == species and locus not in excluded
        ]
        eligible = len(genomes[species]) >= min_genomes
        nonspecific = found.count(NONSPECIFIC)
        polymorphic = found.count("polymorphic")
        core = polymorphic + found.count("monomorphic")
        summary.append(
            {
                "species": species,
                "genomes": len(genomes[species]),
                "eligible": "true" if eligible else "false",
                "loci_seen": len(found),
                "core_loci": core,
                "polymorphic_core_loci": polymorphic,
                "nonspecific_loci": nonspecific,
                "multicopy_loci": found.count(MULTICOPY),
                "kept": passing.count("polymorphic")
                if eligible
                else sum(1 for s in passing if s not in OVERRIDES),
            }
        )
    return [
        statuses[row["locus_id"], taxa[row["genome"]][SPECIES_CLUSTER]] for row in rows
    ], summary


def build_panel(
    loci: Path,
    fasta: Path,
    human: Path,
    mock: Path,
    taxa: Path,
    genotypes: list[Path],
    *,
    table: Path,
    out: Path,
    min_genomes: int = 10,
    min_presence: float = 0.5,
    min_alleles: int = 2,
    species_summary: Path | None = None,
) -> dict[str, int]:
    """Write the panel's table and the gate's FASTA, and return counts of groups in,
    excluded by the human screen, kept, kept with a mock hit and kept with a ``polymorphic``
    or ``ineligible`` member row.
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
    calls, gaps = read_genotypes(genotypes)
    poly, summary = polymorphism(
        rows,
        genome_taxa,
        min_genomes=min_genomes,
        min_presence=min_presence,
        min_alleles=min_alleles,
        excluded=excluded,
        overrides=locus_overrides(rows, genome_taxa, calls),
        gaps=gaps,
    )
    for row, status in zip(rows, poly, strict=True):
        row[POLY_COLUMN] = status
    if species_summary is not None:
        species_summary.parent.mkdir(parents=True, exist_ok=True)
        with species_summary.open("w", newline="") as f:
            writer = csv.DictWriter(f, SUMMARY_COLUMNS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(summary)

    kept = known - excluded
    rows = [row for row in rows if row["locus_id"] in kept]
    labels = group_taxa(rows, genome_taxa)
    for row in rows:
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
        writer.writerow([*columns, *SCREEN_COLUMNS, *TAXON_COLUMNS, POLY_COLUMN])
        for row in rows:
            locus = row["locus_id"]
            writer.writerow(
                [
                    *(row[c] for c in columns),
                    human_hits.get(locus, 0),
                    mock_hits.get(locus, 0),
                    *labels[locus],
                    row[POLY_COLUMN],
                ]
            )
    partial.replace(table)

    write_kept_records(fasta, kept, out)
    return {
        "groups": len(known),
        "excluded": len(excluded),
        "kept": len(kept),
        "selected": len({r["locus_id"] for r in rows if r[POLY_COLUMN] in SELECTED_STATUSES}),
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
