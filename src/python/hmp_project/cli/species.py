"""``species``: group the panel's genomes into species by 95% ANI, not by name.

Names disagree across sources: HMP's listing says *Prevotella copri* where NCBI now says
*Segatella copri*, and a draft is named ``Fusobacterium sp. 3_1_27`` for a species NCBI
calls *F. vincentii*. Grouping by name silently splits such a species, so the species of
a genome is the cluster it falls in by average nucleotide identity.

**Input.** ``--taxa`` is the name-based table ``taxa`` writes, over the panel's genomes
and the premise gate's control genomes (rows of role ``control``). ``--ani`` is skani's
edge list for every genome of that table, ``skani triangle -E``: ``Ref_file, Query_file,
ANI, Align_fraction_ref, Align_fraction_query, Ref_name, Query_name``, with ``--genomes``
(``genome, path`` as ``genomes`` writes) mapping each file back to its genome. skani
reports a pair only when its ANI and aligned fraction clear its own screens, so a pair it
omits is a pair that is not alike enough.

**Clusters.** Two genomes are linked when their ANI is at least ``--min-ani`` (95) and
the aligned fraction of the shorter genome is at least ``--min-af`` (50%). The shorter
genome has the larger aligned fraction, so the test is on the larger of skani's two
fractions. A cluster is a connected component of the links. The rule uses no ordering
and no linkage average, so the same genomes give the same clusters in any input order.
A component can chain: A links B and B links C while A and C are less than 95% alike.
``species-clusters.tsv`` reports ``min_ani``, the lowest ANI skani reports between two
members, and ``chained``, ``true`` when some pair of members is not itself linked, so
those clusters can be reviewed.

**Names.** A cluster is named after the most common ``species`` among its genomes that
come from ``ncbi`` specs, because the HMP listing's names are the unreliable ones; a tie
goes to the alphabetically first name. A cluster with no ``ncbi`` genome has the most
common name among all its genomes, with the same tie rule, behind the marker
``cluster:`` (``cluster:Fusobacterium sp. 3_1_27``), so it cannot be mistaken for an
NCBI name. Two clusters that come out with the same name (one species split by the
threshold) are told apart: the largest keeps the name, ties going to the cluster whose
first genome sorts first, and the rest take `` #2``, `` #3`` in the same order.

**Outputs.** ``--out`` is ``genome-taxa.tsv`` for the panel's genomes: the name-based
columns plus ``species_cluster``. ``--control-out`` is the same table for the control
genomes. ``--clusters`` has one row per cluster: ``species_cluster, n_genomes, n_ncbi,
min_ani, chained, genomes``. ``--overlap`` lists each control genome with an ANI of at
least ``--overlap-ani`` (99.9) to a panel genome: ``control, panel, ani, af_control,
af_panel``. The control is meant to be unlike the panel, so a row there is for review;
nothing is removed.

A genome of the table that skani never reports is a cluster of its own.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from hmp_project.cli.taxa import COLUMNS as TAXA_COLUMNS
from hmp_project.cli.taxa import SPECIES_CLUSTER
from hmp_project.manifest import Spec

COLUMNS = (*TAXA_COLUMNS, SPECIES_CLUSTER)
CLUSTER_COLUMNS = ("species_cluster", "n_genomes", "n_ncbi", "min_ani", "chained", "genomes")
OVERLAP_COLUMNS = ("control", "panel", "ani", "af_control", "af_panel")
CONTROL_ROLE = "control"
UNNAMED_MARKER = "cluster:"
MIN_ANI = 95.0
MIN_AF = 50.0
OVERLAP_ANI = 99.9


@dataclass(frozen=True)
class Pair:
    """skani's ANI between two genomes and the aligned fraction of each, both in percent."""

    a: str
    b: str
    ani: float
    af_a: float
    af_b: float


@dataclass(frozen=True)
class Cluster:
    genomes: tuple[str, ...]
    min_ani: float | None
    chained: bool


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "species", help="cluster the panel's genomes into species by 95%% ANI"
    )
    parser.add_argument("specs", type=Path, nargs="+", metavar="SPEC", help="the genome specs")
    parser.add_argument("--taxa", type=Path, required=True, metavar="TSV", help="from `taxa`")
    parser.add_argument("--ani", type=Path, required=True, metavar="TSV", help="skani triangle -E")
    parser.add_argument(
        "--genomes", type=Path, required=True, metavar="TSV", help="genome, path, from `genomes`"
    )
    parser.add_argument("--min-ani", type=float, default=MIN_ANI, help="link at this ANI (%%)")
    parser.add_argument(
        "--min-af",
        type=float,
        default=MIN_AF,
        help="link at this aligned fraction of the shorter genome (%%)",
    )
    parser.add_argument(
        "--overlap-ani", type=float, default=OVERLAP_ANI, help="report control overlaps at this ANI"
    )
    parser.add_argument("--out", type=Path, default=Path("genome-taxa.tsv"))
    parser.add_argument("--control-out", type=Path, default=Path("control-taxa.tsv"))
    parser.add_argument("--clusters", type=Path, default=Path("species-clusters.tsv"))
    parser.add_argument("--overlap", type=Path, default=Path("species-overlap.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    try:
        taxa = read_rows(args.taxa)
        ncbi = ncbi_genomes(taxa, [Spec.load(path) for path in args.specs])
        pairs = read_skani(args.ani, read_genome_paths(args.genomes))
        genomes = [row["genome"] for row in taxa]
        clusters = cluster_genomes(genomes, pairs, min_ani=args.min_ani, min_af=args.min_af)
        names = name_clusters(clusters, {row["genome"]: row["species"] for row in taxa}, ncbi)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    cluster_of = {genome: names[c.genomes] for c in clusters for genome in c.genomes}
    rows = [{**row, SPECIES_CLUSTER: cluster_of[row["genome"]]} for row in taxa]
    write_tsv(args.out, COLUMNS, (r for r in rows if r["role"] != CONTROL_ROLE))
    write_tsv(args.control_out, COLUMNS, (r for r in rows if r["role"] == CONTROL_ROLE))
    write_tsv(args.clusters, CLUSTER_COLUMNS, cluster_rows(clusters, names, ncbi))
    control = {row["genome"] for row in taxa if row["role"] == CONTROL_ROLE}
    overlaps = control_overlaps(pairs, control, args.overlap_ani)
    write_tsv(args.overlap, OVERLAP_COLUMNS, overlaps)
    chained = sum(c.chained for c in clusters)
    print(
        f"{len(taxa)} genomes, {len(clusters)} species clusters ({chained} chained), "
        f"{len(overlaps)} control-panel overlaps -> {args.out}"
    )


def write_tsv(path: Path, columns: Sequence[str], rows: Iterable[Mapping[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows([row[c] for c in columns] for row in rows)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_genome_paths(path: Path) -> dict[str, str]:
    """Map each file path of a ``genomes`` list (``genome, path``) to its genome."""
    with path.open(newline="") as f:
        return {file: genome for genome, file in csv.reader(f, delimiter="\t")}


def ncbi_genomes(taxa: Iterable[Mapping[str, str]], specs: Iterable[Spec]) -> set[str]:
    """The genomes of ``taxa`` whose spec has the ``ncbi`` dataset."""
    ncbi_specs = {spec.path.stem for spec in specs if spec.dataset == "ncbi"}
    return {row["genome"] for row in taxa if row["spec"] in ncbi_specs}


def read_skani(path: Path, genome_of_file: Mapping[str, str]) -> list[Pair]:
    """The pairs of a ``skani triangle -E`` table. A file the table names but
    ``genome_of_file`` lacks is an error; a self-pair is skipped.
    """
    pairs = []
    with path.open(newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        if header is None or len(header) < 5 or header[2] != "ANI":
            raise ValueError(f"{path}: not a skani edge list (skani triangle -E)")
        for record in reader:
            try:
                a, b = genome_of_file[record[0]], genome_of_file[record[1]]
            except KeyError as error:
                raise ValueError(f"{path}: {error.args[0]} is not in the genome list") from None
            if a != b:
                pairs.append(Pair(a, b, float(record[2]), float(record[3]), float(record[4])))
    return pairs


def cluster_genomes(
    genomes: Iterable[str],
    pairs: Iterable[Pair],
    *,
    min_ani: float = MIN_ANI,
    min_af: float = MIN_AF,
) -> list[Cluster]:
    """The connected components of the genomes linked at ``min_ani`` and ``min_af``,
    each with its lowest reported internal ANI and whether it chains, sorted by first genome.
    """
    parent = {genome: genome for genome in genomes}

    def find(genome: str) -> str:
        while parent[genome] != genome:
            parent[genome] = parent[parent[genome]]
            genome = parent[genome]
        return genome

    pairs = list(pairs)
    for pair in pairs:
        for genome in (pair.a, pair.b):
            if genome not in parent:
                raise ValueError(f"genome {genome} is in the ANI table but not the taxa table")
    linked = {
        frozenset((p.a, p.b)) for p in pairs if p.ani >= min_ani and max(p.af_a, p.af_b) >= min_af
    }
    for link in linked:
        a, b = sorted(link)
        parent[find(a)] = find(b)
    members: dict[str, list[str]] = {}
    for genome in parent:
        members.setdefault(find(genome), []).append(genome)
    reported = {frozenset((p.a, p.b)): p.ani for p in pairs}
    clusters = []
    for group in members.values():
        group.sort()
        inside = [
            reported[key]
            for key in (frozenset((a, b)) for i, a in enumerate(group) for b in group[i + 1 :])
            if key in reported
        ]
        n_pairs = len(group) * (len(group) - 1) // 2
        n_linked = sum(
            frozenset((a, b)) in linked for i, a in enumerate(group) for b in group[i + 1 :]
        )
        clusters.append(Cluster(tuple(group), min(inside) if inside else None, n_linked < n_pairs))
    return sorted(clusters, key=lambda c: c.genomes[0])


def name_clusters(
    clusters: Sequence[Cluster], species: Mapping[str, str], ncbi: set[str]
) -> dict[tuple[str, ...], str]:
    """The ``species_cluster`` name of each cluster, by the rule in the module doc."""
    plain = {}
    for cluster in clusters:
        named = [species[g] for g in cluster.genomes if g in ncbi]
        if named:
            plain[cluster.genomes] = common_name(named)
        else:
            plain[cluster.genomes] = UNNAMED_MARKER + common_name(
                [species[g] for g in cluster.genomes]
            )
    by_name: dict[str, list[Cluster]] = {}
    for cluster in clusters:
        by_name.setdefault(plain[cluster.genomes], []).append(cluster)
    names = {}
    for name, group in by_name.items():
        group.sort(key=lambda c: (-len(c.genomes), c.genomes[0]))
        for rank, cluster in enumerate(group, start=1):
            names[cluster.genomes] = name if rank == 1 else f"{name} #{rank}"
    return names


def common_name(names: Sequence[str]) -> str:
    """The most common name; a tie goes to the alphabetically first."""
    counts = Counter(names)
    return min(counts, key=lambda name: (-counts[name], name))


def cluster_rows(
    clusters: Sequence[Cluster], names: Mapping[tuple[str, ...], str], ncbi: set[str]
) -> list[dict[str, object]]:
    return [
        {
            "species_cluster": names[c.genomes],
            "n_genomes": len(c.genomes),
            "n_ncbi": sum(g in ncbi for g in c.genomes),
            "min_ani": "NA" if c.min_ani is None else f"{c.min_ani:.2f}",
            "chained": "true" if c.chained else "false",
            "genomes": ";".join(c.genomes),
        }
        for c in sorted(clusters, key=lambda c: names[c.genomes])
    ]


def control_overlaps(
    pairs: Iterable[Pair], control: set[str], min_ani: float = OVERLAP_ANI
) -> list[dict[str, object]]:
    """Each pair of a control genome and a panel genome at ``min_ani`` or more, by ANI."""
    rows = []
    for p in pairs:
        if (p.a in control) == (p.b in control) or p.ani < min_ani:
            continue
        c, n, af_c, af_n = (
            (p.a, p.b, p.af_a, p.af_b) if p.a in control else (p.b, p.a, p.af_b, p.af_a)
        )
        rows.append(
            {
                "control": c,
                "panel": n,
                "ani": f"{p.ani:.2f}",
                "af_control": f"{af_c:.1f}",
                "af_panel": f"{af_n:.1f}",
            }
        )
    return sorted(rows, key=lambda r: (r["control"], -float(r["ani"]), r["panel"]))
