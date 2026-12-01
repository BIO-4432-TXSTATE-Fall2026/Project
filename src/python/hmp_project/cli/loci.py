"""``loci``: merge the catalogs' repeat calls into loci and write the filter's reference.

A locus is a place a read can be assigned to and an allele length measured at. The
catalogs list repeat *calls*, which are neither unique nor independent: one tract is often
called twice, and the same locus recurs, flanks and all, in every genome of a genus. This
command turns calls into loci in two steps.

**Within a genome**, calls on one contig whose gap is smaller than ``--anchor`` become one
locus spanning their union. A read measures a tract by finding the same unique sequence on
each side of it, so each side needs ``--anchor`` bases free of called repeat.

**Across genomes**, loci with the same canonical motif and the same anchor pair are one
group and share a ``locus_id`` (``L000001``, numbered in sorted key order so a rerun
numbers them identically). The canonical motif folds rotation and reverse complement. The
anchor pair is oriented to the lexicographically smaller of ``(left, right)`` and
``(rc(right), rc(left))``, so a locus on the other strand lands in the same group.

``--anchor-mismatches H`` lets a SNP in an anchor not split a locus: two regions with the
same canonical motif are the same locus when their anchor pairs differ by at most ``H``
substitutions in each anchor, on whichever strand matches. Grouping is the transitive
closure (union-find) of that relation, over the distinct ``(motif, left, right)`` keys.
Candidates come from the pigeonhole principle: an anchor with at most ``H`` mismatches
shares an exact block with its match when cut into ``H + 1`` blocks, so only keys sharing
a left-anchor block on one motif are compared, never all pairs. A chain A~B~C joins A and
C even when they are further apart than ``H``, so each merged group's representative pair
is taken, and a member with an anchor more than ``H`` from the representative's is dropped.
The representative is the pair with the least summed Hamming distance to the group's
members (the other strand counted where closer); a tie goes to the member with the lowest
genome name. Every kept member carries it. Every member is then within ``H`` of the
representative, so two members are at most ``2H`` apart. ``tolerant_merges`` counts the
groups that merged more than one distinct pair, ``transitive_drops`` the dropped members and
``transitive_groups`` the groups they came from. ``0`` groups by identical anchors only.

Four things are dropped and counted. A locus whose anchor runs off its contig has no
anchor to read. A member too far from its group's representative is not the group's locus.
A group whose longest member is longer than ``--max-rep-length`` cannot be spanned by a
read: a 100 bp read with two 20 bp anchors spans about 60 bp. And a record whose sequence
is byte-identical to another record of its group is written once.

Outputs:

- ``--table``: one row per member, with the group's single anchor pair.
- ``--out``: each member's locus padded by ``--flank`` bases, as the gate's reference.
  A read that reaches into a locus from its flank is as wanted as one on the repeat.
- ``--stats``: what each step dropped and kept, in total and per spec.

A catalog's spec is named by its file: ``tr-catalog.kit.tsv`` is the spec ``kit``.

Every sequence written is uppercase ``ACGT`` only: a call's tract, both anchors and the
padded sequence. The reader uppercases genomes, so soft-masked lowercase passes as
uppercase. An ``X`` anywhere in the padded sequence means a masked genome, and a non-ACGT
base in the tract means the finder let one through; either stops the command, naming the
genome, contig, position and offending characters. An ``N`` or IUPAC code in an anchor or
the padding is an assembly gap near the locus, which draft genomes carry legitimately: the
locus is dropped and counted as ``gap_drops``.

Genomes are read through inTRuder's :func:`~intruder.trcore.io.read_fasta`, the reader
the catalogs were built with, so contig names here are theirs by construction. It and the
motif functions are imported when the command runs, since intruder and pyfastx live in
the catalog environment rather than the default one.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

TABLE_COLUMNS = (
    "locus_id",
    "spec",
    "genome",
    "contig",
    "start",
    "end",
    "motif",
    "motif_length",
    "rep_length",
    "purity",
    "n_calls",
    "motifs",
    "left_anchor",
    "right_anchor",
)
STATS_COLUMNS = ("metric", "spec", "value")
STATS_METRICS = (
    "calls",
    "regions",
    "edge_drops",
    "gap_drops",
    "long_groups",
    "long_members",
    "groups",
    "members",
    "tolerant_merges",
    "transitive_groups",
    "transitive_drops",
)

NON_ACGT = re.compile(r"[^ACGT]+")


def check_acgt(sequence: str, what: str, genome: str, contig: str, start: int) -> None:
    """Raise unless ``sequence`` is uppercase ACGT only. ``start`` is its 0-based
    position on ``contig``, and ``what`` names it in the error.
    """
    bad = NON_ACGT.search(sequence)
    if bad:
        found = "".join(sorted(set("".join(NON_ACGT.findall(sequence)))))
        raise ValueError(
            f"{genome}/{contig}:{start + bad.start()}: {what} has non-ACGT bases {found!r}"
        )


#: A locus's id is the first field of its FASTA header, ahead of this separator.
ID_SEPARATOR = "|"


@dataclass(frozen=True)
class Call:
    """One row of a catalog. Coordinates are 0-based half-open, as inTRuder writes them."""

    start: int
    end: int
    motif: str
    purity: str


@dataclass
class Region:
    """Calls merged into one locus in one genome, with its anchors and padded sequence."""

    spec: str
    genome: str
    contig: str
    start: int
    end: int
    motif: str
    purity: str
    n_calls: int
    motifs: str
    left_anchor: str
    right_anchor: str
    padded_start: int
    padded_end: int
    sequence: str

    @property
    def rep_length(self) -> int:
        return self.end - self.start


@dataclass
class LociStats:
    """Counts per metric and spec; ``"all"`` is the total over every spec."""

    counts: dict[tuple[str, str], int] = field(default_factory=lambda: defaultdict(int))

    def add(self, metric: str, spec: str, amount: int = 1) -> None:
        self.counts[metric, spec] += amount
        self.counts[metric, "all"] += amount

    def add_group(self, metric: str, specs: set[str]) -> None:
        """Count one group once in total, and once in each spec it has a member in."""
        for spec in specs:
            self.counts[metric, spec] += 1
        self.counts[metric, "all"] += 1

    def get(self, metric: str, spec: str = "all") -> int:
        return self.counts.get((metric, spec), 0)

    def specs(self) -> list[str]:
        return sorted({spec for _, spec in self.counts if spec != "all"})


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "loci", help="merge catalog calls into loci and write the filter's reference FASTA"
    )
    parser.add_argument(
        "catalogs", type=Path, nargs="+", metavar="CATALOG", help="TR catalog TSVs, one per spec"
    )
    parser.add_argument(
        "--genomes",
        type=Path,
        required=True,
        metavar="TSV",
        help="genome name and FASTA path per line, named as the catalogs name them",
    )
    parser.add_argument("--flank", type=int, default=50, help="bases kept either side in --out")
    parser.add_argument(
        "--anchor",
        type=int,
        default=20,
        help="anchor length; calls closer than this merge into one locus",
    )
    parser.add_argument(
        "--anchor-mismatches",
        type=int,
        default=0,
        metavar="H",
        help="regions are one locus when each anchor differs by at most H substitutions",
    )
    parser.add_argument(
        "--max-rep-length",
        type=int,
        default=60,
        help="drop groups whose longest member is longer than this",
    )
    parser.add_argument("--table", type=Path, default=Path("tr-loci.tsv"))
    parser.add_argument("--stats", type=Path, default=Path("tr-loci-stats.tsv"))
    parser.add_argument("--out", type=Path, default=Path("tr-loci.fa"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    for option in ("flank", "anchor", "anchor_mismatches", "max_rep_length"):
        if getattr(args, option) < 0:
            raise SystemExit(f"--{option.replace('_', '-')} must not be negative")
    try:
        stats = build_loci(
            args.catalogs,
            read_genomes(args.genomes),
            table=args.table,
            stats_path=args.stats,
            out=args.out,
            flank=args.flank,
            anchor=args.anchor,
            max_rep_length=args.max_rep_length,
            anchor_mismatches=args.anchor_mismatches,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(
        f"{stats.get('calls')} calls -> {stats.get('regions')} regions -> "
        f"{stats.get('groups')} groups, {stats.get('members')} members "
        f"(dropped {stats.get('edge_drops')} at a contig edge, "
        f"{stats.get('gap_drops')} at an assembly gap, "
        f"{stats.get('long_groups')} groups too long) -> {args.table}, {args.out}"
    )


def read_genomes(path: Path) -> dict[str, Path]:
    genomes: dict[str, Path] = {}
    for line in path.read_text().splitlines():
        if line.strip():
            name, fasta = line.split("\t")
            if name in genomes:
                raise ValueError(f"{path}: genome {name} is listed twice")
            genomes[name] = Path(fasta)
    return genomes


def spec_name(catalog: Path) -> str:
    """``tr-catalog.kit.tsv`` is ``kit``; a file not named that way is named by its stem."""
    return catalog.name.removesuffix(".tsv").removeprefix("tr-catalog.")


def read_catalog(path: Path) -> dict[tuple[str, str], list[Call]]:
    """The catalog's calls, grouped by ``(genome, contig)`` and sorted by position."""
    calls: dict[tuple[str, str], list[Call]] = defaultdict(list)
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            call = Call(int(row["start"]), int(row["end"]), row["motif"], row["purity"])
            calls[row["genome"], row["contig"]].append(call)
    for group in calls.values():
        group.sort(key=lambda call: (call.start, call.end))
    return calls


def merge_calls(calls: list[Call], anchor: int) -> list[list[Call]]:
    """Split position-sorted ``calls`` into runs whose consecutive gap is below ``anchor``.
    Overlapping calls have a negative gap, so they always merge.
    """
    runs: list[list[Call]] = []
    run_end = 0
    for call in calls:
        if runs and call.start - run_end < anchor:
            runs[-1].append(call)
            run_end = max(run_end, call.end)
        else:
            runs.append([call])
            run_end = call.end
    return runs


def oriented_anchors(left: str, right: str) -> tuple[str, str]:
    """The anchor pair as read from whichever strand sorts first, so one locus seen on
    either strand has one pair.
    """
    from intruder.trcore.motifs import reverse_complement

    return min((left, right), (reverse_complement(right), reverse_complement(left)))


def hamming_within(a: str, b: str, limit: int) -> bool:
    """Whether equal-length ``a`` and ``b`` differ at no more than ``limit`` positions."""
    if len(a) != len(b):
        return False
    mismatches = 0
    for x, y in zip(a, b, strict=True):
        if x != y:
            mismatches += 1
            if mismatches > limit:
                return False
    return True


def blocks(sequence: str, parts: int) -> list[str]:
    """``sequence`` cut into ``parts`` contiguous blocks of near-equal length."""
    n = len(sequence)
    return [sequence[n * i // parts : n * (i + 1) // parts] for i in range(parts)]


def anchor_distances(pairs: list[tuple[str, str]], target: tuple[str, str]):
    """Each pair's per-anchor Hamming distances ``(left, right)`` to ``target``, as arrays.

    A pair is read on whichever strand is closer to ``target``, by the sum of its two
    distances, since a group joins pairs on either strand.
    """
    import numpy as np
    from intruder.trcore.motifs import reverse_complement

    def codes(texts: list[str]):
        return np.frombuffer("".join(texts).encode("ascii"), dtype=np.uint8).reshape(len(texts), -1)

    left, right = codes([p[0] for p in pairs]), codes([p[1] for p in pairs])
    flipped_left = codes([reverse_complement(p[1]) for p in pairs])
    flipped_right = codes([reverse_complement(p[0]) for p in pairs])
    target_left, target_right = codes([target[0]]), codes([target[1]])
    straight = ((left != target_left).sum(1), (right != target_right).sum(1))
    flipped = ((flipped_left != target_left).sum(1), (flipped_right != target_right).sum(1))
    use_straight = straight[0] + straight[1] <= flipped[0] + flipped[1]
    return np.where(use_straight, straight[0], flipped[0]), np.where(
        use_straight, straight[1], flipped[1]
    )


def representative_anchors(
    members: list[Region], mismatches: int
) -> tuple[tuple[str, str], list[Region], list[Region]]:
    """The group's representative anchor pair, the members within ``mismatches`` of it, and
    the members that are not.

    The representative is the pair of the member whose anchors have the least summed
    Hamming distance to every member's, with the other strand counted where closer; a tie
    goes to the pair of the member with the lowest genome name, then to the smaller pair.
    Union-find joins pairs through chains, so two members can be several mismatches
    apart; a member whose left or right anchor is more than ``mismatches`` from the
    representative's is returned as dropped.
    """
    counts: dict[tuple[str, str], int] = defaultdict(int)
    genome: dict[tuple[str, str], str] = {}
    for m in members:
        pair = m.left_anchor, m.right_anchor
        counts[pair] += 1
        genome[pair] = min(m.genome, genome.get(pair, m.genome))
    pairs = sorted(counts)
    if len(pairs) == 1:
        return pairs[0], members, []
    weights = [counts[pair] for pair in pairs]
    cost = []
    for pair in pairs:
        left, right = anchor_distances(pairs, pair)
        cost.append(int(((left + right) * weights).sum()))
    best = min(range(len(pairs)), key=lambda i: (cost[i], genome[pairs[i]], pairs[i]))
    left, right = anchor_distances(pairs, pairs[best])
    within = {
        pair: bool(a <= mismatches and b <= mismatches)
        for pair, a, b in zip(pairs, left, right, strict=True)
    }
    kept = [m for m in members if within[m.left_anchor, m.right_anchor]]
    dropped = [m for m in members if not within[m.left_anchor, m.right_anchor]]
    return pairs[best], kept, dropped


def group_regions(regions: list[Region], mismatches: int) -> list[list[Region]]:
    """Group ``regions`` into loci, in sorted order of each group's smallest key.

    Regions with the same motif and oriented anchor pair are always one group. With
    ``mismatches`` above zero, distinct pairs on one motif also join when each anchor
    differs by at most that many substitutions, on either strand, and groups are the
    transitive closure of that. The work is over distinct keys, and candidates share an
    exact left-anchor block, so it is near-linear in the keys rather than quadratic.
    """
    from intruder.trcore.motifs import reverse_complement

    by_key: dict[tuple[str, str, str], list[Region]] = defaultdict(list)
    for region in regions:
        by_key[region.motif, region.left_anchor, region.right_anchor].append(region)
    keys = sorted(by_key)
    parent = list(range(len(keys)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if mismatches > 0:
        parts = mismatches + 1
        # Each key is indexed under both strands' pair, by left-anchor block.
        index: dict[tuple[str, int, str], list[tuple[int, str, str]]] = defaultdict(list)
        for i, (motif, left, right) in enumerate(keys):
            for pair in {(left, right), (reverse_complement(right), reverse_complement(left))}:
                for b, block in enumerate(blocks(pair[0], parts)):
                    index[motif, b, block].append((i, *pair))
        for i, (motif, left, right) in enumerate(keys):
            for b, block in enumerate(blocks(left, parts)):
                for j, other_left, other_right in index[motif, b, block]:
                    if (
                        j > i
                        and find(i) != find(j)
                        and hamming_within(left, other_left, mismatches)
                        and hamming_within(right, other_right, mismatches)
                    ):
                        parent[max(find(i), find(j))] = min(find(i), find(j))

    components: dict[int, list[Region]] = defaultdict(list)
    for i, key in enumerate(keys):
        components[find(i)].extend(by_key[key])
    return [components[root] for root in sorted(components)]


def build_loci(
    catalogs: list[Path],
    genomes: dict[str, Path],
    *,
    table: Path,
    stats_path: Path,
    out: Path,
    flank: int,
    anchor: int,
    max_rep_length: int,
    anchor_mismatches: int = 0,
) -> LociStats:
    """Merge ``catalogs`` into loci, and write their table, statistics and padded FASTA.

    Fails rather than writing a partial reference when a call names a genome or contig
    that ``genomes`` cannot supply, or when two catalogs name the same genome: a gate
    missing loci passes a sample's reads short without saying so.
    """
    from intruder.trcore.io import read_fasta
    from intruder.trcore.motifs import MotifEquivalence, canonical_motif

    equivalence = MotifEquivalence(circular=True, reverse_complement=True)

    def canonical(motif: str) -> str:
        return canonical_motif(motif, equivalence)

    by_spec: dict[str, dict[tuple[str, str], list[Call]]] = {}
    owner: dict[str, str] = {}
    for catalog in catalogs:
        spec = spec_name(catalog)
        if spec in by_spec:
            raise ValueError(f"two catalogs are named for spec {spec}")
        by_spec[spec] = read_catalog(catalog)
        for genome in {genome for genome, _ in by_spec[spec]}:
            if genome in owner:
                raise ValueError(f"genome {genome} is in both {owner[genome]} and {spec}")
            owner[genome] = spec
    missing = sorted(owner.keys() - genomes.keys())
    if missing:
        raise ValueError(f"no FASTA for genomes {missing}")

    stats = LociStats()
    regions: list[Region] = []
    for genome in sorted(owner):
        spec = owner[genome]
        pending = {key: calls for key, calls in by_spec[spec].items() if key[0] == genome}
        for record in read_fasta(genomes[genome]):
            length = len(record.sequence)
            for calls in merge_calls(pending.pop((genome, record.name), []), anchor):
                stats.add("calls", spec, len(calls))
                stats.add("regions", spec)
                start = min(call.start for call in calls)
                end = max(call.end for call in calls)
                if start - anchor < 0 or end + anchor > length:
                    stats.add("edge_drops", spec)
                    continue
                padded = max(0, start - flank), min(length, end + flank)
                check_acgt(record.sequence[start:end], "tract", genome, record.name, start)
                lo, hi = min(padded[0], start - anchor), max(padded[1], end + anchor)
                window = record.sequence[lo:hi]
                if "X" in window:
                    check_acgt(
                        window, "anchors or padding (masked genome)", genome, record.name, lo
                    )
                if NON_ACGT.search(window):
                    stats.add("gap_drops", spec)
                    continue
                longest = max(calls, key=lambda call: call.end - call.start)
                left, right = oriented_anchors(
                    record.sequence[start - anchor : start], record.sequence[end : end + anchor]
                )
                regions.append(
                    Region(
                        spec=spec,
                        genome=genome,
                        contig=record.name,
                        start=start,
                        end=end,
                        motif=canonical(longest.motif),
                        purity=longest.purity,
                        n_calls=len(calls),
                        motifs=",".join(sorted({canonical(call.motif) for call in calls})),
                        left_anchor=left,
                        right_anchor=right,
                        padded_start=padded[0],
                        padded_end=padded[1],
                        sequence=record.sequence[padded[0] : padded[1]],
                    )
                )
        if pending:
            unmatched = sorted(f"{genome}/{contig}" for _, contig in pending)
            raise ValueError(f"contigs not in their genome's FASTA: {unmatched}")

    groups = group_regions(regions, anchor_mismatches)

    kept: list[list[Region]] = []
    for members in groups:
        (left, right), members, dropped = representative_anchors(members, anchor_mismatches)
        if dropped:
            stats.add_group("transitive_groups", {m.spec for m in dropped})
            for m in dropped:
                stats.add("transitive_drops", m.spec)
        if len({(m.left_anchor, m.right_anchor) for m in members}) > 1:
            stats.add_group("tolerant_merges", {m.spec for m in members})
        for m in members:
            m.left_anchor, m.right_anchor = left, right
        too_long = max(m.rep_length for m in members) > max_rep_length
        stats.add_group("long_groups" if too_long else "groups", {m.spec for m in members})
        for m in members:
            stats.add("long_members" if too_long else "members", m.spec)
        if not too_long:
            kept.append(sorted(members, key=lambda m: (m.spec, m.genome, m.contig, m.start)))

    write_outputs(kept, stats, table=table, stats_path=stats_path, out=out)
    return stats


def locus_id(number: int) -> str:
    return f"L{number:06d}"


def _write_atomically(path: Path, write) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(f".{path.name}.part")
    with partial.open("w", newline="") as f:
        write(f)
    partial.replace(path)


def write_outputs(
    groups: list[list[Region]], stats: LociStats, *, table: Path, stats_path: Path, out: Path
) -> None:
    def write_table(f) -> None:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(TABLE_COLUMNS)
        for number, members in enumerate(groups, start=1):
            for m in members:
                writer.writerow(
                    (
                        locus_id(number),
                        m.spec,
                        m.genome,
                        m.contig,
                        m.start,
                        m.end,
                        m.motif,
                        len(m.motif),
                        m.rep_length,
                        m.purity,
                        m.n_calls,
                        m.motifs,
                        m.left_anchor,
                        m.right_anchor,
                    )
                )

    def write_fasta(f) -> None:
        for number, members in enumerate(groups, start=1):
            seen: set[str] = set()
            for m in members:
                if m.sequence in seen:
                    continue
                seen.add(m.sequence)
                name = f"{locus_id(number)}{ID_SEPARATOR}{m.genome}{ID_SEPARATOR}{m.contig}"
                f.write(f">{name}:{m.padded_start}-{m.padded_end}\n{m.sequence}\n")

    def write_stats(f) -> None:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(STATS_COLUMNS)
        for spec in ("all", *stats.specs()):
            for metric in STATS_METRICS:
                writer.writerow((metric, spec, stats.get(metric, spec)))

    _write_atomically(table, write_table)
    _write_atomically(stats_path, write_stats)
    _write_atomically(out, write_fasta)
