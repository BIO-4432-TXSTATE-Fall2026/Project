"""``genotype``: read each locus's allele out of a genome from its two anchors, not from the
finder's calls.

The finder reports a tract only at three or more copies, so a genome whose allele has
contracted below that reads as having no locus, and a genome with two copies of a locus
looks polymorphic. This asks the genome directly: for every locus of ``tr-loci.tsv`` and
every genome, where do the locus's left and right anchors sit, and how far apart?

**Anchors.** A locus has one anchor pair, the left and right anchor ``loci`` wrote for its
group (every row of a locus carries the same pair). A genome has the locus where the left
anchor is followed by the right anchor on one strand, each within ``--mismatches``
substitutions (Hamming, default 2: the tolerance ``loci --anchor-mismatches`` groups by) and
separated by a gap of 0 to ``--max-gap`` bases. On the other strand the pair reads
``rc(right)`` then ``rc(left)``, and the same rule applies. The gap is the length of what
lies between the anchors: the tract and the flank ``loci`` left inside it. ``--max-gap``
defaults to 60 plus the locus's ``motif_length``, so an allele a read can span is found.
Both anchors must be ACGT in the genome: a window with an ``N`` or other code matches
nothing.

**Calls.** One per (genome, locus):

- ``single:<gap>``: exactly one anchor pair, ``<gap>`` bases apart.
- ``multi``: more than one distinct pair (a second copy, or a repeated anchor).
- ``edge``: no pair, but an anchor was found so near a contig end that its partner could
  lie past it, within ``--max-gap`` plus the anchor length. The locus is missing from this
  assembly's view, not absent from the genome.
- ``absent``: none of the above.

**Output.** ``--out`` (default ``genotypes.tsv``) has columns ``genome, locus_id, call,
gaps`` and one row per locus that is *not* ``absent``; ``gaps`` is every pair's gap,
``,``-joined, which for ``multi`` lists each copy. ``--summary`` (default
``genotype-genomes.tsv``) has one row per genome searched, ``genome, loci, single, multi,
edge, absent``. A locus not listed for a genome in ``--out`` is ``absent`` there, so
``absent`` is recoverable from the genome list and the locus table.

**Specificity.** With ``--taxa`` and ``--species-column`` (the column of the taxa table
that names each genome's species or ANI cluster), a locus's species are those of its member
genomes, and each genome is searched only for loci of other species. ``--out`` then lists
the foreign genomes a locus has any anchor pair in (``single`` or ``multi``; ``edge`` is
not reported) and ``--summary`` counts them per genome. A locus with a hit in a foreign
genome is not specific to its species.

**Exactness and cost.** The search is exact: every placement within the tolerance is
found. An anchor cut into ``h + 2`` blocks has at least two exact blocks under ``h``
substitutions, so a placement shares at least one two-block seed with the anchor. Each
genome's 2-bit packed windows are sorted by each seed, the anchors' seeds are looked up in
them, and every candidate is checked in full by XOR and popcount. The cost is the sort of
the genome's windows, about 1 to 1.5 s per Mbp for any number of loci, and about 110 bytes
of memory per base: a genome is held whole, so size the task for its largest. Anchors of 2
to 24 bases are supported.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from hmp_project.cli.loci import read_genomes

OUT_COLUMNS = ("genome", "locus_id", "call", "gaps")
SUMMARY_COLUMNS = ("genome", "loci", "single", "multi", "edge", "absent")
#: ``--max-gap`` when not given is this plus the locus's ``motif_length``.
DEFAULT_GAP = 60
MAX_ANCHOR = 24
#: Anchor slots per locus, in order: left, right, rc(right), rc(left). A pair is a slot
#: followed by the next one on the same strand: (0, 1) forward, (2, 3) reverse.
KINDS = 4
#: Slots looked up per batch, which bounds the candidate arrays.
BATCH = 65536
#: Seeds are at most this many bases; a window's number sits in the bits beneath its seed.
MAX_SEED = 16
WINDOW_BITS = 31
WINDOW_MASK = (1 << WINDOW_BITS) - 1
GAP_SEPARATOR = MAX_ANCHOR

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


@dataclass(frozen=True)
class Locus:
    """A locus's anchor pair and the longest gap its partner may sit at."""

    locus_id: str
    left: str
    right: str
    max_gap: int
    species: frozenset[str] = frozenset()


@dataclass(frozen=True)
class Call:
    """What a genome holds at a locus: ``absent``, ``single``, ``multi`` or ``edge``,
    and the gap of every anchor pair.
    """

    state: str
    gaps: tuple[int, ...] = ()

    def __str__(self) -> str:
        return f"single:{self.gaps[0]}" if self.state == "single" else self.state


ABSENT = Call("absent")


def _tables():
    import numpy as np

    code = np.full(256, 4, dtype=np.uint8)
    for i, base in enumerate("ACGT"):
        code[ord(base)] = i
        code[ord(base.lower())] = i
    return np, code


def pack(sequence: str) -> int:
    """The 2-bit packing of an ACGT string, first base in the high bits."""
    value = 0
    for base in sequence:
        value = value << 2 | "ACGT".index(base)
    return value


def seed_blocks(length: int, mismatches: int) -> list[tuple[tuple[int, int], ...]]:
    """The seeds an anchor of ``length`` is looked up by, each a tuple of ``(offset, width)``
    pieces of the anchor.

    ``mismatches + 2`` blocks cut the anchor; substitutions touch at most ``mismatches``
    of them, so at least two blocks are exact, and every pair of blocks is a seed. A
    placement within the tolerance therefore agrees with the anchor exactly on at least
    one seed. With no mismatches allowed the seed is the anchor's first half.
    """
    if mismatches == 0:
        return [((0, length // 2),)]
    parts = mismatches + 2
    cuts = [length * i // parts for i in range(parts + 1)]
    blocks = [(cuts[i], cuts[i + 1] - cuts[i]) for i in range(parts)]
    return [(a, b) for a, b in combinations(blocks, 2)]


def seed_values(packed, length: int, seed: tuple[tuple[int, int], ...]):
    """Each packed ``length``-mer's seed: its ``seed`` pieces joined into one integer."""
    value = 0
    for offset, width in seed:
        piece = (packed >> (2 * (length - offset - width))) & ((1 << (2 * width)) - 1)
        value = value << (2 * width) | piece
    return value


class AnchorIndex:
    """The loci's anchors, packed, with the seed of every one.

    Slot ``4 * i + k`` is locus ``i``'s anchor of kind ``k``: left, right, rc(right),
    rc(left), each read along the genome's forward strand.
    """

    def __init__(self, loci: list[Locus], mismatches: int) -> None:
        np, _ = _tables()
        if not loci:
            raise ValueError("no loci to genotype")
        lengths = {len(s) for locus in loci for s in (locus.left, locus.right)}
        if len(lengths) != 1:
            raise ValueError(f"anchors have different lengths {sorted(lengths)}")
        (self.length,) = lengths
        if not 2 <= self.length <= MAX_ANCHOR:
            raise ValueError(f"anchor length {self.length} is outside 2 to {MAX_ANCHOR}")
        if mismatches < 0:
            raise ValueError("mismatches must not be negative")
        self.loci = loci
        self.mismatches = mismatches
        self.seeds = seed_blocks(self.length, mismatches)
        if any(sum(w for _, w in seed) > MAX_SEED for seed in self.seeds):
            raise ValueError(f"an anchor of {self.length} with {mismatches} mismatches is too long")
        slots: list[int] = []
        for locus in loci:
            for name, anchor in (("left", locus.left), ("right", locus.right)):
                if set(anchor) - set("ACGT"):
                    raise ValueError(f"locus {locus.locus_id}: {name} anchor is not ACGT")
            slots += [
                pack(locus.left),
                pack(locus.right),
                pack(reverse_complement(locus.right)),
                pack(reverse_complement(locus.left)),
            ]
        self.values = np.array(slots, dtype=np.int64)
        self.max_gap = np.array([locus.max_gap for locus in loci], dtype=np.int64)


def window_codes(contigs: list[tuple[str, str]], length: int):
    """One array holding every contig, separated by ``length`` invalid bases, with each
    contig's ``[start, end)`` in it.
    """
    np, code = _tables()
    pieces = []
    bounds = []
    offset = 0
    gap = np.full(length, 4, dtype=np.uint8)
    for _, sequence in contigs:
        pieces.append(np.frombuffer(sequence.encode("ascii"), dtype=np.uint8))
        bounds.append((offset, offset + len(sequence)))
        pieces.append(gap)
        offset += len(sequence) + length
    return code[np.concatenate(pieces)] if pieces else code[:0], bounds


def hits(index: AnchorIndex, codes) -> tuple:
    """Every ``(slot, position)`` where an anchor sits within the tolerance in ``codes``.

    ``position`` is the window's start. A window with a non-ACGT base is skipped.
    """
    np, _ = _tables()
    length = index.length
    count = len(codes) - length + 1
    if count <= 0:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    if count > WINDOW_MASK:
        raise ValueError(f"a genome of {count} bases is too large")
    invalid = np.concatenate(([0], np.cumsum(codes > 3, dtype=np.int64)))
    valid = (invalid[length:] - invalid[:-length]) == 0
    bases = np.minimum(codes, 3).astype(np.int64)
    packed = np.zeros(count, dtype=np.int64)
    for j in range(length):
        packed <<= 2
        packed |= bases[j : j + count]
    starts = np.flatnonzero(valid)
    windows = packed[starts]
    found_slots: list = []
    found_positions: list = []
    for seed in index.seeds:
        # Sorting each window's seed with its number packed beneath it is several times
        # faster than an argsort, and leaves the windows grouped by seed.
        keyed = np.sort(seed_values(windows, length, seed) << WINDOW_BITS | np.arange(len(windows)))
        wanted = seed_values(index.values, length, seed) << WINDOW_BITS
        low = np.searchsorted(keyed, wanted, side="left")
        size = np.searchsorted(keyed, wanted + (1 << WINDOW_BITS), side="left") - low
        for begin in range(0, len(wanted), BATCH):
            lo, sz = low[begin : begin + BATCH], size[begin : begin + BATCH]
            total = int(sz.sum())
            if not total:
                continue
            slot = np.repeat(np.arange(begin, begin + len(lo)), sz)
            run = np.cumsum(sz) - sz
            where = np.repeat(lo - run, sz) + np.arange(total)
            position = starts[keyed[where] & WINDOW_MASK]
            difference = packed[position] ^ index.values[slot]
            changed = (difference | (difference >> 1)) & 0x5555555555555555
            keep = np.bitwise_count(changed) <= index.mismatches
            found_slots.append(slot[keep])
            found_positions.append(position[keep])
    if not found_slots:
        return np.empty(0, np.int64), np.empty(0, np.int64)
    slot = np.concatenate(found_slots)
    position = np.concatenate(found_positions)
    unique = np.unique(slot * (len(codes) + 1) + position)
    return unique // (len(codes) + 1), unique % (len(codes) + 1)


def genotype_contigs(index: AnchorIndex, contigs: list[tuple[str, str]]) -> dict[int, Call]:
    """The call at every locus of ``index`` that is not absent, for one genome's contigs."""
    np, _ = _tables()
    length = index.length
    codes, bounds = window_codes(contigs, GAP_SEPARATOR)
    start_of = np.array([b[0] for b in bounds], dtype=np.int64)
    end_of = np.array([b[1] for b in bounds], dtype=np.int64)
    slot, position = hits(index, codes)
    locus = slot // KINDS
    kind = slot % KINDS
    contig = np.searchsorted(start_of, position, side="right") - 1
    stride = len(codes) + 1

    gaps: dict[int, list[int]] = defaultdict(list)
    for first_kind in (0, 2):
        a = kind == first_kind
        b = kind == first_kind + 1
        second_key = locus[b] * stride + position[b]
        order = np.argsort(second_key)
        second_key = second_key[order]
        second_contig = contig[b][order]
        low = locus[a] * stride + position[a] + length
        high = np.minimum(low + index.max_gap[locus[a]], locus[a] * stride + stride - 1)
        begin = np.searchsorted(second_key, low, side="left")
        end = np.searchsorted(second_key, high, side="right")
        size = end - begin
        total = int(size.sum())
        if not total:
            continue
        run = np.cumsum(size) - size
        pick = np.repeat(begin - run, size) + np.arange(total)
        owner = np.repeat(np.arange(len(low)), size)
        same = second_contig[pick] == contig[a][owner]
        gap = second_key[pick] - low[owner]
        for who, g in zip(locus[a][owner][same].tolist(), gap[same].tolist(), strict=True):
            gaps[who].append(g)

    edge: set[int] = set()
    room = index.max_gap[locus] + length
    after = kind % 2 == 0
    cut = np.where(
        after, end_of[contig] - (position + length) < room, position - start_of[contig] < room
    )
    edge.update(locus[cut].tolist())

    calls: dict[int, Call] = {}
    for who in sorted(edge | gaps.keys()):
        found = tuple(sorted(gaps.get(who, ())))
        if len(found) == 1:
            calls[who] = Call("single", found)
        elif found:
            calls[who] = Call("multi", found)
        else:
            calls[who] = Call("edge")
    return calls


def read_loci(
    table: Path, *, max_gap: int | None, species: dict[str, str] | None = None
) -> list[Locus]:
    """The loci of a ``tr-loci.tsv`` (or ``tr-panel.tsv``), in file order of first row.

    Every row of a locus must carry the same anchor pair, as ``loci`` writes. ``max_gap``
    of ``None`` gives each locus 60 plus its ``motif_length``. With ``species``, a map of
    genome to species, a locus records the species of its member genomes.
    """
    pairs: dict[str, tuple[str, str, int]] = {}
    members: dict[str, set[str]] = defaultdict(set)
    with table.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            locus_id = row["locus_id"]
            pair = (row["left_anchor"], row["right_anchor"], int(row["motif_length"]))
            if pairs.setdefault(locus_id, pair) != pair:
                raise ValueError(f"{table}: locus {locus_id} has more than one anchor pair")
            if species is not None:
                if row["genome"] not in species:
                    raise ValueError(f"{table}: genome {row['genome']} has no species")
                members[locus_id].add(species[row["genome"]])
    return [
        Locus(
            locus_id,
            left,
            right,
            max_gap if max_gap is not None else DEFAULT_GAP + motif_length,
            frozenset(members[locus_id]),
        )
        for locus_id, (left, right, motif_length) in pairs.items()
    ]


def read_species(taxa: Path, column: str) -> dict[str, str]:
    """Each genome's value of ``column`` in the taxa table."""
    species: dict[str, str] = {}
    with taxa.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames is None or column not in reader.fieldnames:
            raise ValueError(f"{taxa}: no column {column!r}")
        for row in reader:
            if not row[column]:
                raise ValueError(f"{taxa}: genome {row['genome']} has an empty {column}")
            species[row["genome"]] = row[column]
    return species


def genotype_genomes(
    loci: list[Locus],
    genomes: dict[str, Path | list[tuple[str, str]]],
    *,
    mismatches: int,
    foreign_of: dict[str, str] | None = None,
) -> Iterator[tuple[str, int, dict[int, Call]]]:
    """For each genome, in name order, ``(name, loci searched, non-absent calls by locus
    index)``. With ``foreign_of`` (genome to species), a locus is searched in a genome only
    if the genome's species is not one of the locus's, and only ``single`` and ``multi``
    calls are kept.
    """
    index = AnchorIndex(loci, mismatches)
    for name in sorted(genomes):
        contigs = genomes[name]
        if isinstance(contigs, Path):
            contigs = read_contigs(contigs)
        calls = genotype_contigs(index, contigs)
        searched = len(loci)
        if foreign_of is not None:
            home = foreign_of[name]
            own = {i for i, locus in enumerate(loci) if home in locus.species}
            searched -= len(own)
            calls = {
                i: call
                for i, call in calls.items()
                if i not in own and call.state in ("single", "multi")
            }
        yield name, searched, calls


def read_contigs(path: Path) -> list[tuple[str, str]]:
    """A genome's ``(name, sequence)`` per contig, through inTRuder's reader."""
    from intruder.trcore.io import read_fasta

    return [(record.name, record.sequence) for record in read_fasta(path)]


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "genotype", help="read each locus's allele out of each genome from its two anchors"
    )
    parser.add_argument(
        "loci",
        type=Path,
        metavar="TABLE",
        help="tr-loci.tsv or tr-panel.tsv, one anchor pair per locus",
    )
    parser.add_argument(
        "--genomes",
        type=Path,
        required=True,
        metavar="TSV",
        help="genome name and FASTA path per line, named as the table's genome column names them",
    )
    parser.add_argument(
        "--mismatches", type=int, default=2, metavar="H", help="substitutions allowed per anchor"
    )
    parser.add_argument(
        "--max-gap",
        type=int,
        default=None,
        help=f"longest gap between the anchors (default {DEFAULT_GAP} + the locus's motif_length)",
    )
    parser.add_argument(
        "--taxa", type=Path, help="genome-taxa.tsv: report only hits in genomes of other species"
    )
    parser.add_argument(
        "--species-column",
        default="species_cluster",
        help="the --taxa column that names a genome's species",
    )
    parser.add_argument("--out", type=Path, default=Path("genotypes.tsv"))
    parser.add_argument("--summary", type=Path, default=Path("genotype-genomes.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    for option in ("mismatches", "max_gap"):
        value = getattr(args, option)
        if value is not None and value < 0:
            raise SystemExit(f"--{option.replace('_', '-')} must not be negative")
    try:
        species = read_species(args.taxa, args.species_column) if args.taxa else None
        loci = read_loci(args.loci, max_gap=args.max_gap, species=species)
        genomes = read_genomes(args.genomes)
        if species is not None:
            unknown = sorted(genomes.keys() - species.keys())
            if unknown:
                raise ValueError(f"genomes with no species in {args.taxa}: {unknown}")
        write_genotypes(
            loci,
            genomes,
            mismatches=args.mismatches,
            foreign_of=species,
            out=args.out,
            summary=args.summary,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None


def write_genotypes(
    loci: list[Locus],
    genomes: dict[str, Path],
    *,
    mismatches: int,
    foreign_of: dict[str, str] | None,
    out: Path,
    summary: Path,
) -> None:
    """Write the calls and the per-genome counts, each through a partial file."""
    out.parent.mkdir(parents=True, exist_ok=True)
    summary.parent.mkdir(parents=True, exist_ok=True)
    partials = out.with_name(f".{out.name}.part"), summary.with_name(f".{summary.name}.part")
    with partials[0].open("w", newline="") as f, partials[1].open("w", newline="") as g:
        calls_out = csv.writer(f, delimiter="\t", lineterminator="\n")
        counts_out = csv.writer(g, delimiter="\t", lineterminator="\n")
        calls_out.writerow(OUT_COLUMNS)
        counts_out.writerow(SUMMARY_COLUMNS)
        for name, searched, calls in genotype_genomes(
            loci, genomes, mismatches=mismatches, foreign_of=foreign_of
        ):
            tally = {"single": 0, "multi": 0, "edge": 0}
            for i, call in calls.items():
                tally[call.state] += 1
                calls_out.writerow((name, loci[i].locus_id, call, ",".join(map(str, call.gaps))))
            counts_out.writerow((name, searched, *tally.values(), searched - sum(tally.values())))
    partials[0].replace(out)
    partials[1].replace(summary)
