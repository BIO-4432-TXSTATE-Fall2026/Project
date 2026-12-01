"""``alleles``: call each panel locus's repeat length from the reads the gate kept.

Reads ``<sample>.loci.fastq.gz`` from ``filter`` and ``tr-panel.tsv``, which holds each
locus's two anchors: the ``--anchor`` bases immediately left and right of the repeat. A
group of genomes shares one anchor pair, so a locus id is a locus across genomes. The
loci that ``filter`` lists in a read's header are not used; only the read name is, for the
mate stem.

Every read is first cut to its first ``--max-read-length`` bases, so every sample and
every simulated arm is called on reads of one length.

The candidate loci of a read are the loci any of whose anchors the read or its reverse
complement shows, found by one seed index over every panel anchor (see ``AnchorIndex``).
For each candidate locus the left anchor is searched and then the right anchor downstream
of it, each within ``--mismatches`` substitutions (Hamming; no gaps, so an indel in an
anchor is a miss):

- **Spanning**: both anchors found. The allele is the gap between them,
  ``right_start - left_end`` bases, the repeat's length as the panel measures it.
- **Flanking**: one anchor found. The read is counted, and gives no length.

A read that matches several loci goes to the one with the fewest mismatches, spanning
before flanking; a tie at the best is **ambiguous** and counts nowhere else. A read that
shows no anchor of any locus is **unassigned**.

Mates are one fragment. Reads are grouped by name stem (``/1``, ``/2`` and a trailing
Illumina ``1:``-style comment removed) per locus, so a fragment is counted once. When
both mates span with different lengths the fewer-mismatch call is kept, a tie going to the
first mate, and the fragment is counted as discordant. Each mate is assigned to a locus on
its own, so a pair whose mates fall at different loci counts once at each.

Outputs, no stutter correction: raw length counts for the entropy stage.

- ``<sample>.alleles.tsv``: ``sample, locus_id, allele_bp, reads`` -- fragments per
  allele length, spanning only.
- ``<sample>.allele-stats.tsv``: ``sample, reads_in, spanning, flanking, ambiguous,
  unassigned, pairs_collapsed, pairs_discordant``. The first five count reads; the last
  two count fragments with more than one read and the ones whose mates disagree.
- ``<sample>.fragments.tsv.gz``, with ``--fragments``: ``fragment, locus_id, allele_bp``,
  one row per spanning fragment and locus, the fragment being the read-name stem. It is
  what ``spike-mix`` subsamples, so that each host gets its own draw of a genome's reads.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import IO

from hmp_project.cli.loci import hamming_within

ALLELE_COLUMNS = ("sample", "locus_id", "allele_bp", "reads")
FRAGMENT_COLUMNS = ("fragment", "locus_id", "allele_bp")
STATS_COLUMNS = (
    "sample",
    "reads_in",
    "spanning",
    "flanking",
    "ambiguous",
    "unassigned",
    "pairs_collapsed",
    "pairs_discordant",
)
COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
MATE_SUFFIX = re.compile(r"/[12]$")
DEFAULT_MAX_READ_LENGTH = 100


@dataclass(frozen=True)
class Call:
    """What one read shows of one locus: ``allele`` is ``None`` for a flanking read."""

    locus: str
    allele: int | None
    mismatches: int

    @property
    def key(self) -> tuple[int, int]:
        """Best first: spanning before flanking, then fewer mismatches."""
        return (self.allele is None, self.mismatches)


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "alleles", help="call repeat lengths per panel locus from the gated reads' anchors"
    )
    parser.add_argument("reads", type=Path, metavar="LOCI_FASTQ", help="from `filter`")
    parser.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    parser.add_argument("--sample", help="default: the reads' file name before the first dot")
    parser.add_argument(
        "--anchor",
        type=int,
        help="anchor bases to match, next to the repeat; default: the panel's whole anchor",
    )
    parser.add_argument("--mismatches", type=int, default=1, help="Hamming distance per anchor")
    parser.add_argument(
        "--max-read-length",
        type=positive_int,
        default=DEFAULT_MAX_READ_LENGTH,
        help="cut every read, each mate, to its first this many bases before calling",
    )
    parser.add_argument(
        "--fragments",
        action="store_true",
        help="also write <sample>.fragments.tsv.gz: one row per spanning fragment and locus",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    parser.set_defaults(handler=run)


def positive_int(text: str) -> int:
    value = int(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"must be a positive integer, got {text}")
    return value


def run(args: argparse.Namespace) -> None:
    sample = args.sample or args.reads.name.split(".", 1)[0]
    try:
        anchors = read_anchors(args.panel, args.anchor)
        with open_reads(args.reads) as f:
            alleles, stats, fragments = call_alleles(
                f, anchors, args.mismatches, args.max_read_length
            )
    except ValueError as error:
        raise SystemExit(f"{sample}: {error}") from None
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_alleles(args.out_dir / f"{sample}.alleles.tsv", sample, alleles)
    write_stats(args.out_dir / f"{sample}.allele-stats.tsv", sample, stats)
    if args.fragments:
        write_fragments(args.out_dir / f"{sample}.fragments.tsv.gz", fragments)
    print(
        f"{sample}: {stats['spanning']} spanning, {stats['flanking']} flanking, "
        f"{stats['ambiguous']} ambiguous of {stats['reads_in']} reads; "
        f"{len(alleles)} locus alleles -> {args.out_dir}"
    )


def open_reads(path: Path) -> IO[str]:
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_anchors(panel: Path, length: int | None = None) -> dict[str, tuple[str, str]]:
    """Each locus id's ``(left, right)`` anchors from ``tr-panel.tsv``, cut to ``length``
    bases next to the repeat. Members of a group share their anchors, so the first row
    stands for the group.
    """
    anchors: dict[str, tuple[str, str]] = {}
    with panel.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["locus_id"] in anchors:
                continue
            left, right = row["left_anchor"].upper(), row["right_anchor"].upper()
            if length is not None:
                if length > min(len(left), len(right)):
                    raise ValueError(
                        f"--anchor {length} is longer than {row['locus_id']}'s anchors"
                    )
                left, right = left[len(left) - length :], right[:length]
            anchors[row["locus_id"]] = (left, right)
    if not anchors:
        raise ValueError(f"{panel} lists no loci")
    return anchors


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


class AnchorIndex:
    """Every panel anchor, searchable in a read for up to ``mismatches`` substitutions.

    An anchor of ``n`` bases is cut into ``mismatches + 2`` blocks. With at most
    ``mismatches`` substitutions at least two blocks match exactly, so each pair of blocks
    is a seed: the two blocks' bases joined are a key into a table of the anchors that
    have them. A read window is compared in full (``loci.hamming_within``) only when some
    seed of it is in the table. Two blocks make a seed of about ``2n / (mismatches + 2)``
    bases, long enough that a window rarely shares one with an anchor by chance, where a
    single block (``mismatches + 1`` of them) is 6 or 7 bases for a 20 base anchor and
    would hit the panel at nearly every position. With no mismatches the seed is the whole
    anchor. The tables are built once. Anchors are kept once per distinct sequence, with
    the loci and sides (0 left, 1 right) that use them.
    """

    def __init__(self, anchors: dict[str, tuple[str, str]], mismatches: int) -> None:
        self.mismatches = mismatches
        self.owners: dict[str, list[tuple[str, int]]] = defaultdict(list)
        for locus, pair in anchors.items():
            for side, anchor in enumerate(pair):
                self.owners[anchor].append((locus, side))
        need = 2 if mismatches > 0 else 1
        parts = mismatches + need
        # anchor length -> [((start, stop, start, stop) of a seed's blocks, key -> anchors)]
        self.tables: dict[int, list[tuple[tuple[int, int, int, int], dict[str, list[str]]]]] = {}
        for anchor in self.owners:
            n = len(anchor)
            if n not in self.tables:
                cuts = [n * i // parts for i in range(parts + 1)]
                spans = [(cuts[i], cuts[i + 1]) for i in range(parts)]
                self.tables[n] = [
                    ((*spans[pick[0]], *(spans[pick[1]] if need == 2 else (0, 0))), {})
                    for pick in combinations(range(parts), need)
                ]
            for (s1, e1, s2, e2), table in self.tables[n]:
                table.setdefault(anchor[s1:e1] + anchor[s2:e2], []).append(anchor)

    def find(self, sequence: str) -> dict[str, list[tuple[int, int]]]:
        """``{anchor: [(position, mismatches), ...]}`` for every anchor that matches
        ``sequence`` within the index's mismatches, positions ascending."""
        found: dict[str, dict[int, int]] = defaultdict(dict)
        limit = self.mismatches
        seen: set[tuple[str, int]] = set()
        for n, seeds in self.tables.items():
            for i in range(len(sequence) - n + 1):
                for (s1, e1, s2, e2), table in seeds:
                    anchors = table.get(sequence[i + s1 : i + e1] + sequence[i + s2 : i + e2])
                    if anchors is None:
                        continue
                    for anchor in anchors:
                        if (anchor, i) in seen:
                            continue
                        seen.add((anchor, i))
                        window = sequence[i : i + n]
                        if hamming_within(window, anchor, limit):
                            found[anchor][i] = sum(
                                a != b for a, b in zip(window, anchor, strict=True)
                            )
        return {anchor: sorted(hits.items()) for anchor, hits in found.items()}

    def calls(self, sequence: str) -> list[Call]:
        """One call for each locus any of whose anchors ``sequence`` or its reverse
        complement shows: spanning when a right anchor lies downstream of a left anchor on
        one strand, the fewest mismatches first, otherwise the fewest-mismatch flank.
        """
        spans: dict[str, list[Call]] = defaultdict(list)
        flanks: dict[str, list[Call]] = defaultdict(list)
        for strand in (sequence, reverse_complement(sequence)):
            lefts: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
            rights: dict[str, list[tuple[int, int]]] = defaultdict(list)
            for anchor, hits in self.find(strand).items():
                for locus, side in self.owners[anchor]:
                    for position, mismatches in hits:
                        flanks[locus].append(Call(locus, None, mismatches))
                        if side == 0:
                            lefts[locus].append((position, mismatches, len(anchor)))
                        else:
                            rights[locus].append((position, mismatches))
            for locus, left_hits in lefts.items():
                for lpos, lmm, length in left_hits:
                    spans[locus].extend(
                        Call(locus, rpos - (lpos + length), lmm + rmm)
                        for rpos, rmm in rights.get(locus, ())
                        if rpos >= lpos + length
                    )
        calls = []
        for locus, locus_flanks in flanks.items():
            if locus_spans := spans.get(locus):
                calls.append(min(locus_spans, key=lambda call: (call.mismatches, call.allele)))
            else:
                calls.append(min(locus_flanks, key=lambda call: call.mismatches))
        return calls


def fragment_stem(header: str) -> str:
    """The fragment stem of a read header: its first word without a ``/1`` or ``/2``."""
    name = header[1:].rstrip("\r\n").split("\t", 1)[0]
    token = name.split(None, 1)[0] if name.strip() else name
    return MATE_SUFFIX.sub("", token)


def records(lines: IO[str]) -> Iterator[tuple[str, str]]:
    """``(header, sequence)`` for each four-line FASTQ record."""
    while header := lines.readline():
        sequence = lines.readline().strip()
        plus, quals = lines.readline(), lines.readline()
        if not header.startswith("@") or not plus.startswith("+") or not quals:
            raise ValueError(f"not FASTQ near {header[:60]!r}")
        yield header, sequence.upper()


def call_alleles(
    lines: IO[str],
    anchors: dict[str, tuple[str, str]],
    mismatches: int,
    max_read_length: int = DEFAULT_MAX_READ_LENGTH,
) -> tuple[Counter[tuple[str, int]], dict[str, int], list[tuple[str, str, int]]]:
    """Allele counts per ``(locus_id, allele_bp)``, the read statistics, and the
    ``(fragment, locus_id, allele_bp)`` of every spanning fragment. Each read is cut to
    its first ``max_read_length`` bases before anything else."""
    stats = dict.fromkeys(STATS_COLUMNS[1:], 0)
    fragments: dict[tuple[str, str], list[Call]] = defaultdict(list)
    index = AnchorIndex(anchors, mismatches)
    for header, sequence in records(lines):
        stats["reads_in"] += 1
        stem = fragment_stem(header)
        calls = index.calls(sequence[:max_read_length])
        if not calls:
            stats["unassigned"] += 1
            continue
        best = min(call.key for call in calls)
        winners = [call for call in calls if call.key == best]
        if len(winners) > 1:
            stats["ambiguous"] += 1
            continue
        call = winners[0]
        stats["flanking" if call.allele is None else "spanning"] += 1
        fragments[(stem, call.locus)].append(call)

    alleles: Counter[tuple[str, int]] = Counter()
    spanning: list[tuple[str, str, int]] = []
    for (stem, locus), mates in fragments.items():
        if len(mates) > 1:
            stats["pairs_collapsed"] += 1
        spans = [call for call in mates if call.allele is not None]
        if len({call.allele for call in spans}) > 1:
            stats["pairs_discordant"] += 1
        if spans:
            # min is stable, so a tie keeps the first mate read.
            allele = min(spans, key=lambda call: call.mismatches).allele
            alleles[(locus, allele)] += 1
            spanning.append((stem, locus, allele))
    return alleles, stats, spanning


def write_alleles(path: Path, sample: str, alleles: Counter[tuple[str, int]]) -> None:
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(ALLELE_COLUMNS)
        for (locus, allele), reads in sorted(alleles.items()):
            writer.writerow([sample, locus, allele, reads])


def write_fragments(path: Path, fragments: list[tuple[str, str, int]]) -> None:
    with gzip.open(path, "wt", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(FRAGMENT_COLUMNS)
        writer.writerows(sorted(fragments))


def write_stats(path: Path, sample: str, stats: dict[str, int]) -> None:
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(STATS_COLUMNS)
        writer.writerow([sample, *(stats[column] for column in STATS_COLUMNS[1:])])


def read_table(path: Path) -> dict[str, Counter[tuple[str, int]]]:
    """A concatenated ``alleles.tsv`` as fragments per ``(locus_id, allele_bp)``, by sample."""
    samples: dict[str, Counter[tuple[str, int]]] = defaultdict(Counter)
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            samples[row["sample"]][(row["locus_id"], int(row["allele_bp"]))] += int(row["reads"])
    return samples
