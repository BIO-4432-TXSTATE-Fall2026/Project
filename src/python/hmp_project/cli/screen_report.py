"""``screen-report``: what separates the loci the human screen hit from the ones it kept.

Reads ``tr-loci.tsv`` and the human screen's per-locus fragment counts, collapses the
members to one row per group (a group shares its motif and anchors), and prints, per spec,
how the groups differ and what each candidate exclusion rule would drop:

- **(a)** strict: exclude a group any human fragment hit.
- **(b)** exclude a group that at least ``k`` human fragments hit, for each ``--ks``.
- **(c)** the same as (a) over a screen run with the repeat tract masked (``--masked``),
  so only k-mers that touch a flank can hit.
- **(d)** (c), plus excluding a group whose anchor has a DUST score of ``--max-dust`` or
  more, for anchors too repetitive to place a read on.

Without ``--masked``, (c) and (d) are reported as pending. A group's spec is ``both`` when
its members come from more than one spec.

Anchor complexity is the DUST score (triplet counts, as in the symmetric DUST masker) and
the Shannon entropy of the base composition. The entropy function is inTRuder's, so the
command runs in the catalog environment.
"""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

DEFAULT_KS = (1, 2, 3, 5, 10)
DEFAULT_MAX_DUST = 1.0
MOTIF_LENGTH_CLASSES = ("1", "2", "3", "4", "5", "6", "7+")


@dataclass(frozen=True)
class Group:
    """One locus group: the facts of its first member plus its members' extremes."""

    locus_id: str
    spec: str
    motif_length: int
    rep_length: int
    purity: float
    motif_gc: float
    anchor_entropy: float
    anchor_dust: float


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "screen-report", help="compare human-hit and kept loci and the rules that would drop them"
    )
    parser.add_argument("loci", type=Path, metavar="TR_LOCI_TSV", help="from `loci --table`")
    parser.add_argument("--human", type=Path, required=True, metavar="TSV", help="`screen` output")
    parser.add_argument(
        "--masked", type=Path, metavar="TSV", help="`screen` output of a tract-masked run"
    )
    parser.add_argument(
        "--ks",
        type=_ks,
        default=DEFAULT_KS,
        help="comma-separated k for rule (b); default 1,2,3,5,10",
    )
    parser.add_argument("--max-dust", type=float, default=DEFAULT_MAX_DUST)
    parser.set_defaults(handler=run)


def _ks(text: str) -> tuple[int, ...]:
    try:
        ks = tuple(int(part) for part in text.split(","))
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"not a comma-separated list of integers: {text!r}"
        ) from None
    if not ks or min(ks) < 1:
        raise argparse.ArgumentTypeError("each k must be at least 1")
    return ks


def run(args: argparse.Namespace) -> None:
    try:
        groups = read_groups(args.loci)
        human = read_counts(args.human, groups)
        masked = read_counts(args.masked, groups) if args.masked else None
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(report(groups, human, masked, ks=args.ks, max_dust=args.max_dust))


def dust_score(sequence: str) -> float:
    """The DUST score of ``sequence``: repeated triplets, scaled by the triplet count.

    ``sum(c * (c - 1) / 2) / (n - 1)`` over the counts ``c`` of each of the ``n`` triplets.
    A homopolymer scores ``n / 2``, a sequence of distinct triplets ``0``. A sequence under
    four bases has no score.
    """
    triplets = [sequence[i : i + 3] for i in range(len(sequence) - 2)]
    if len(triplets) < 2:
        return 0.0
    counts: dict[str, int] = defaultdict(int)
    for triplet in triplets:
        counts[triplet] += 1
    return sum(c * (c - 1) / 2 for c in counts.values()) / (len(triplets) - 1)


def gc_fraction(sequence: str) -> float:
    return sum(base in "GC" for base in sequence.upper()) / len(sequence) if sequence else 0.0


def read_groups(path: Path) -> list[Group]:
    """One :class:`Group` per ``locus_id`` of ``tr-loci.tsv``."""
    from intruder.trcore.motifs import shannon_entropy

    members: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            members[row["locus_id"]].append(row)
    groups = []
    for locus_id, rows in members.items():
        first = rows[0]
        specs = {row["spec"] for row in rows}
        anchors = (first["left_anchor"], first["right_anchor"])
        groups.append(
            Group(
                locus_id=locus_id,
                spec=specs.pop() if len(specs) == 1 else "both",
                motif_length=int(first["motif_length"]),
                rep_length=max(int(row["rep_length"]) for row in rows),
                purity=min(float(row["purity"]) for row in rows),
                motif_gc=gc_fraction(first["motif"]),
                anchor_entropy=min(shannon_entropy(a) for a in anchors),
                anchor_dust=max(dust_score(a) for a in anchors),
            )
        )
    return groups


def read_counts(path: Path, groups: list[Group]) -> dict[str, int]:
    """A screen's fragments per locus; a screen naming a locus the table lacks is refused."""
    with path.open(newline="") as f:
        counts = {
            row["locus_id"]: int(row["fragments"]) for row in csv.DictReader(f, delimiter="\t")
        }
    known = {g.locus_id for g in groups}
    unknown = sorted(counts.keys() - known)
    if unknown:
        raise ValueError(f"{path} names loci not in the table, e.g. {unknown[0]}")
    return counts


def _pct(part: int, whole: int) -> str:
    return f"{100 * part / whole:.1f}" if whole else "-"


def _median(values: list[float]) -> str:
    return f"{statistics.median(values):.2f}" if values else "-"


def _by_spec(groups: list[Group]) -> dict[str, list[Group]]:
    specs: dict[str, list[Group]] = {"all": groups}
    for spec in sorted({g.spec for g in groups}):
        specs[spec] = [g for g in groups if g.spec == spec]
    return specs


def rule_rates(
    groups: list[Group],
    human: dict[str, int],
    masked: dict[str, int] | None,
    *,
    ks: tuple[int, ...],
    max_dust: float,
) -> dict[str, dict[str, float | None]]:
    """Per spec, the fraction of groups each rule excludes; ``None`` where it needs --masked."""
    rates: dict[str, dict[str, float | None]] = {}
    for spec, members in _by_spec(groups).items():
        n = len(members)
        row: dict[str, float | None] = {}
        row["a"] = sum(human.get(g.locus_id, 0) >= 1 for g in members) / n
        for k in ks:
            row[f"b{k}"] = sum(human.get(g.locus_id, 0) >= k for g in members) / n
        if masked is None:
            row["c"] = row["d"] = None
        else:
            row["c"] = sum(masked.get(g.locus_id, 0) >= 1 for g in members) / n
            row["d"] = (
                sum(masked.get(g.locus_id, 0) >= 1 or g.anchor_dust >= max_dust for g in members)
                / n
            )
        row["low_complexity"] = sum(g.anchor_dust >= max_dust for g in members) / n
        rates[spec] = row
    return rates


def report(
    groups: list[Group],
    human: dict[str, int],
    masked: dict[str, int] | None,
    *,
    ks: tuple[int, ...] = DEFAULT_KS,
    max_dust: float = DEFAULT_MAX_DUST,
) -> str:
    """The report text: exclusion rates per rule, then hit-versus-kept feature summaries."""
    lines = []
    rates = rule_rates(groups, human, masked, ks=ks, max_dust=max_dust)
    columns = ["a", *(f"b{k}" for k in ks), "c", "d", "low_complexity"]
    lines.append("Groups excluded per rule, percent (b<k>: at least k human fragments)")
    lines.append("\t".join(["spec", "groups", *columns]))
    for spec, members in _by_spec(groups).items():
        cells = [
            "pending"
            if rates[spec][c] is None
            else _pct(round(rates[spec][c] * len(members)), len(members))
            for c in columns
        ]
        lines.append("\t".join([spec, str(len(members)), *cells]))

    lines.append("")
    lines.append(
        f"Hit (human_fragments >= 1) versus kept, medians; low complexity = DUST >= {max_dust}"
    )
    lines.append(
        "\t".join(
            [
                "spec",
                "set",
                "groups",
                "motif_len",
                "purity",
                "motif_gc",
                "rep_len",
                "anchor_entropy",
                "anchor_dust",
                "low_complexity_pct",
            ]
        )
    )
    for spec, members in _by_spec(groups).items():
        for label, subset in (
            ("hit", [g for g in members if human.get(g.locus_id, 0) >= 1]),
            ("kept", [g for g in members if human.get(g.locus_id, 0) < 1]),
        ):
            lines.append(
                "\t".join(
                    [
                        spec,
                        label,
                        str(len(subset)),
                        _median([g.motif_length for g in subset]),
                        _median([g.purity for g in subset]),
                        _median([g.motif_gc for g in subset]),
                        _median([g.rep_length for g in subset]),
                        _median([g.anchor_entropy for g in subset]),
                        _median([g.anchor_dust for g in subset]),
                        _pct(sum(g.anchor_dust >= max_dust for g in subset), len(subset)),
                    ]
                )
            )

    lines.append("")
    lines.append("Human-hit rate by motif length, percent of groups (groups)")
    lines.append("\t".join(["spec", *MOTIF_LENGTH_CLASSES]))
    for spec, members in _by_spec(groups).items():
        cells = []
        for label in MOTIF_LENGTH_CLASSES:
            in_class = [g for g in members if _length_class(g.motif_length) == label]
            hit = sum(human.get(g.locus_id, 0) >= 1 for g in in_class)
            cells.append(f"{_pct(hit, len(in_class))} ({len(in_class)})")
        lines.append("\t".join([spec, *cells]))

    lines.append("")
    lines.append("Human fragments among hit groups: median and 90th percentile")
    for spec, members in _by_spec(groups).items():
        hits = sorted(human[g.locus_id] for g in members if human.get(g.locus_id, 0) >= 1)
        if hits:
            lines.append(
                f"{spec}\t{statistics.median(hits):.0f}\t{hits[int(0.9 * (len(hits) - 1))]}"
            )
    return "\n".join(lines)


def _length_class(motif_length: int) -> str:
    return str(motif_length) if motif_length < 7 else "7+"
