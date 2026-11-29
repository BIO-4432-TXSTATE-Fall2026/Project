"""``spike-mix``: contaminate real samples' allele tables with kit-like mixes of simulated
genomes, each host with its own independent draw of their reads.

**Batches.** A batch stands for one reagent kit: one species of each kit genus. The kit
genomes (the genera come from ``genome-taxa.tsv``) are dealt out without replacement, so
with ``n`` species per genus there are ``n`` batches (``b1``...) that between them use every
genome once. ``--duplicates`` more batches (``dup1``...) reuse another batch's genome set
with a fresh weight draw: the same clone in a second kit, which a test for clustering by
kit must not separate. Each batch's genus weights are a seeded symmetric Dirichlet draw
(``--alpha``), one weight per genome, summing to 1 and fixed for the batch's hosts. The
hosts, in sorted order, are dealt to the batches round-robin, so each host has one batch;
with ``--cross`` every host gets every batch instead, which keeps a small host panel from
leaving each batch with one host. ``--batches`` writes the design: ``batch, genome, genus,
weight``.

**Draws.** ``alleles`` writes each simulated genome's spanning fragments from one large
pool of ``P`` read pairs (``<genome>@<P>.fragments.tsv.gz``). For each host and depth ``D``
(read pairs), a genome of weight ``w`` contributes ``D * w`` pairs drawn without
replacement from that genome's pool, seeded from ``(--seed, host, batch, genome, depth)``,
so a batch that reuses another's genomes on the same host draws independently of it. Only
the pairs that span a panel locus leave a row, so the draw is the exact hypergeometric
subset: ``D * w`` positions are drawn out of the ``P`` pool positions, and a position that
is one of the pool's spanning fragments adds that fragment's calls. The sample is named
``<host>+<batch>@<D>`` and its allele counts are the host's plus every genome's draws.
Mixing allele tables is the same as mixing reads: the gate and ``alleles`` judge each
read on its own, so the pooled reads' calls are the host's plus the genomes'.

Hosts differ in which fragments they draw, so they differ by sampling noise and by the
sequencing errors the draws happen to contain, while sharing the clone: the null a clonal
contaminant has in real data. The pool is finite, so draws for different hosts overlap:
two hosts drawing ``k`` of ``P`` pairs share ``k^2 / P`` on average, which is 5,000 pairs
at ``k = 100,000`` and ``P = 2,000,000``. Hosts are independent draws, not disjoint ones,
and each draw must fit in the pool (the depth is at most ``P``).

Outputs:

- ``--out``: ``alleles-spiked.tsv``, ``sample, locus_id, allele_bp, reads`` in the shape of
  ``alleles.tsv``, counts summed.
- ``--labels``: ``spike-labels.tsv``, ``sample, host, batch, depth, locus_id, genome,
  spike_reads, host_reads, panel_member``. A locus a genome's draw reached has one row per
  such genome, with ``spike_reads`` the fragments it contributed, ``host_reads`` the host's
  fragments at the locus, and ``panel_member`` whether the locus is a member of that genome
  in the panel. A locus only the host has gets one row with an empty ``genome``,
  ``spike_reads`` 0 and ``panel_member`` ``false``. The contaminant label is
  ``spike_reads > 0``: the provenance of the reads, whether or not the panel lists the
  locus for the genome.
- ``--batches``: ``spike-batches.tsv``, the design above.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import random
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator, Sequence
from dataclasses import dataclass
from pathlib import Path

from hmp_project.cli.alleles import ALLELE_COLUMNS, read_table
from hmp_project.cli.spike_check import read_expected, split_sample
from hmp_project.cli.taxa import read_taxa

#: HMP's sample accessions. The allele table also holds other sources' samples, such as
#: Salter's runs, which are contaminants to study and not hosts to contaminate.
HOST_PATTERN = "^SRS"

FRAGMENTS_SUFFIX = ".fragments.tsv.gz"
LABEL_COLUMNS = (
    "sample",
    "host",
    "batch",
    "depth",
    "locus_id",
    "genome",
    "spike_reads",
    "host_reads",
    "panel_member",
)
BATCH_COLUMNS = ("batch", "genome", "genus", "weight")
Counts = Counter[tuple[str, int]]


@dataclass(frozen=True)
class Pool:
    """One genome's spanning fragments: ``calls[i]`` is fragment ``i``'s ``(locus, allele)``
    rows, out of ``pairs`` simulated read pairs."""

    genome: str
    pairs: int
    calls: list[list[tuple[str, int]]]


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "spike-mix", help="mix kit-like batches of simulated genomes into hosts' allele counts"
    )
    parser.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    parser.add_argument("--hosts", type=Path, required=True, metavar="TSV", help="alleles.tsv")
    parser.add_argument(
        "--host-samples",
        help="comma-separated hosts to use; default: the samples in --hosts that match "
        "--host-pattern",
    )
    parser.add_argument(
        "--host-pattern",
        default=HOST_PATTERN,
        metavar="REGEX",
        help="which samples in --hosts are hosts when --host-samples is not given, found "
        "by regex search; default: HMP samples, so reads from other sources "
        f"in the table are not spiked ({HOST_PATTERN})",
    )
    parser.add_argument(
        "--fragments",
        type=Path,
        nargs="+",
        required=True,
        metavar="TSV_GZ",
        help=f"each genome's pool, <genome>@<pairs>{FRAGMENTS_SUFFIX}, from `alleles --fragments`",
    )
    parser.add_argument(
        "--taxa", type=Path, required=True, metavar="TSV", help="genome-taxa.tsv, for the genera"
    )
    parser.add_argument(
        "--depths",
        default="1000 10000 100000",
        help="space-separated read pairs of contamination per host, each one a sample",
    )
    parser.add_argument("--seed", type=int, default=1, help="seed of the batches and the draws")
    parser.add_argument(
        "--duplicates", type=int, default=2, help="duplicate-kit batches reusing a genome set"
    )
    parser.add_argument(
        "--alpha", type=float, default=1.0, help="Dirichlet concentration of a batch's weights"
    )
    parser.add_argument(
        "--cross",
        action="store_true",
        help="put every batch on every host at every depth, instead of dealing the hosts "
        "to the batches round-robin",
    )
    parser.add_argument("--out", type=Path, default=Path("alleles-spiked.tsv"))
    parser.add_argument("--labels", type=Path, default=Path("spike-labels.tsv"))
    parser.add_argument("--batches", type=Path, default=Path("spike-batches.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    hosts = read_table(args.hosts)
    wanted = [h.strip() for h in args.host_samples.split(",")] if args.host_samples else None
    try:
        if wanted is None:
            wanted = [h for h in hosts if re.search(args.host_pattern, h)]
            if not wanted:
                raise ValueError(f"no sample in {args.hosts} matches {args.host_pattern!r}")
        if missing := [h for h in wanted if h not in hosts]:
            raise ValueError(f"not in {args.hosts}: {', '.join(missing)}")
        depths = [int(d) for d in args.depths.split()]
        expected = read_expected(args.panel)
        pools = {pool.genome: pool for pool in map(read_pool, args.fragments)}
        if len(pools) != len(args.fragments):
            raise ValueError("two --fragments files are one genome's")
        if unknown := sorted(set(pools) - set(expected)):
            raise ValueError(f"not genomes in {args.panel}: {', '.join(unknown)}")
        if depths and max(depths) > min(pool.pairs for pool in pools.values()):
            raise ValueError("a depth exceeds the smallest pool; simulate a larger pool")
        genera = genus_of(args.taxa, sorted(pools))
        design = design_batches(genera, args.duplicates, args.seed, args.alpha)
        write_batches(args.batches, design, genera)
        count = write(
            args.out,
            args.labels,
            mix(hosts, pools, design, sorted(wanted), depths, args.seed, args.cross),
            expected,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(f"{count} spiked samples in {len(design)} batches -> {args.out}, {args.labels}")


def read_pool(path: Path) -> Pool:
    """A pool from ``<genome>@<pairs>.fragments.tsv.gz``, fragments in sorted order."""
    genome, pairs = split_sample(path.name.removesuffix(FRAGMENTS_SUFFIX))
    by_fragment: dict[str, list[tuple[str, int]]] = defaultdict(list)
    with gzip.open(path, "rt", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            by_fragment[row["fragment"]].append((row["locus_id"], int(row["allele_bp"])))
    calls = [by_fragment[fragment] for fragment in sorted(by_fragment)]
    if len(calls) > pairs:
        raise ValueError(f"{path}: {len(calls)} fragments from a pool of {pairs} pairs")
    return Pool(genome, pairs, calls)


def genus_of(taxa: Path, genomes: Sequence[str]) -> dict[str, str]:
    """Each genome's genus from ``genome-taxa.tsv``."""
    rows = read_taxa(taxa)
    if missing := [g for g in genomes if g not in rows]:
        raise ValueError(f"not in {taxa}: {', '.join(missing)}")
    return {genome: rows[genome]["genus"] for genome in genomes}


def design_batches(
    genera: dict[str, str], duplicates: int, seed: int, alpha: float = 1.0
) -> dict[str, dict[str, float]]:
    """``{batch: {genome: weight}}``: one species of each genus per batch, the species
    dealt without replacement, then ``duplicates`` batches that repeat a genome set."""
    by_genus: dict[str, list[str]] = defaultdict(list)
    for genome, genus in sorted(genera.items()):
        by_genus[genus].append(genome)
    sizes = {len(genomes) for genomes in by_genus.values()}
    if len(sizes) != 1:
        raise ValueError(f"the genera have unequal numbers of genomes: {dict(by_genus)}")
    n = sizes.pop()
    if not 0 <= duplicates <= n:
        raise ValueError(f"--duplicates must be between 0 and {n}")
    rng = random.Random(f"batches|{seed}")
    for genomes in by_genus.values():
        rng.shuffle(genomes)
    sets = {f"b{i + 1}": [genomes[i] for genomes in by_genus.values()] for i in range(n)}
    for k, source in enumerate(rng.sample(sorted(sets), duplicates), start=1):
        sets[f"dup{k}"] = list(sets[source])
    return {batch: dirichlet(genomes, alpha, rng) for batch, genomes in sets.items()}


def dirichlet(genomes: Sequence[str], alpha: float, rng: random.Random) -> dict[str, float]:
    draws = [rng.gammavariate(alpha, 1.0) for _ in genomes]
    total = sum(draws)
    return {genome: round(draw / total, 6) for genome, draw in zip(genomes, draws, strict=True)}


def write_batches(path: Path, design: dict[str, dict[str, float]], genera: dict[str, str]) -> None:
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(BATCH_COLUMNS)
        for batch, weights in design.items():
            for genome, weight in sorted(weights.items(), key=lambda kv: genera[kv[0]]):
                writer.writerow([batch, genome, genera[genome], f"{weight:.6f}"])


def draw(pool: Pool, size: int, seed: int, host: str, batch: str, depth: int) -> Counts:
    """``size`` of the pool's read pairs without replacement, seeded from the seed, host,
    batch, genome and depth, as the counts of those that span a locus."""
    key = f"{seed}|{host}|{batch}|{pool.genome}|{depth}".encode()
    rng = random.Random(int.from_bytes(hashlib.sha256(key).digest(), "big"))
    counts: Counts = Counter()
    for position in rng.sample(range(pool.pairs), size):
        if position < len(pool.calls):
            counts.update(pool.calls[position])
    return counts


def mix(
    hosts: dict[str, Counts],
    pools: dict[str, Pool],
    design: dict[str, dict[str, float]],
    wanted: Sequence[str],
    depths: Sequence[int],
    seed: int,
    cross: bool = False,
) -> Iterator[tuple[str, str, str, int, Counts, dict[str, Counts]]]:
    """``(sample, host, batch, depth, host counts, {genome: its draw})`` for each host at
    each depth, the sample named ``<host>+<batch>@<depth>``. A host has the batch it is
    dealt round-robin, or with ``cross`` every batch. One at a time, so only one mix is
    ever held."""
    batches = list(design)
    for i, host in enumerate(wanted):
        for batch in batches if cross else [batches[i % len(batches)]]:
            for depth in depths:
                draws = {
                    genome: draw(pools[genome], round(depth * weight), seed, host, batch, depth)
                    for genome, weight in design[batch].items()
                }
                yield f"{host}+{batch}@{depth}", host, batch, depth, hosts[host], draws


def write(out: Path, labels: Path, mixed: Iterable, expected: dict) -> int:
    """Write both tables as ``mixed`` yields, and return how many samples there were."""
    count = 0
    with out.open("w", newline="") as f, labels.open("w", newline="") as g:
        alleles = csv.writer(f, delimiter="\t", lineterminator="\n")
        marks = csv.writer(g, delimiter="\t", lineterminator="\n")
        alleles.writerow(ALLELE_COLUMNS)
        marks.writerow(LABEL_COLUMNS)
        for sample, host, batch, depth, host_counts, draws in mixed:
            count += 1
            total = Counter(host_counts)
            spiked: dict[str, dict[str, int]] = defaultdict(dict)
            for genome, counts in draws.items():
                total.update(counts)
                for (locus, _), reads in counts.items():
                    spiked[locus][genome] = spiked[locus].get(genome, 0) + reads
            host_reads = Counter()
            for (locus, _), reads in host_counts.items():
                host_reads[locus] += reads
            for (locus, allele), reads in sorted(total.items()):
                alleles.writerow([sample, locus, allele, reads])
            for locus in sorted({locus for locus, _ in total}):
                prefix = [sample, host, batch, depth, locus]
                if not spiked[locus]:
                    marks.writerow([*prefix, "", 0, host_reads[locus], "false"])
                for genome, reads in sorted(spiked[locus].items()):
                    member = str(locus in expected[genome]).lower()
                    marks.writerow([*prefix, genome, reads, host_reads[locus], member])
    return count
