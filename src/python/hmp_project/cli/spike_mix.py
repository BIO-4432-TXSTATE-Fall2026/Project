"""``spike-mix``: contaminate real samples' allele tables with kit-like mixes of simulated
genomes, each host with its own independent draw of their reads.

**Batches.** A batch stands for one reagent kit: one species of each kit genus. The kit
genomes (the genera come from ``genome-taxa.tsv``) are dealt out without replacement, so
with ``n`` species per genus there are ``n`` batches (``b1``...) that between them use every
genome once. ``--duplicates`` more batches (``dup1``...) reuse another batch's genome set
with a fresh weight draw: the same clone in a second kit, which a test for clustering by
kit must not separate.

**Held-out genomes.** A pool whose genome is not in the panel is a held-out genome: its
reads reach panel loci only as far as its sequence matches loci catalogued from other
genomes, which is how a real kit strain, never itself catalogued, would meet the panel.
Held-out genomes are dealt into their own batches (``h1``...) the same way, one per genus,
and need a row in a ``--taxa`` table. Each genome has a ``tier``: ``catalog`` for a panel
genome, ``strain`` for a held-out genome of a species some panel genome belongs to, and
``species`` for a held-out genome of a species no panel genome belongs to.

Each batch's genus weights are a seeded symmetric Dirichlet draw
(``--alpha``), one weight per genome, summing to 1 and fixed for the batch's hosts. The
hosts, in sorted order, are dealt to the batches round-robin, so each host has one batch;
with ``--cross`` every host gets every batch instead, which keeps a small host panel from
leaving each batch with one host.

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

**Stutter.** The simulated reads carry substitution errors only, so every spike fragment
would sit exactly at the genome's allele. With ``--stutter`` (``stutter-profile.tsv``, the
*S. bongori* profile from ``hmp_project entropy stutter``) each drawn fragment's allele is
shifted by an offset drawn from the profile for its locus's motif length and allele length,
with the draw's own seeded generator, so the spike-ins carry the slippage a real clone shows.

Hosts differ in which fragments they draw, so they differ by sampling noise and by the
sequencing errors and stutter the draws happen to contain, while sharing the clone: the null
a clonal contaminant has in real data. The pool is finite, so draws for different hosts overlap:
two hosts drawing ``k`` of ``P`` pairs share ``k^2 / P`` on average, which is 5,000 pairs
at ``k = 100,000`` and ``P = 2,000,000``. Hosts are independent draws, not disjoint ones,
and each draw must fit in the pool (the depth is at most ``P``).

**Real-read design.** ``--design ladder-design.tsv`` (from ``hmp_project ladder-design``)
replaces the batches: each row names a pool of real isolate reads (``<run>@<P>``, no panel
genome or ``--taxa`` row needed) and the ``pairs`` to draw from it, seeded from ``(--seed,
host, ladder-<arm>, run, depth)``. A host's rows for one arm and depth are mixed into its
alleles as sample ``<host>+ladder-<arm>@<D>``; a ``no_spike`` row keeps the host's alleles
unchanged. The labels have ``batch`` ``ladder-<arm>``, ``genome`` the run and ``tier``
``isolate``. The reads already carry stutter, so ``--stutter`` is rejected; the batch outputs
(``--batches``, ``--recruitment``) are not written.

Outputs:

- ``--out``: ``alleles-spiked.tsv``, ``sample, locus_id, allele_bp, reads`` in the shape of
  ``alleles.tsv``, counts summed.
- ``--labels``: ``spike-labels.tsv``, ``sample, host, batch, depth, locus_id, genome,
  spike_reads, host_reads, panel_member, tier``. A locus a genome's draw reached has one row
  per such genome, with ``spike_reads`` the fragments it contributed, ``host_reads`` the
  host's fragments at the locus, ``panel_member`` whether the locus is a member of that
  genome in the panel, and ``tier`` the genome's tier. A locus only the host has gets one
  row with an empty ``genome`` and ``tier``, ``spike_reads`` 0 and ``panel_member``
  ``false``. The contaminant label is
  ``spike_reads > 0``: the provenance of the reads, whether or not the panel lists the
  locus for the genome.
- ``--batches``: ``spike-batches.tsv``, the design above: ``batch, genome, genus, weight,
  tier``.
- ``--recruitment``: ``spike-recruitment.tsv``, how many allele calls each genome's draws
  gave, by batch and depth: ``batch, genome, genus, tier, depth, hosts, pairs, calls,
  calls_per_mpairs, loci``, where ``pairs`` is the read pairs one host draws, ``calls`` and
  ``loci`` the mean over hosts of the allele calls and the distinct loci they reach, and
  ``calls_per_mpairs`` the calls per million pairs drawn. Comparing tiers shows how much
  of the panel a genome reaches when it is not the genome the loci were catalogued from.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import random
import re
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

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
    "tier",
)
BATCH_COLUMNS = ("batch", "genome", "genus", "weight", "tier")
RECRUITMENT_COLUMNS = (
    "batch",
    "genome",
    "genus",
    "tier",
    "depth",
    "hosts",
    "pairs",
    "calls",
    "calls_per_mpairs",
    "loci",
)
CATALOG, STRAIN, SPECIES = "catalog", "strain", "species"
ISOLATE = "isolate"
LADDER_PREFIX = "ladder-"
Counts = Counter[tuple[str, int]]


@dataclass(frozen=True)
class Pool:
    """One genome's spanning fragments: ``calls[i]`` is fragment ``i``'s ``(locus, allele)``
    rows, out of ``pairs`` simulated read pairs."""

    genome: str
    pairs: int
    calls: list[list[tuple[str, int]]]


@dataclass
class Stutter:
    """Shifts a spike fragment's allele by an offset drawn from a stutter profile.

    ``profile`` is a :class:`hmp_project.entropy.stutter.StutterProfile` and
    ``motif_lengths`` gives each locus's motif length. Offset distributions are cached per
    motif length and allele.
    """

    profile: Any
    motif_lengths: Mapping[str, int]
    cache: dict[tuple[int, int], tuple[list[int], list[float]]] = field(default_factory=dict)

    def __call__(self, locus: str, allele: int, rng: random.Random) -> int:
        key = (self.motif_lengths[locus], allele)
        if key not in self.cache:
            self.cache[key] = self.profile.shifts(*key)
        offsets, weights = self.cache[key]
        return allele + (offsets[0] if len(offsets) == 1 else rng.choices(offsets, weights)[0])


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "spike-mix", help="mix kit-like batches of simulated genomes into hosts' allele counts"
    )
    parser.add_argument(
        "--panel",
        type=Path,
        metavar="TSV",
        help="tr-panel.tsv; required unless --design is given, where it only sets panel_member",
    )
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
        "--taxa",
        type=Path,
        nargs="+",
        metavar="TSV",
        help="genome-taxa.tsv tables covering every pool's genome, for the genera and species; "
        "required unless --design is given",
    )
    parser.add_argument(
        "--design",
        type=Path,
        metavar="TSV",
        help="ladder-design.tsv: mix real isolate reads by its rows instead of simulated "
        "batches (excludes --cross and --stutter)",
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
    parser.add_argument(
        "--stutter",
        type=Path,
        metavar="TSV",
        help="stutter-profile.tsv; shifts each spike fragment by an offset drawn from it",
    )
    parser.add_argument("--out", type=Path, default=Path("alleles-spiked.tsv"))
    parser.add_argument("--labels", type=Path, default=Path("spike-labels.tsv"))
    parser.add_argument("--batches", type=Path, default=Path("spike-batches.tsv"))
    parser.add_argument("--recruitment", type=Path, default=Path("spike-recruitment.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    if args.design is not None:
        return run_design(args)
    if args.panel is None or args.taxa is None:
        raise SystemExit("--panel and --taxa are required without --design")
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
        if depths and max(depths) > min(pool.pairs for pool in pools.values()):
            raise ValueError("a depth exceeds the smallest pool; simulate a larger pool")
        shift = None
        if args.stutter is not None:
            from hmp_project.entropy.stutter import read_profile

            motifs = {
                locus: rows[0][1] for loci in expected.values() for locus, rows in loci.items()
            }
            shift = Stutter(read_profile(args.stutter), motifs)
        taxa = read_taxa_tables(args.taxa, sorted(pools))
        genera = {genome: row["genus"] for genome, row in taxa.items()}
        catalog = {genome: genus for genome, genus in genera.items() if genome in expected}
        heldout = {genome: genus for genome, genus in genera.items() if genome not in expected}
        if not catalog:
            raise ValueError(f"no pool's genome is in {args.panel}")
        tiers = genome_tiers(taxa, set(catalog))
        design = design_batches(catalog, args.duplicates, args.seed, args.alpha)
        if heldout:
            design |= design_batches(heldout, 0, args.seed, args.alpha, prefix="h", salt="heldout")
        write_batches(args.batches, design, genera, tiers)
        recruitment: dict[tuple[str, str, int], list[tuple[int, int]]] = defaultdict(list)
        count = write(
            args.out,
            args.labels,
            mix(hosts, pools, design, sorted(wanted), depths, args.seed, args.cross, shift),
            expected,
            tiers,
            recruitment,
        )
        write_recruitment(args.recruitment, recruitment, design, genera, tiers)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(f"{count} spiked samples in {len(design)} batches -> {args.out}, {args.labels}")


def run_design(args: argparse.Namespace) -> None:
    """``spike-mix --design``: mix real isolate reads by ``ladder-design.tsv``."""
    if args.cross or args.stutter is not None:
        raise SystemExit("--design cannot be combined with --cross or --stutter")
    try:
        hosts = read_table(args.hosts)
        design = read_ladder_design(args.design)
        if missing := sorted({row["host"] for row in design} - set(hosts)):
            raise ValueError(f"not in {args.hosts}: {', '.join(missing)}")
        paths = {path.name.removesuffix(FRAGMENTS_SUFFIX): path for path in args.fragments}
        needed = {row["pool"] for row in design if row["pool"]}
        if absent := sorted(needed - set(paths)):
            raise ValueError(f"no --fragments file for pool: {', '.join(absent)}")
        pools = {stem: read_pool(paths[stem]) for stem in sorted(needed)}
        expected = defaultdict(dict, read_expected(args.panel) if args.panel else {})
        tiers: defaultdict[str, str] = defaultdict(lambda: ISOLATE)
        count = write(
            args.out,
            args.labels,
            mix_design(hosts, pools, design, args.seed),
            expected,
            tiers,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    print(f"{count} ladder samples -> {args.out}, {args.labels}")


def read_ladder_design(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def mix_design(
    hosts: dict[str, Counts],
    pools: Mapping[str, Pool],
    design: Sequence[Mapping[str, str]],
    seed: int,
) -> Iterator[tuple[str, str, str, int, Counts, dict[str, Counts]]]:
    """Like :func:`mix` for a ladder design: one ``(sample, host, batch, depth, host counts,
    {run: its draw})`` per host, arm and depth, in the design's order, the sample named
    ``<host>+ladder-<arm>@<depth>``. A row with no pool (``no_spike``) draws nothing."""
    groups: dict[tuple[str, str, int], list[Mapping[str, str]]] = {}
    for row in design:
        groups.setdefault((row["host"], row["arm"], int(row["depth"])), []).append(row)
    for (host, arm, depth), rows in groups.items():
        batch = f"{LADDER_PREFIX}{arm}"
        draws = {
            row["run"]: draw(pools[row["pool"]], int(row["pairs"]), seed, host, batch, depth)
            for row in rows
            if row["pool"]
        }
        yield f"{host}+{batch}@{depth}", host, batch, depth, hosts[host], draws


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


def read_taxa_tables(paths: Sequence[Path], genomes: Sequence[str]) -> dict[str, dict[str, str]]:
    """Each genome's ``genome-taxa.tsv`` row, from whichever of ``paths`` has it."""
    rows: dict[str, dict[str, str]] = {}
    for path in paths:
        rows.update(read_taxa(path))
    if missing := [g for g in genomes if g not in rows]:
        raise ValueError(f"not in {', '.join(map(str, paths))}: {', '.join(missing)}")
    return {genome: rows[genome] for genome in genomes}


def genome_tiers(taxa: Mapping[str, Mapping[str, str]], catalog: set[str]) -> dict[str, str]:
    """``catalog``, ``strain`` or ``species`` for each genome of ``taxa`` (see the module doc)."""
    catalog_species = {taxa[genome]["species"] for genome in catalog}
    return {
        genome: CATALOG
        if genome in catalog
        else STRAIN
        if row["species"] in catalog_species
        else SPECIES
        for genome, row in taxa.items()
    }


def design_batches(
    genera: dict[str, str],
    duplicates: int,
    seed: int,
    alpha: float = 1.0,
    *,
    prefix: str = "b",
    salt: str = "batches",
) -> dict[str, dict[str, float]]:
    """``{batch: {genome: weight}}``: one species of each genus per batch, the species
    dealt without replacement, then ``duplicates`` batches that repeat a genome set.
    Batches are named ``<prefix>1``...; ``salt`` keeps two designs' draws apart."""
    by_genus: dict[str, list[str]] = defaultdict(list)
    for genome, genus in sorted(genera.items()):
        by_genus[genus].append(genome)
    sizes = {len(genomes) for genomes in by_genus.values()}
    if len(sizes) != 1:
        raise ValueError(f"the genera have unequal numbers of genomes: {dict(by_genus)}")
    n = sizes.pop()
    if not 0 <= duplicates <= n:
        raise ValueError(f"--duplicates must be between 0 and {n}")
    rng = random.Random(f"{salt}|{seed}")
    for genomes in by_genus.values():
        rng.shuffle(genomes)
    sets = {f"{prefix}{i + 1}": [genomes[i] for genomes in by_genus.values()] for i in range(n)}
    for k, source in enumerate(rng.sample(sorted(sets), duplicates), start=1):
        sets[f"dup{k}"] = list(sets[source])
    return {batch: dirichlet(genomes, alpha, rng) for batch, genomes in sets.items()}


def dirichlet(genomes: Sequence[str], alpha: float, rng: random.Random) -> dict[str, float]:
    draws = [rng.gammavariate(alpha, 1.0) for _ in genomes]
    total = sum(draws)
    return {genome: round(draw / total, 6) for genome, draw in zip(genomes, draws, strict=True)}


def write_batches(
    path: Path,
    design: dict[str, dict[str, float]],
    genera: dict[str, str],
    tiers: Mapping[str, str],
) -> None:
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(BATCH_COLUMNS)
        for batch, weights in design.items():
            for genome, weight in sorted(weights.items(), key=lambda kv: genera[kv[0]]):
                writer.writerow([batch, genome, genera[genome], f"{weight:.6f}", tiers[genome]])


def write_recruitment(
    path: Path,
    recruitment: Mapping[tuple[str, str, int], list[tuple[int, int]]],
    design: dict[str, dict[str, float]],
    genera: Mapping[str, str],
    tiers: Mapping[str, str],
) -> None:
    """``spike-recruitment.tsv`` from ``{(batch, genome, depth): [(calls, loci) per host]}``."""
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(RECRUITMENT_COLUMNS)
        for (batch, genome, depth), per_host in sorted(recruitment.items()):
            pairs = round(depth * design[batch][genome])
            calls = sum(c for c, _ in per_host) / len(per_host)
            loci = sum(n for _, n in per_host) / len(per_host)
            rate = f"{calls / pairs * 1e6:.1f}" if pairs else "NA"
            writer.writerow(
                [
                    batch,
                    genome,
                    genera[genome],
                    tiers[genome],
                    depth,
                    len(per_host),
                    pairs,
                    f"{calls:.2f}",
                    rate,
                    f"{loci:.2f}",
                ]
            )


def draw(
    pool: Pool,
    size: int,
    seed: int,
    host: str,
    batch: str,
    depth: int,
    shift: Stutter | None = None,
) -> Counts:
    """``size`` of the pool's read pairs without replacement, seeded from the seed, host,
    batch, genome and depth, as the counts of those that span a locus. With ``shift``, each
    call's allele is then shifted by an offset drawn with the same generator."""
    key = f"{seed}|{host}|{batch}|{pool.genome}|{depth}".encode()
    rng = random.Random(int.from_bytes(hashlib.sha256(key).digest(), "big"))
    counts: Counts = Counter()
    for position in rng.sample(range(pool.pairs), size):
        if position < len(pool.calls):
            counts.update(pool.calls[position])
    if shift is None:
        return counts
    shifted: Counts = Counter()
    for (locus, allele), reads in sorted(counts.items()):
        for _ in range(reads):
            shifted[(locus, shift(locus, allele, rng))] += 1
    return shifted


def mix(
    hosts: dict[str, Counts],
    pools: dict[str, Pool],
    design: dict[str, dict[str, float]],
    wanted: Sequence[str],
    depths: Sequence[int],
    seed: int,
    cross: bool = False,
    shift: Stutter | None = None,
) -> Iterator[tuple[str, str, str, int, Counts, dict[str, Counts]]]:
    """``(sample, host, batch, depth, host counts, {genome: its draw})`` for each host at
    each depth, the sample named ``<host>+<batch>@<depth>``. A host has the batch it is
    dealt round-robin, or with ``cross`` every batch. ``shift`` adds stutter to every draw.
    One at a time, so only one mix is ever held."""
    batches = list(design)
    for i, host in enumerate(wanted):
        for batch in batches if cross else [batches[i % len(batches)]]:
            for depth in depths:
                draws = {
                    genome: draw(
                        pools[genome], round(depth * weight), seed, host, batch, depth, shift
                    )
                    for genome, weight in design[batch].items()
                }
                yield f"{host}+{batch}@{depth}", host, batch, depth, hosts[host], draws


def write(
    out: Path,
    labels: Path,
    mixed: Iterable,
    expected: dict,
    tiers: Mapping[str, str],
    recruitment: dict[tuple[str, str, int], list[tuple[int, int]]] | None = None,
) -> int:
    """Write both tables as ``mixed`` yields, and return how many samples there were.
    ``tiers`` gives each genome's tier for the labels. ``recruitment``, when given, gathers
    each draw's ``(calls, distinct loci)`` by ``(batch, genome, depth)``."""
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
                if recruitment is not None:
                    recruitment[(batch, genome, depth)].append(
                        (sum(counts.values()), len({locus for locus, _ in counts}))
                    )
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
                    marks.writerow([*prefix, "", 0, host_reads[locus], "false", ""])
                for genome, reads in sorted(spiked[locus].items()):
                    member = str(locus in expected[genome]).lower()
                    marks.writerow(
                        [*prefix, genome, reads, host_reads[locus], member, tiers[genome]]
                    )
    return count
