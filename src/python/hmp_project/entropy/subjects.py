"""HMP within- against between-subject: do two samples of one person share more alleles?

Samples of one subject share that person's strains, a real multi-strain shared source;
samples of different subjects should not. If the allele distributions of the panel loci
carry that, a sample pair from one subject is closer than a pair from two subjects.

Inputs are ``alleles.tsv``, ``samples.tsv`` (with its ``subject`` column), ``tr-panel.tsv``
and ``filter-summary.tsv``. For each HMP site, genus (the target loci of one genus, not
shared, with a selected ``poly_status``) and locus, every pair of samples with at least
``min_reads`` fragments at the locus gets the JSD of its two allele distributions and its
``jsd_excess``, the JSD minus the mean of a permutation null that pools the pair's reads and
reassigns them keeping the two totals (:func:`decompose.permutation_jsd`).

``subjects-pairs.tsv`` has one row per pair and locus: ``site, genus, locus_id, sample_a,
sample_b, subject_a, subject_b, same_subject, reads_a, reads_b, jsd, jsd_excess``.

``subjects.tsv`` has one row per site, genus (and ``all``, pooling the genera) and metric
(``jsd``, ``jsd_excess``). A pair is summarised by the median over the loci both samples
measure; ``auc`` is P(between-subject pair > within-subject pair) over those summaries.
Pairs that share a sample are not independent, so ``p_subject_perm`` shuffles the subject
labels across the samples, keeping each subject's sample count, recomputes the AUC and
reports ``(1 + #{permuted AUC >= observed}) / (1 + n_perm)``, one-sided. With no within-subject
pair ``auc`` and ``p_subject_perm`` are NA. Columns: ``site, genus, metric, n_loci,
n_within_pairs, n_between_pairs, median_within, median_between, auc, p_subject_perm``.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from collections.abc import Mapping, Sequence
from itertools import combinations
from pathlib import Path

import numpy as np

from hmp_project.entropy import params, tables
from hmp_project.entropy.decompose import bin_alleles, jsd, permutation_jsd, to_matrix
from hmp_project.entropy.hypotheses import auc

PAIR_COLUMNS = (
    "site",
    "genus",
    "locus_id",
    "sample_a",
    "sample_b",
    "subject_a",
    "subject_b",
    "same_subject",
    "reads_a",
    "reads_b",
    "jsd",
    "jsd_excess",
)
SUMMARY_COLUMNS = (
    "site",
    "genus",
    "metric",
    "n_loci",
    "n_within_pairs",
    "n_between_pairs",
    "median_within",
    "median_between",
    "auc",
    "p_subject_perm",
)
METRICS = ("jsd", "jsd_excess")
ALL_GENERA = "all"
NAN = float("nan")


def pair_metrics(
    a: Mapping[int, int], b: Mapping[int, int], n_perm: int, rng: np.random.Generator
) -> tuple[float, float]:
    """``(jsd, jsd_excess)`` of two allele distributions.

    The null reassigns the pooled reads to the two samples keeping their totals. One allele
    has no divergence, so both values are 0.
    """
    matrix = to_matrix([a, b])
    if matrix.shape[1] == 1:
        return 0.0, 0.0
    observed = float(jsd(matrix))
    return observed, observed - float(permutation_jsd(matrix, n_perm, rng).mean())


def pair_rows(
    samples: Sequence[tables.Sample],
    subject_of: Mapping[str, str],
    site: str,
    panel: Mapping[str, tables.PanelLocus],
    *,
    min_reads: int,
    n_perm: int,
    bin_stutter: bool,
    rng: np.random.Generator,
) -> list[dict]:
    """The ``subjects-pairs.tsv`` rows of one site's samples."""
    loci: dict[str, dict[str, dict[int, int]]] = defaultdict(dict)
    for sample in samples:
        for locus, counts in sample.loci.items():
            info = panel.get(locus)
            if info is None or info.shared or info.role != "target":
                continue
            if bin_stutter:
                counts = bin_alleles(counts, info.motif_length)
            if sum(counts.values()) >= min_reads:
                loci[locus][sample.name] = counts
    rows = []
    for locus in sorted(loci):
        by_sample = loci[locus]
        for a, b in combinations(sorted(by_sample), 2):
            observed, excess = pair_metrics(by_sample[a], by_sample[b], n_perm, rng)
            rows.append(
                {
                    "site": site,
                    "genus": panel[locus].genus,
                    "locus_id": locus,
                    "sample_a": a,
                    "sample_b": b,
                    "subject_a": subject_of[a],
                    "subject_b": subject_of[b],
                    "same_subject": str(subject_of[a] == subject_of[b]).lower(),
                    "reads_a": sum(by_sample[a].values()),
                    "reads_b": sum(by_sample[b].values()),
                    "jsd": observed,
                    "jsd_excess": excess,
                }
            )
    return rows


def pair_medians(rows: Sequence[Mapping], metric: str) -> dict[tuple[str, str], float]:
    """Per sample pair, the median of ``metric`` over the loci in ``rows``."""
    values: dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in rows:
        values[(row["sample_a"], row["sample_b"])].append(float(row[metric]))
    return {pair: float(np.median(v)) for pair, v in values.items()}


def subject_permutation_p(
    pairs: Sequence[tuple[str, str]],
    values: np.ndarray,
    subject_of: Mapping[str, str],
    observed: float,
    n_perm: int,
    rng: np.random.Generator,
) -> float:
    """One-sided permutation p of an AUC (between > within) under shuffled subject labels.

    The labels are shuffled across the samples of ``pairs``, so each subject keeps its
    sample count. A shuffle that leaves no within-subject pair, or no between pair, has no
    AUC and does not count as reaching ``observed``.
    """
    names = sorted({name for pair in pairs for name in pair})
    index = {name: i for i, name in enumerate(names)}
    left = np.array([index[a] for a, _ in pairs])
    right = np.array([index[b] for _, b in pairs])
    labels = np.array([subject_of[name] for name in names])
    hits = 0
    for _ in range(n_perm):
        shuffled = rng.permutation(labels)
        same = shuffled[left] == shuffled[right]
        if same.all() or not same.any():
            continue
        if auc(values[~same], values[same]) >= observed - 1e-12:
            hits += 1
    return (1 + hits) / (1 + n_perm)


def summarise(
    rows: Sequence[Mapping],
    subject_of: Mapping[str, str],
    site: str,
    genus: str,
    metric: str,
    n_perm: int,
    rng: np.random.Generator,
) -> dict:
    """One ``subjects.tsv`` row from the pair rows of a site and genus."""
    medians = pair_medians(rows, metric)
    pairs = sorted(medians)
    values = np.array([medians[pair] for pair in pairs])
    same = np.array([subject_of[a] == subject_of[b] for a, b in pairs], dtype=bool)
    within, other = values[same], values[~same]
    out = {
        "site": site,
        "genus": genus,
        "metric": metric,
        "n_loci": len({row["locus_id"] for row in rows}),
        "n_within_pairs": len(within),
        "n_between_pairs": len(other),
        "median_within": float(np.median(within)) if len(within) else NAN,
        "median_between": float(np.median(other)) if len(other) else NAN,
        "auc": NAN,
        "p_subject_perm": NAN,
    }
    if len(within) and len(other):
        out["auc"] = auc(other, within)
        out["p_subject_perm"] = subject_permutation_p(
            pairs, values, subject_of, out["auc"], n_perm, rng
        )
    return out


def summary_rows(
    pairs: Sequence[Mapping],
    subject_of: Mapping[str, str],
    n_perm: int,
    rng: np.random.Generator,
) -> list[dict]:
    """``subjects.tsv`` rows: each site and genus, plus ``all`` pooling the genera."""
    groups: dict[tuple[str, str], list[Mapping]] = defaultdict(list)
    for row in pairs:
        groups[(row["site"], row["genus"])].append(row)
        groups[(row["site"], ALL_GENERA)].append(row)
    return [
        summarise(groups[key], subject_of, key[0], key[1], metric, n_perm, rng)
        for key in sorted(groups, key=lambda k: (k[0], k[1] == ALL_GENERA, k[1]))
        for metric in METRICS
    ]


def run_subjects(
    alleles: Path,
    samples: Path,
    panel_path: Path,
    filter_summary: Path,
    *,
    min_reads: int,
    n_perm: int,
    n_subject_perm: int,
    seed: int,
    sites: Sequence[str] | None,
    bin_stutter: bool,
) -> tuple[list[dict], list[dict]]:
    """``(pair rows, summary rows)`` of every requested HMP site."""
    meta = tables.read_sample_table(samples)
    if any("subject" not in row for row in meta.values()):
        raise ValueError(f"{samples} has no subject column; rebuild it with `hmp_project samples`")
    everything = tables.read_panel(panel_path)
    loaded = tables.restrict(tables.load_samples(alleles, samples, filter_summary), everything)
    panel = tables.selected_loci(everything)
    by_site: dict[str, list[tables.Sample]] = defaultdict(list)
    for sample in loaded:
        row = meta[sample.name]
        if row["source"] == "hmp" and (sites is None or row["site"] in sites):
            by_site[row["site"]].append(sample)
    subject_of = {name: row["subject"] or name for name, row in meta.items()}
    rng = np.random.default_rng(seed)
    pairs: list[dict] = []
    for site in sorted(by_site):
        pairs += pair_rows(
            by_site[site],
            subject_of,
            site,
            panel,
            min_reads=min_reads,
            n_perm=n_perm,
            bin_stutter=bin_stutter,
            rng=rng,
        )
    return pairs, summary_rows(pairs, subject_of, n_subject_perm, rng)


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--alleles", type=Path, required=True, metavar="TSV")
    parser.add_argument("--samples", type=Path, required=True, metavar="TSV")
    parser.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    parser.add_argument("--filter-summary", type=Path, required=True, metavar="TSV")
    parser.add_argument("--min-reads", type=int, default=params.MIN_READS)
    parser.add_argument("--n-perm", type=int, default=params.N_PERM, help="per pair and locus")
    parser.add_argument("--n-subject-perm", type=int, default=1000, help="subject-label shuffles")
    parser.add_argument("--seed", type=int, default=params.SEED)
    parser.add_argument("--sites", nargs="+", help="default: every HMP site present")
    parser.add_argument("--bin-stutter", action="store_true")
    parser.add_argument("--out-pairs", type=Path, default=Path("subjects-pairs.tsv"))
    parser.add_argument("--out", type=Path, default=Path("subjects.tsv"))


def run(args: argparse.Namespace) -> None:
    try:
        pairs, summary = run_subjects(
            args.alleles,
            args.samples,
            args.panel,
            args.filter_summary,
            min_reads=args.min_reads,
            n_perm=args.n_perm,
            n_subject_perm=args.n_subject_perm,
            seed=args.seed,
            sites=args.sites,
            bin_stutter=args.bin_stutter,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = tables.write_tsv(args.out_pairs, PAIR_COLUMNS, pairs)
    m = tables.write_tsv(args.out, SUMMARY_COLUMNS, summary)
    print(f"{n} pair rows -> {args.out_pairs}; {m} summary rows -> {args.out}")
