"""``entropy``: the entropy stage's tables and hypothesis tests.

Subcommands, all reading the allele tables (``--alleles``, and except ``stutter``,
``--spiked`` and ``--labels`` for the spike-in mixes), the panel, ``samples.tsv`` (see
``hmp_project samples``) and ``filter-summary.tsv``:

- ``tables``: ``locus-entropy.tsv`` (per cohort and locus, with the stutter-binned rows too),
  ``sample-locus-entropy.tsv`` and ``depth-match.tsv``. Every subcommand but ``stutter``
  first thins the ``clone`` samples to the HMP fragment depth (see
  :func:`hmp_project.entropy.tables.depth_match`).
- ``stutter``: ``stutter-profile.tsv``, from every real clone (the isolate runs and *S.
  bongori* in the Salter high-template runs); with ``--leave-one-out`` also one fit without
  each clone, which ``hypotheses`` gives that clone's samples. Too few informative
  locus-samples in any fit is an error. ``spike-mix`` reads it, so it comes before
  the spike-ins.
- ``hypotheses``: ``h1.tsv``, ``h2.tsv`` and ``h2-pcoa.tsv`` (the per-sample PCoA of each H2
  distance matrix), from ``locus-entropy.tsv`` and
  ``stutter-profile.tsv``.
- ``sensitivity``: ``sensitivity.tsv``, the H1 headline across the ``min_reads`` by
  ``min_samples`` grid.
- ``explore``: ``explore-panel.tsv``, ``explore-points.tsv``, ``explore-contrasts.tsv`` and
  ``explore-mi.tsv``, the exploratory comparison of contaminant and genuine loci. It is
  confounded by depth, genus and source and feeds no claim (see :mod:`hmp_project.explore`).
- ``premise``: the premise gate (G2): ``premise-samples.tsv``, ``premise-cohorts.tsv`` and
  ``premise-gate.tsv`` from the alleles, the panel, ``genome-taxa.tsv`` and ``samples.tsv``,
  and the method controls' pseudo-samples when given (see :mod:`hmp_project.entropy.premise`).

- ``ladder``: ``ladder.tsv``, the real-read mixing ladder's arm, contrast and background
  rows from ``locus-entropy.tsv`` (see :mod:`hmp_project.entropy.ladder` and
  ``docs/pipeline/ladder.md``). ``tables --genome-taxa`` scores every ladder cohort on the
  ladder species' loci.
- ``subjects``: ``subjects-pairs.tsv`` and ``subjects.tsv``, HMP within- against
  between-subject divergence (see :mod:`hmp_project.entropy.subjects`); needs the ``subject``
  column of ``samples.tsv``.

Defaults are the pre-registered values in :mod:`hmp_project.entropy.params`. Every subcommand
takes ``--seed``. numpy, scipy and statsmodels are imported when a subcommand runs, so
the other subcommands work in an environment without them.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from hmp_project import explore
from hmp_project.cli.taxa import SPECIES_CLUSTER
from hmp_project.entropy import params


def _numbers(text: str, kind: type) -> list:
    return [kind(x) for x in text.split()]


def _inputs(parser: argparse.ArgumentParser, *, spike: bool = True) -> None:
    parser.add_argument("--alleles", type=Path, required=True, metavar="TSV")
    if spike:
        parser.add_argument("--spiked", type=Path, metavar="TSV", help="alleles-spiked.tsv")
        parser.add_argument("--labels", type=Path, metavar="TSV", help="spike-labels.tsv")
    parser.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    parser.add_argument("--samples", type=Path, required=True, metavar="TSV")
    parser.add_argument("--filter-summary", type=Path, required=True, metavar="TSV")
    parser.add_argument("--seed", type=int, default=params.SEED)


def _thresholds(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--min-reads", type=int, default=params.MIN_READS)
    parser.add_argument("--min-samples", type=int, default=params.MIN_SAMPLES)
    parser.add_argument("--n-match", type=int, default=params.N_MATCH)
    parser.add_argument("--n-rep", type=int, default=params.N_REP)
    parser.add_argument("--n-perm", type=int, default=params.N_PERM)


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser("entropy", help="entropy tables and the H1 and H2 tests")
    sub = parser.add_subparsers(dest="entropy_command", required=True)

    p = sub.add_parser("tables", help="per-locus and per-sample-locus entropy")
    _inputs(p)
    _thresholds(p)
    p.add_argument("--out-locus", type=Path, default=Path("locus-entropy.tsv"))
    p.add_argument("--out-sample", type=Path, default=Path("sample-locus-entropy.tsv"))
    p.add_argument("--out-depth-match", type=Path, default=Path("depth-match.tsv"))
    p.add_argument(
        "--genome-taxa",
        type=Path,
        metavar="TSV",
        help="genome-taxa.tsv; scores every ladder cohort on the ladder species' loci",
    )
    p.add_argument("--ladder-species", default=params.LADDER_SPECIES)
    p.set_defaults(handler=run_tables)

    p = sub.add_parser("stutter", help="the stutter profile")
    _inputs(p, spike=False)
    p.add_argument("--min-reads", type=int, default=params.MIN_READS)
    p.add_argument("--min-locus-samples", type=int, default=params.STUTTER_MIN_LOCUS_SAMPLES)
    p.add_argument(
        "--leave-one-out",
        action="store_true",
        help="also fit the profile once without each clone",
    )
    p.add_argument("--out", type=Path, default=Path("stutter-profile.tsv"))
    p.set_defaults(handler=run_stutter)

    p = sub.add_parser("hypotheses", help="the H1 and H2 tables")
    _inputs(p)
    _thresholds(p)
    p.add_argument("--locus-table", type=Path, required=True, metavar="TSV")
    p.add_argument("--stutter-profile", type=Path, required=True, metavar="TSV")
    p.add_argument("--concentration", type=Path, required=True, metavar="TSV")
    p.add_argument(
        "--thin-fractions",
        type=lambda t: _numbers(t, float),
        default=list(params.THIN_FRACTIONS),
        help="space-separated",
    )
    p.add_argument("--n-sim", type=int, default=200, help="clones per stutter-null cell")
    p.add_argument("--out-h1", type=Path, default=Path("h1.tsv"))
    p.add_argument("--out-h2", type=Path, default=Path("h2.tsv"))
    p.add_argument("--out-h2-pcoa", type=Path, default=Path("h2-pcoa.tsv"))
    p.set_defaults(handler=run_hypotheses)

    p = sub.add_parser("sensitivity", help="the H1 headline across the sensitivity grid")
    _inputs(p)
    _thresholds(p)
    p.add_argument(
        "--grid-min-reads",
        type=lambda t: _numbers(t, int),
        default=list(params.SENSITIVITY_MIN_READS),
        help="space-separated",
    )
    p.add_argument(
        "--grid-min-samples",
        type=lambda t: _numbers(t, int),
        default=list(params.SENSITIVITY_MIN_SAMPLES),
        help="space-separated",
    )
    p.add_argument("--out", type=Path, default=Path("sensitivity.tsv"))
    p.set_defaults(handler=run_sensitivity)

    p = sub.add_parser("ladder", help="the real-read mixing ladder table")
    p.add_argument("--locus-entropy", type=Path, required=True, metavar="TSV")
    p.add_argument("--n-boot", type=int, default=params.LADDER_N_BOOT)
    p.add_argument(
        "--n-perm",
        type=int,
        default=params.N_PERM,
        help="permutations behind the locus table's p_perm (caps the combined p)",
    )
    p.add_argument("--seed", type=int, default=params.SEED)
    p.add_argument("--out", type=Path, default=Path("ladder.tsv"))
    p.set_defaults(handler=run_ladder)

    p = sub.add_parser("subjects", help="HMP within- against between-subject test")
    p.add_argument("--alleles", type=Path, required=True, metavar="TSV")
    p.add_argument("--samples", type=Path, required=True, metavar="TSV")
    p.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    p.add_argument("--filter-summary", type=Path, required=True, metavar="TSV")
    p.add_argument("--min-reads", type=int, default=params.MIN_READS)
    p.add_argument("--n-perm", type=int, default=params.N_PERM, help="per pair and locus")
    p.add_argument(
        "--n-subject-perm",
        type=int,
        default=params.SUBJECT_N_PERM,
        help="subject-label shuffles",
    )
    p.add_argument("--seed", type=int, default=params.SEED)
    p.add_argument("--sites", nargs="+", help="default: every HMP site present")
    p.add_argument("--bin-stutter", action="store_true")
    p.add_argument("--out-pairs", type=Path, default=Path("subjects-pairs.tsv"))
    p.add_argument("--out", type=Path, default=Path("subjects.tsv"))
    p.set_defaults(handler=run_subjects)

    p = sub.add_parser(
        "explore", help="exploratory TR comparison of contaminant and genuine loci (no claim)"
    )
    explore.add_arguments(p)
    p.set_defaults(handler=explore.run)

    p = sub.add_parser("premise", help="the premise gate (G2)")
    p.add_argument("--alleles", type=Path, required=True, metavar="TSV")
    p.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    p.add_argument("--taxa", type=Path, required=True, metavar="TSV", help="genome-taxa.tsv")
    p.add_argument("--samples", type=Path, required=True, metavar="TSV")
    p.add_argument("--control-alleles", type=Path, metavar="TSV", help="pseudo-sample alleles")
    p.add_argument(
        "--control-groups", type=Path, metavar="TSV", help="sample, control_group of each one"
    )
    p.add_argument("--control-species", default="Salmonella bongori")
    p.add_argument("-L", "--n-loci", type=int, default=params.PREMISE_L)
    p.add_argument("-R", "--n-draws", type=int, default=params.PREMISE_R)
    p.add_argument("--min-samples", type=int, default=params.PREMISE_MIN_SAMPLES)
    p.add_argument("--n-perm", type=int, default=params.PREMISE_N_PERM)
    p.add_argument("--n-boot", type=int, default=params.PREMISE_N_BOOT)
    p.add_argument("--seed", type=int, default=params.PREMISE_SEED)
    p.add_argument("--alpha", type=float, default=params.PREMISE_ALPHA)
    p.add_argument("--min-cohorts", type=int, default=params.PREMISE_MIN_COHORTS)
    p.add_argument("--pass-share", type=float, default=params.PREMISE_PASS_SHARE)
    p.add_argument("--out-samples", type=Path, default=Path("premise-samples.tsv"))
    p.add_argument("--out-cohorts", type=Path, default=Path("premise-cohorts.tsv"))
    p.add_argument("--out-gate", type=Path, default=Path("premise-gate.tsv"))
    p.set_defaults(handler=run_premise)


def _load(args: argparse.Namespace, *, match_depth: bool = True):
    """The samples and the panel's selected loci. With ``match_depth`` the ``clone:`` samples
    are thinned to the HMP fragment depth once here, so every table sees the thinned data;
    the depth-match rows are returned as the third value."""
    from hmp_project.entropy import tables

    spiked, labels = getattr(args, "spiked", None), getattr(args, "labels", None)
    if bool(spiked) != bool(labels):
        raise SystemExit("--spiked and --labels go together")
    try:
        samples = tables.load_samples(
            args.alleles, args.samples, args.filter_summary, spiked, labels
        )
        everything = tables.read_panel(args.panel)
        matching: list[dict] = []
        if match_depth:
            samples, matching = tables.depth_match(
                samples, everything, min_reads=args.min_reads, seed=args.seed
            )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    return tables.restrict(samples, everything), tables.selected_loci(everything), matching


def _options(args: argparse.Namespace) -> dict:
    return {
        "min_reads": args.min_reads,
        "min_samples": args.min_samples,
        "n_match": args.n_match,
        "n_rep": args.n_rep,
        "n_perm": args.n_perm,
    }


def run_tables(args: argparse.Namespace) -> None:
    import numpy as np

    from hmp_project.entropy import tables

    samples, panel, matching = _load(args)
    rng = np.random.default_rng(args.seed)
    options = _options(args)
    keep = (
        tables.ladder_loci(args.panel, args.genome_taxa, args.ladder_species)
        if args.genome_taxa
        else None
    )
    rows = tables.locus_table(samples, panel, rng=rng, ladder_loci=keep, **options)
    rows += tables.locus_table(
        samples, panel, bin_stutter=True, rng=rng, ladder_loci=keep, **options
    )
    n = tables.write_tsv(args.out_locus, tables.LOCUS_COLUMNS, rows)
    motifs = {locus: info.motif_length for locus, info in panel.items()}
    m = tables.write_tsv(
        args.out_sample,
        tables.SAMPLE_LOCUS_COLUMNS,
        tables.sample_locus_table(samples, motifs),
    )
    k = tables.write_tsv(args.out_depth_match, tables.DEPTH_MATCH_COLUMNS, matching)
    print(
        f"{n} locus rows -> {args.out_locus}; {m} sample-locus rows -> {args.out_sample}; "
        f"{k} depth-matched clone samples -> {args.out_depth_match}"
    )


def run_stutter(args: argparse.Namespace) -> None:
    from hmp_project.entropy import stutter, tables

    samples, panel, _ = _load(args, match_depth=False)
    loci = {s.name: s.loci for s in samples}
    meta = tables.read_sample_table(args.samples)
    kwargs = {"min_locus_samples": args.min_locus_samples, "min_reads": args.min_reads}
    try:
        if args.leave_one_out:
            profiles = stutter.build_clone_profiles(loci, meta, panel, **kwargs)
        else:
            profiles = {stutter.NONE: stutter.build_stutter_profile(loci, meta, panel, **kwargs)}
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = stutter.write_profiles(args.out, profiles)
    print(
        f"{profiles[stutter.NONE].n_informative} informative locus-samples, "
        f"{len(profiles)} fits, {n} rows -> {args.out}"
    )


def _concentration(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as f:
        return {row["run"]: row for row in csv.DictReader(f, delimiter="\t")}


def run_hypotheses(args: argparse.Namespace) -> None:
    import numpy as np

    from hmp_project.entropy import analysis, stutter, tables

    samples, panel, _ = _load(args)
    meta = tables.read_sample_table(args.samples)
    profiles = stutter.read_profiles(args.stutter_profile)
    clone_of = stutter.clone_labels(meta, stutter.select_clone_locus_samples(meta, panel))
    rng = np.random.default_rng(args.seed)
    h1 = analysis.h1_rows(
        analysis.read_locus_table(args.locus_table),
        samples,
        panel,
        profiles,
        meta,
        _concentration(args.concentration),
        clone_of=clone_of,
        fractions=args.thin_fractions,
        options=_options(args),
        n_sim=args.n_sim,
        rng=rng,
    )
    h2, h2_pcoa = analysis.h2_rows(
        samples, panel, meta, min_reads=args.min_reads, n_perm=args.n_perm, rng=rng
    )
    n1 = analysis.write_rows(args.out_h1, analysis.H1_COLUMNS, h1)
    n2 = analysis.write_rows(args.out_h2, analysis.H2_COLUMNS, h2)
    n3 = analysis.write_rows(args.out_h2_pcoa, analysis.H2_PCOA_COLUMNS, h2_pcoa)
    print(
        f"{n1} H1 rows -> {args.out_h1}; {n2} H2 rows -> {args.out_h2}; "
        f"{n3} H2 PCoA rows -> {args.out_h2_pcoa}"
    )


def run_sensitivity(args: argparse.Namespace) -> None:
    import numpy as np

    from hmp_project.entropy import analysis

    samples, panel, _ = _load(args)
    rows = analysis.sensitivity_rows(
        samples,
        panel,
        min_reads=args.grid_min_reads,
        min_samples=args.grid_min_samples,
        options=_options(args),
        rng=np.random.default_rng(args.seed),
    )
    n = analysis.write_rows(args.out, analysis.SENSITIVITY_COLUMNS, rows)
    print(f"{n} sensitivity rows -> {args.out}")


def run_ladder(args: argparse.Namespace) -> None:
    from hmp_project.entropy import ladder

    ladder.run(args)


def run_subjects(args: argparse.Namespace) -> None:
    from hmp_project.entropy import subjects

    subjects.run(args)


def _tsv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run_premise(args: argparse.Namespace) -> None:
    from hmp_project.entropy import premise, tables

    if bool(args.control_alleles) != bool(args.control_groups):
        raise SystemExit("--control-alleles and --control-groups go together")
    options = premise.Options(
        n_loci=args.n_loci,
        n_draws=args.n_draws,
        min_samples=args.min_samples,
        n_perm=args.n_perm,
        n_boot=args.n_boot,
        seed=args.seed,
        alpha=args.alpha,
        min_cohorts=args.min_cohorts,
        pass_share=args.pass_share,
    )
    try:
        species = {r["genome"]: r[SPECIES_CLUSTER] for r in _tsv_rows(args.taxa)}
        species_loci, excluded = premise.assign_loci(_tsv_rows(args.panel), species)
        method_samples = method_groups = None
        if args.control_alleles:
            pseudo = tables.read_alleles(args.control_alleles)
            method_samples = {k: dict(v) for k, v in pseudo.items()}
            groups = _tsv_rows(args.control_groups)
            method_groups = {r["sample"]: r["control_group"] for r in groups}
        results, gate = premise.run_gate(
            samples={k: dict(v) for k, v in tables.read_alleles(args.alleles).items()},
            meta=tables.read_sample_table(args.samples),
            species_loci=species_loci,
            method_samples=method_samples,
            method_groups=method_groups,
            control_species=args.control_species,
            options=options,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    premise.write_outputs(
        results,
        gate,
        excluded,
        options,
        out_samples=args.out_samples,
        out_cohorts=args.out_cohorts,
        out_gate=args.out_gate,
    )
    print(
        f"G2 {gate.verdict}: {gate.n_significant} of {gate.n_evaluable} evaluable cohorts "
        f"significant, controls {gate.controls}; {excluded} multi-species loci excluded"
    )
