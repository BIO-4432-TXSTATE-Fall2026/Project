"""``classify``: the contaminant classifier, the decontam inputs and the comparisons.

Subcommands, reading the entropy stage's tables:

- ``features``: ``features.tsv``, one row per cohort and locus, from ``locus-entropy.tsv``,
  ``sample-locus-entropy.tsv``, ``stutter-profile.tsv``, the panel, ``samples.tsv`` and
  ``spike-labels.tsv``.
- ``train``: ``cv.tsv``, ``scores.tsv``, ``shap.tsv``, ``shap-summary.tsv``,
  ``genus-calls.tsv`` and ``ablation.tsv`` in ``--out-dir``, from ``features.tsv``.
- ``abundance``: ``salter-abundance.tsv`` (fragments per Salter run and genus) and
  ``salter-concentration-used.tsv``, the decontam inputs.
- ``compare``: ``baseline.tsv``, decontam's calls and ours against the Salter truth.
- ``transfer``: ``transfer.tsv``, the HMP genus scores against Gihawi's labels.

Defaults are the pre-registered values in :mod:`hmp_project.classify.params`. Every subcommand
takes ``--seed``; ``abundance``, ``compare`` and ``transfer`` are deterministic and ignore it.
numpy, scikit-learn, LightGBM and SHAP are imported when a subcommand runs, so the other
subcommands work in an environment without them.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from hmp_project.classify import params


def _seed(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--seed", type=int, default=params.SEED)


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser("classify", help="the contaminant classifier and its baselines")
    sub = parser.add_subparsers(dest="classify_command", required=True)

    p = sub.add_parser("features", help="the per-cohort, per-locus feature table")
    p.add_argument("--locus-table", type=Path, required=True, metavar="TSV")
    p.add_argument("--sample-table", type=Path, required=True, metavar="TSV")
    p.add_argument("--stutter-profile", type=Path, required=True, metavar="TSV")
    p.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    p.add_argument("--samples", type=Path, required=True, metavar="TSV")
    p.add_argument("--labels", type=Path, required=True, metavar="TSV", help="spike-labels.tsv")
    p.add_argument("--n-sim", type=int, default=params.N_SIM, help="clones per stutter-null cell")
    _seed(p)
    p.add_argument("--out", type=Path, default=Path("features.tsv"))
    p.set_defaults(handler=run_features)

    p = sub.add_parser("train", help="cross-validated models, scores, SHAP and genus calls")
    p.add_argument("--features", type=Path, required=True, metavar="TSV")
    p.add_argument("--n-boot", type=int, default=params.N_BOOT)
    p.add_argument("--min-rows-per-class", type=int, default=params.MIN_ROWS_PER_CLASS)
    p.add_argument("--min-genera-per-class", type=int, default=params.MIN_GENERA_PER_CLASS)
    p.add_argument("--loci", choices=params.LOCI_CHOICES, default=params.LOCI)
    _seed(p)
    p.add_argument("--out-dir", type=Path, default=Path("."))
    p.set_defaults(handler=run_train)

    p = sub.add_parser("abundance", help="the Salter genus abundance matrix for decontam")
    p.add_argument("--alleles", type=Path, required=True, metavar="TSV")
    p.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    p.add_argument("--samples", type=Path, required=True, metavar="TSV")
    p.add_argument("--concentration", type=Path, required=True, metavar="TSV")
    _seed(p)
    p.add_argument("--out-abundance", type=Path, default=Path("salter-abundance.tsv"))
    p.add_argument("--out-concentration", type=Path, default=Path("salter-concentration-used.tsv"))
    p.set_defaults(handler=run_abundance)

    p = sub.add_parser("compare", help="decontam against the classifier on Salter genera")
    p.add_argument("--decontam", type=Path, required=True, metavar="TSV", help="decontam.tsv")
    p.add_argument("--genus-calls", type=Path, required=True, metavar="TSV")
    p.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    _seed(p)
    p.add_argument("--out", type=Path, default=Path("baseline.tsv"))
    p.set_defaults(handler=run_compare)

    p = sub.add_parser("transfer", help="HMP genus scores against Gihawi's labels")
    p.add_argument("--genus-calls", type=Path, required=True, metavar="TSV")
    p.add_argument("--gihawi", type=Path, required=True, metavar="TSV", help="gihawi-labels.tsv")
    _seed(p)
    p.add_argument("--out", type=Path, default=Path("transfer.tsv"))
    p.set_defaults(handler=run_transfer)


def run_features(args: argparse.Namespace) -> None:
    import numpy as np

    from hmp_project.classify import features
    from hmp_project.entropy import analysis, stutter, tables

    try:
        rows = features.build_features(
            analysis.read_locus_table(args.locus_table),
            features.read_sample_locus_table(args.sample_table),
            stutter.read_profile(args.stutter_profile),
            tables.selected_loci(tables.read_panel(args.panel)),
            tables.read_sample_table(args.samples),
            tables.read_labels(args.labels),
            features.read_intrinsics(args.panel),
            n_sim=args.n_sim,
            rng=np.random.default_rng(args.seed),
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = features.write_features(args.out, rows)
    print(f"{n} feature rows -> {args.out}")


def run_train(args: argparse.Namespace) -> None:
    from hmp_project.classify import features, model
    from hmp_project.entropy import tables

    try:
        result = model.train(
            features.read_features(args.features),
            seed=args.seed,
            n_boot=args.n_boot,
            min_rows_per_class=args.min_rows_per_class,
            min_genera_per_class=args.min_genera_per_class,
            loci=args.loci,
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    outputs = (
        ("cv.tsv", model.CV_COLUMNS, result.cv),
        ("scores.tsv", model.SCORE_COLUMNS, result.scores),
        ("shap.tsv", model.shap_columns(features.HEADLINE), result.shap),
        ("shap-summary.tsv", model.SHAP_SUMMARY_COLUMNS, result.shap_summary),
        ("genus-calls.tsv", model.CALL_COLUMNS, result.genus_calls),
        ("ablation.tsv", model.ABLATION_COLUMNS, result.ablation),
    )
    for name, columns, rows in outputs:
        tables.write_tsv(out / name, columns, rows)
    print(f"headline model: {result.headline}; {len(result.scores)} rows scored -> {out}")


def run_abundance(args: argparse.Namespace) -> None:
    from hmp_project.classify import decontam
    from hmp_project.entropy import tables

    try:
        genera, matrix, used, dropped = decontam.abundance(
            args.alleles, tables.read_panel(args.panel), args.samples, args.concentration
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = decontam.write_abundance(args.out_abundance, genera, matrix, dropped)
    tables.write_tsv(args.out_concentration, decontam.CONCENTRATION_COLUMNS, used)
    print(
        f"{n} runs x {len(genera)} genera -> {args.out_abundance}; "
        f"{len(dropped)} runs dropped without input_cells"
    )


def run_compare(args: argparse.Namespace) -> None:
    from hmp_project.classify import decontam
    from hmp_project.entropy import tables

    try:
        rows = decontam.compare(
            args.decontam,
            args.genus_calls,
            tables.selected_loci(tables.read_panel(args.panel)),
        )
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = tables.write_tsv(args.out, decontam.BASELINE_COLUMNS, rows)
    print(f"{n} baseline rows -> {args.out}")


def run_transfer(args: argparse.Namespace) -> None:
    from hmp_project.classify import transfer
    from hmp_project.entropy import tables

    try:
        rows = transfer.transfer(args.genus_calls, args.gihawi)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    n = tables.write_tsv(args.out, transfer.COLUMNS, rows)
    print(f"{n} transfer rows -> {args.out}")
