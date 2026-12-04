"""``entropy explore``: an exploratory comparison of the tandem repeats of contaminant and
non-contaminant taxa.

**This is exploratory and confounded, and it never feeds a claim.** Depth, genus and source
all differ between the classes, and the contaminant labels come from simulated spike-ins and
from shallow Salter runs. Nothing here is a test of the protocol's hypotheses; it is for
looking at how allele entropy goes with tract length and the other locus features.

Every data layer is used and each is kept as its own ``source``, never pooled across sources:
``panel`` (kit against target loci), ``isolate`` (``clone:`` cohorts), ``salter``
(``salter:<kit>`` cohorts), ``hmp`` (``hmp:<site>`` cohorts) and ``spike`` (simulated, so
``by_construction`` is 1). A source whose inputs are missing is skipped with a printed reason.

Outputs, in ``--out-dir``:

- ``explore-panel.tsv`` (:mod:`hmp_project.explore.panel`);
- ``explore-points.tsv`` (:mod:`hmp_project.explore.points`);
- ``explore-contrasts.tsv`` and ``explore-mi.tsv`` (:mod:`hmp_project.explore.summary`).

The heavy imports happen when :func:`run` is called.
"""

from __future__ import annotations

import argparse
from pathlib import Path

#: The ``class`` of the conditional rows of ``explore-mi.tsv``: I(entropy; class | length bin).
CONDITIONAL = "conditional_on_length_bin"
DEFAULT_SEED = 1
DEFAULT_N_BOOT = 500
DEFAULT_MI_BINS = 8
DEFAULT_MAX_POINTS = 5000


def add_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--panel", type=Path, required=True, metavar="TSV", help="tr-panel.tsv")
    parser.add_argument(
        "--sample-locus-entropy", type=Path, metavar="TSV", help="sample-locus-entropy.tsv"
    )
    parser.add_argument("--samples", type=Path, metavar="TSV", help="samples.tsv")
    parser.add_argument("--spike-labels", type=Path, metavar="TSV", help="spike-labels.tsv")
    parser.add_argument(
        "--stutter-profile",
        type=Path,
        metavar="TSV",
        help="stutter-profile.tsv; without it within_null and within_excess are NA",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    parser.add_argument("--n-boot", type=int, default=DEFAULT_N_BOOT)
    parser.add_argument("--mi-bins", type=int, default=DEFAULT_MI_BINS)
    parser.add_argument("--max-points-per-cohort", type=int, default=DEFAULT_MAX_POINTS)


def _points(args: argparse.Namespace, panel, features, profile) -> list[dict]:
    import numpy as np

    from hmp_project.entropy import tables
    from hmp_project.explore import points

    for name in ("sample_locus_entropy", "samples"):
        path = getattr(args, name)
        if path is None or not path.exists():
            print(f"skipped the point sources: --{name.replace('_', '-')} is missing")
            return []
    spike = {}
    if args.spike_labels is None or not args.spike_labels.exists():
        print("skipped source spike: --spike-labels is missing")
    else:
        spike = tables.read_labels(args.spike_labels)
    meta = tables.read_sample_table(args.samples)
    rows = points.point_rows(
        points.read_sample_locus(args.sample_locus_entropy), panel, features, meta, spike
    )
    rows = points.cap_per_cohort(rows, args.max_points_per_cohort, args.seed)
    if profile is None:
        print("within_null is NA: --stutter-profile is missing")
    rng = np.random.default_rng([args.seed, 1])
    rows = points.add_within_null(rows, profile, rng=rng)
    for source in points.POINT_SOURCES:
        if not any(r["source"] == source for r in rows):
            print(f"skipped source {source}: no classed rows")
    return rows


def _contrast_frames(panel_rows: list[dict], point_rows: list[dict]):
    """``(source, positive rows, genuine rows, features, length field)`` per contrast."""
    from hmp_project.explore.panel import INTRINSIC_FEATURES

    features = (*INTRINSIC_FEATURES, "chao_shen_units", "within_excess")
    yield (
        "panel",
        [r for r in panel_rows if r["class"] == "contaminant"],
        [r for r in panel_rows if r["class"] == "genuine"],
        INTRINSIC_FEATURES,
        "rep_length",
    )
    genuine = [r for r in point_rows if r["source"] == "hmp" and r["class"] == "genuine"]
    for source in ("isolate", "salter", "spike"):
        positive = [r for r in point_rows if r["source"] == source]
        if positive and not genuine:
            print(f"no contrast for source {source}: no hmp genuine rows")
        yield source, positive, genuine, features, "modal_allele"


def run(args: argparse.Namespace) -> None:
    import numpy as np

    from hmp_project.entropy import stutter, tables
    from hmp_project.explore import panel as panel_module
    from hmp_project.explore import points as points_module
    from hmp_project.explore import summary

    panel = tables.read_panel(args.panel)
    features = panel_module.panel_features(args.panel)
    panel_rows = panel_module.panel_rows(panel, features)
    profile = None
    if args.stutter_profile is not None and args.stutter_profile.exists():
        profile = stutter.read_profile(args.stutter_profile)
    point_rows = _points(args, panel, features, profile)

    rng = np.random.default_rng([args.seed, 2])
    contrasts, mi = [], []
    for source, positive, genuine, names, length_field in _contrast_frames(panel_rows, point_rows):
        if not positive or not genuine:
            continue
        contrasts += summary.contrast_rows(
            source, positive, genuine, names, length_field, n_boot=args.n_boot, rng=rng
        )
        if source != "panel":
            mi += summary.conditional_rows(
                source, positive, genuine, length_field, n_bins=args.mi_bins
            )
    mi_inputs = [("panel", panel_rows, panel_module.INTRINSIC_FEATURES)]
    point_features = (*panel_module.INTRINSIC_FEATURES, "chao_shen_units", "within_excess")
    for source in points_module.POINT_SOURCES:
        rows = [r for r in point_rows if r["source"] == source]
        if rows:
            mi_inputs.append((source, rows, point_features))
    mi_pairs = []
    for source, rows, names in mi_inputs:
        mi_pairs += summary.mi_rows(source, rows, names, n_bins=args.mi_bins)

    args.out_dir.mkdir(parents=True, exist_ok=True)
    out = args.out_dir
    tables.write_tsv(out / "explore-panel.tsv", panel_module.COLUMNS, panel_rows)
    tables.write_tsv(out / "explore-points.tsv", points_module.COLUMNS, point_rows)
    tables.write_tsv(out / "explore-contrasts.tsv", summary.CONTRAST_COLUMNS, contrasts)
    tables.write_tsv(out / "explore-mi.tsv", summary.MI_COLUMNS, mi_pairs + mi)
    print(
        f"wrote {len(panel_rows)} panel loci, {len(point_rows)} points, "
        f"{len(contrasts)} contrasts and {len(mi_pairs) + len(mi)} MI rows to {out}"
    )
