"""``figures``: the pilot presentation's figures from the published result tables.

Reads ``entropy/h1.tsv``, ``entropy/locus-entropy.tsv``, ``entropy/h2.tsv``,
``entropy/h2-pcoa.tsv``, ``classify/scores.tsv``, ``ladder/ladder.tsv``,
``entropy/subjects.tsv``, ``entropy/subjects-pairs.tsv`` and the ``entropy/explore-*.tsv``
tables under ``--results`` and writes, per figure, ``<name>.png`` (300 dpi), ``<name>.svg``
(both transparent) and ``<name>.tsv`` (the plotted values) to ``--out``.
A figure whose inputs are missing or empty is skipped with a printed reason.
matplotlib is imported when the command runs, so the other subcommands work in
an environment without it.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

from hmp_project.entropy.params import LADDER_MIN_EXCESS, LADDER_MIN_INFORMATIVE, MIN_SAMPLES

if TYPE_CHECKING:
    import pandas as pd

H1 = Path("entropy/h1.tsv")
LOCUS = Path("entropy/locus-entropy.tsv")
H2 = Path("entropy/h2.tsv")
H2_PCOA = Path("entropy/h2-pcoa.tsv")
SCORES = Path("classify/scores.tsv")
LADDER = Path("ladder/ladder.tsv")
SUBJECTS = Path("entropy/subjects.tsv")
SUBJECTS_PAIRS = Path("entropy/subjects-pairs.tsv")
EXPLORE_PANEL = Path("entropy/explore-panel.tsv")
EXPLORE_POINTS = Path("entropy/explore-points.tsv")
EXPLORE_CONTRASTS = Path("entropy/explore-contrasts.tsv")
EXPLORE_MI = Path("entropy/explore-mi.tsv")
LADDER_ALPHA = 0.05
H2_TEST = "hmp_target_by_center"

H1_COLUMNS = {
    "analysis",
    "loci",
    "metric",
    "other",
    "cohort",
    "genus",
    "fraction",
    "median_genuine",
    "median_other",
}
LOCUS_COLUMNS = {"cohort", "genus", "role", "shared", "n_samples", "jsd_excess"}
H2_COLUMNS = {"test", "n", "r2", "p"}
H2_PCOA_COLUMNS = {"test", "sample", "group", "stratum", "pc1", "pc2", "pc1_share", "pc2_share"}
SCORE_COLUMNS = {"cohort", "genus", "split", "label", "score_gb"}
LADDER_COLUMNS = {
    "analysis", "arm", "arm_b", "depth", "loci", "binned", "median_jsd_excess",
    "median_informative_excess", "n_informative", "frac_p05", "p_acat", "auc", "auc_lo", "auc_hi",
}  # fmt: skip
SUBJECTS_COLUMNS = {"site", "genus", "metric", "loci", "auc", "p_subject_perm", "q"}
SUBJECTS_PAIRS_COLUMNS = {"site", "genus", "sample_a", "sample_b", "same_subject", "jsd"}
PANEL_COLUMNS = {"class", "rep_length", "motif_length", "purity", "rep_over_motif", "motif_gc"}
POINTS_COLUMNS = {
    "source", "class", "by_construction", "modal_allele", "rep_length", "chao_shen_units",
    "within_null",
}  # fmt: skip
CONTRASTS_COLUMNS = {"source", "feature", "stratum", "auc", "auc_lo", "auc_hi"}
MI_COLUMNS = {"source", "class", "feature_a", "feature_b", "nmi", "n"}
FEATURE_NAMES = {
    "rep_length": "Repeat length (bp)",
    "motif_length": "Motif length (bp)",
    "purity": "Purity",
    "rep_over_motif": "Repeat length / motif length",
    "motif_gc": "Motif GC",
}


def add_parser(commands: argparse._SubParsersAction) -> None:
    p = commands.add_parser("figures", help="build the presentation figures from result tables")
    p.add_argument("--results", type=Path, default=Path("results"), metavar="DIR")
    p.add_argument("--out", type=Path, default=Path("results/figures"), metavar="DIR")
    p.add_argument("--min-samples", type=int, default=MIN_SAMPLES)
    p.add_argument(
        "--ladder-alpha",
        type=float,
        default=LADDER_ALPHA,
        help="p_acat threshold of the ladder's candidate detection limit",
    )
    p.add_argument(
        "--ladder-min-informative",
        type=int,
        default=LADDER_MIN_INFORMATIVE,
        help="informative loci that per_host and shared_mix need for a ladder candidate",
    )
    p.add_argument(
        "--ladder-min-excess",
        type=float,
        default=LADDER_MIN_EXCESS,
        help="median informative JSD excess an arm must exceed to count as rejected",
    )
    p.set_defaults(handler=run)


def _read(path: Path, columns: set[str]) -> tuple[pd.DataFrame | None, str]:
    if not path.is_file():
        return None, f"{path} is missing"
    import pandas as pd

    table = pd.read_csv(path, sep="\t", na_values=["NA"], low_memory=False)
    if table.empty:
        return None, f"{path} is empty"
    missing = columns - set(table.columns)
    if missing:
        return None, f"{path} lacks columns {sorted(missing)}"
    return table, ""


def run(args: argparse.Namespace) -> None:
    from hmp_project.figures import data, plots

    h1, h1_why = _read(args.results / H1, H1_COLUMNS)
    locus, locus_why = _read(args.results / LOCUS, LOCUS_COLUMNS)
    poly_why = locus_why or ("" if "poly_status" in locus else f"{LOCUS} lacks poly_status")
    scores, scores_why = _read(args.results / SCORES, SCORE_COLUMNS)
    h2, h2_why = _read(args.results / H2, H2_COLUMNS)
    pcoa, pcoa_why = _read(args.results / H2_PCOA, H2_PCOA_COLUMNS)
    ladder, ladder_why = _read(args.results / LADDER, LADDER_COLUMNS)
    subjects, subjects_why = _read(args.results / SUBJECTS, SUBJECTS_COLUMNS)
    pairs, pairs_why = _read(args.results / SUBJECTS_PAIRS, SUBJECTS_PAIRS_COLUMNS)
    panel, panel_why = _read(args.results / EXPLORE_PANEL, PANEL_COLUMNS)
    points, points_why = _read(args.results / EXPLORE_POINTS, POINTS_COLUMNS)
    contrasts, contrasts_why = _read(args.results / EXPLORE_CONTRASTS, CONTRASTS_COLUMNS)
    mi, mi_why = _read(args.results / EXPLORE_MI, MI_COLUMNS)
    m = args.min_samples

    def bars(frame: pd.DataFrame, decimals: int, threshold: float | None = None):
        return plots.hbars(frame, decimals, threshold), frame

    def depth():
        frame = data.h1_depth(h1)
        return plots.draw_h1_depth(frame), frame

    def classifier():
        frame, threshold = data.classifier(scores)
        fig, table = bars(frame, 2, threshold)
        return fig, table.assign(threshold=threshold)

    def pcoa_figure():
        frame = data.h2_pcoa(pcoa, h2, H2_TEST)
        return (plots.draw_pcoa(frame) if not frame.empty else plots.plt.figure()), frame

    def blank(frame: pd.DataFrame, draw: Callable):
        return (draw(frame) if not frame.empty else plots.plt.figure()), frame

    def ladder_figure():
        rows = data.ladder_rows(ladder)
        if rows.empty:
            return plots.plt.figure(), rows
        candidate = data.candidate_limit(
            rows, args.ladder_alpha, args.ladder_min_informative, args.ladder_min_excess
        )
        fig = plots.draw_ladder(
            rows, data.ladder_background(rows), candidate, args.ladder_min_excess
        )
        out = rows.assign(
            candidate_depth=candidate,
            alpha=args.ladder_alpha,
            min_informative=args.ladder_min_informative,
            min_excess=args.ladder_min_excess,
        )
        return fig, out

    def subjects_figure():
        return blank(data.subjects_pairs(pairs, subjects), plots.draw_subjects)

    def length_figure(column: str, label: str):
        frame = data.entropy_by_length(points, column)
        return blank(frame, lambda f: plots.draw_entropy_by_length(f, label))

    def ecdf_figure():
        return blank(data.panel_ecdf(panel), lambda f: plots.draw_panel_ecdf(f, FEATURE_NAMES))

    def nmi_figure():
        cells, _ = data.nmi_matrices(mi)
        fig, _ = blank(cells, plots.draw_nmi)
        return fig, data.nmi_figure_table(mi)

    # (name, inputs missing reason, builder)
    jobs: list[tuple[str, str, Callable[[], tuple]]] = [
        ("h1-clone", h1_why, lambda: bars(data.h1_clone(h1), 2)),
        (
            "h1-isolates",
            h1_why or poly_why,
            lambda: bars(data.h1_isolates(h1, locus, m), 2),
        ),
        ("h1-depth", h1_why, depth),
        ("simulated", locus_why, lambda: bars(data.simulated(locus, m), 3)),
        ("classifier", scores_why, classifier),
        ("h2-pcoa", h2_why or pcoa_why, pcoa_figure),
        ("ladder", ladder_why, ladder_figure),
        ("subjects", subjects_why or pairs_why, subjects_figure),
        (
            "explore-entropy-length",
            points_why,
            lambda: length_figure("rep_length", "Repeat length (bp)"),
        ),
        (
            "explore-entropy-allele",
            points_why,
            lambda: length_figure("modal_allele", "Modal allele (bp)"),
        ),
        ("explore-panel", panel_why, ecdf_figure),
        ("explore-nmi", mi_why, nmi_figure),
        (
            "explore-auc",
            contrasts_why,
            lambda: blank(data.forest_rows(contrasts), plots.draw_forest),
        ),
    ]
    args.out.mkdir(parents=True, exist_ok=True)
    for name, why, build in jobs:
        if not why:
            fig, frame = build()
            if frame.empty:
                why = "no rows to plot"
                plots.plt.close(fig)
        if why:
            print(f"skip {name}: {why}")
            continue
        out = frame.copy()
        if "label" in out:
            out["label"] = out["label"].map(plots.plain)
        out.to_csv(args.out / f"{name}.tsv", sep="\t", index=False)
        for path in plots.save(fig, args.out, name):
            print(f"wrote {path}")
