"""``figures``: the pilot presentation's figures from the published result tables.

Reads ``entropy/h1.tsv``, ``entropy/locus-entropy.tsv``, ``entropy/h2.tsv``,
``entropy/h2-pcoa.tsv`` and ``classify/scores.tsv`` under ``--results`` and writes, per
figure, ``<name>.png`` (300 dpi), ``<name>.svg`` (both transparent) and ``<name>.tsv`` (the
plotted values) to ``--out``. A figure whose inputs are missing or empty is skipped with a
printed reason. matplotlib is imported when the command runs, so the other subcommands work
in an environment without it.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable
from pathlib import Path

import pandas as pd

from hmp_project.entropy.params import MIN_SAMPLES

H1 = Path("entropy/h1.tsv")
LOCUS = Path("entropy/locus-entropy.tsv")
H2 = Path("entropy/h2.tsv")
H2_PCOA = Path("entropy/h2-pcoa.tsv")
SCORES = Path("classify/scores.tsv")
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


def add_parser(commands: argparse._SubParsersAction) -> None:
    p = commands.add_parser("figures", help="build the presentation figures from result tables")
    p.add_argument("--results", type=Path, default=Path("results"), metavar="DIR")
    p.add_argument("--out", type=Path, default=Path("results/figures"), metavar="DIR")
    p.add_argument("--min-samples", type=int, default=MIN_SAMPLES)
    p.set_defaults(handler=run)


def _read(path: Path, columns: set[str]) -> tuple[pd.DataFrame | None, str]:
    if not path.is_file():
        return None, f"{path} is missing"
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
