"""matplotlib drawing for the presentation figures.

Each ``draw_*`` function takes a frame from :mod:`hmp_project.figures.data` and returns a
:class:`~matplotlib.figure.Figure` of the slide size. :func:`save` writes a PNG (300 dpi) and
an SVG, both with a transparent background.
"""

from __future__ import annotations

import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib import font_manager
from matplotlib.figure import Figure

from hmp_project.figures.data import CLONE

SIZE = (5.4, 3.0)
PURPLE = "#9182B5"
PINK = "#DC93AB"
TEXT = "#263339"
MUTED = "#5F6B70"
AXIS = "#BFBFBF"
LABEL_SIZE = 11
KIND_COLORS = {"genuine": PURPLE, CLONE: PINK}

_ITALIC = re.compile(r"\*([^*]+)\*")


def mathtext(label: str) -> str:
    """Render ``*name*`` spans italic through mathtext, leaving the rest plain."""

    def italic(match: re.Match[str]) -> str:
        return r"$\it{" + match.group(1).replace(".", "{.}").replace(" ", r"\;") + "}$"

    return _ITALIC.sub(italic, label)


def plain(label: str) -> str:
    """The label without italic markers, for the value TSVs."""
    return label.replace("*", "")


def configure() -> None:
    """Set the deck's fonts and colors: Raleway when installed, else matplotlib's sans."""
    installed = {f.name for f in font_manager.fontManager.ttflist}
    families = (["Raleway"] if "Raleway" in installed else []) + ["DejaVu Sans"]
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": families,
            "mathtext.fontset": "custom",
            "mathtext.rm": families[0],
            "mathtext.it": f"{families[0]}:italic",
            "mathtext.default": "regular",
            "text.color": TEXT,
            "axes.labelcolor": TEXT,
            "xtick.color": TEXT,
            "ytick.color": TEXT,
            "font.size": LABEL_SIZE,
            "svg.fonttype": "none",
        }
    )


def _figure() -> tuple[Figure, plt.Axes]:
    configure()
    fig, ax = plt.subplots(figsize=SIZE, layout="constrained")
    fig.patch.set_alpha(0)
    ax.patch.set_alpha(0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return fig, ax


def _format(value: float, decimals: int) -> str:
    """``value`` to ``decimals`` places; a value that rounds to zero prints unsigned."""
    return f"{round(value, decimals) + 0.0:.{decimals}f}"


def hbars(bars: pd.DataFrame, decimals: int, threshold: float | None = None) -> Figure:
    """Horizontal bars, first row at the top, each labelled with its value."""
    fig, ax = _figure()
    n = len(bars)
    values = bars["value"].to_numpy(dtype=float)
    top = max(values.max(), threshold if threshold is not None and math.isfinite(threshold) else 0)
    low = min(values.min(), 0.0)
    span = (top - low) or 1.0
    hair = span * 0.004
    ys = list(range(n))
    widths = [v if abs(v) > hair else hair for v in values]
    colors = [KIND_COLORS[k] for k in bars["kind"]]
    ax.barh(ys, widths, color=colors, height=0.68)
    for y, v, w in zip(ys, values, widths, strict=True):
        ax.text(
            max(w, 0) + span * 0.015,
            y,
            _format(v, decimals),
            va="center",
            ha="left",
            fontsize=LABEL_SIZE,
            color=TEXT,
        )
    ax.set_yticks(ys, [mathtext(label) for label in bars["label"]], fontsize=LABEL_SIZE)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_xlim(low, top + span * 0.2)
    ax.xaxis.set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.spines["left"].set_color(AXIS)
    ax.spines["left"].set_linewidth(0.8)
    ax.tick_params(axis="y", length=0, pad=6)
    if threshold is not None and math.isfinite(threshold):
        ax.axvline(threshold, color=TEXT, linewidth=0.8, zorder=0)
        ax.text(
            threshold,
            -0.75,
            f"threshold {threshold:.2f}",
            ha="center",
            va="bottom",
            fontsize=9,
            color=TEXT,
            clip_on=False,
        )
    return fig


def draw_h1_depth(depth: pd.DataFrame) -> Figure:
    """Grouped columns per depth fraction: mouth genera beside *S. bongori*."""
    fig, ax = _figure()
    width = 0.36
    finite = depth[["genuine", "clone"]].to_numpy(dtype=float)
    top = float(finite[~pd.isna(finite)].max()) if (~pd.isna(finite)).any() else 1.0
    top = top or 1.0
    hair = top * 0.004
    for x, row in enumerate(depth.itertuples(index=False)):
        if pd.isna(row.genuine) or pd.isna(row.clone):
            ax.text(
                x, top * 0.04, "too few\nrepeats", ha="center", va="bottom", fontsize=9, color=MUTED
            )
            continue
        for offset, value, color in (
            (-width / 2, row.genuine, PURPLE),
            (width / 2, row.clone, PINK),
        ):
            ax.bar(x + offset, max(value, hair), width, color=color)
            ax.text(
                x + offset,
                max(value, hair) + top * 0.015,
                _format(value, 2),
                ha="center",
                va="bottom",
                fontsize=10,
                color=TEXT,
            )
    ax.set_xticks(
        range(len(depth)), [f"{f * 100:g}%" for f in depth["fraction"]], fontsize=LABEL_SIZE
    )
    ax.set_xlim(-0.6, len(depth) - 0.4)
    ax.set_ylim(0, top * 1.4)
    ax.yaxis.set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.tick_params(axis="x", length=0, pad=6)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=PURPLE, label="Mouth genera"),
        plt.Rectangle((0, 0), 1, 1, color=PINK, label=mathtext("*S. bongori*")),
    ]
    ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=10)
    return fig


CENTER_COLORS = [PURPLE, PINK, "#6BA5A0", "#E0B25C", "#7A9CC6", "#B58A6E", "#8C8C8C"]
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]


def draw_pcoa(points: pd.DataFrame) -> Figure:
    """PCoA scatter: colour by group, marker by stratum, with R\u00b2 and p annotated.

    The legends sit right of the axes inside the slide-sized canvas; the axes are not forced
    to equal aspect.
    """
    fig, ax = _figure()
    groups = sorted(points["group"].unique())
    strata = sorted(points["stratum"].unique())
    color = {g: CENTER_COLORS[i % len(CENTER_COLORS)] for i, g in enumerate(groups)}
    marker = {s: MARKERS[i % len(MARKERS)] for i, s in enumerate(strata)}
    for (g, s), part in points.groupby(["group", "stratum"]):
        ax.scatter(
            part["pc1"], part["pc2"], c=color[g], marker=marker[s], s=28, alpha=0.8,
            linewidths=0,
        )  # fmt: skip
    first = points.iloc[0]
    ax.set_xlabel(f"PCo1 ({first['pc1_share'] * 100:.0f}%)", fontsize=LABEL_SIZE)
    ax.set_ylabel(f"PCo2 ({first['pc2_share'] * 100:.0f}%)", fontsize=LABEL_SIZE)
    ax.tick_params(length=0, labelsize=9)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)
    p = first["p"]
    ax.set_title(
        f"R\u00b2 {first['r2']:.2f}, p = {p:.2g}, {int(first['n'])} samples",
        fontsize=10,
        loc="left",
        color=TEXT,
    )
    blank = plt.Line2D([], [], linestyle="none")
    handles = [blank] + [
        plt.Line2D([], [], marker="o", linestyle="none", color=color[g], markersize=6)
        for g in groups
    ]
    labels = ["Center", *list(groups)]
    if len(strata) > 1:
        handles += [blank] + [
            plt.Line2D([], [], marker=marker[s], linestyle="none", color=MUTED, markersize=6)
            for s in strata
        ]
        labels += ["Body site", *list(strata)]
    legend = fig.legend(handles, labels, loc="outside right center", frameon=False, fontsize=9)
    for text in legend.get_texts():
        if text.get_text() in ("Center", "Body site"):
            text.set_fontweight("bold")
    return fig


def save(fig: Figure, out_dir: Path, name: str) -> list[Path]:
    """Write ``name``.png (300 dpi) and ``name``.svg, transparent, and close the figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / f"{name}.png", out_dir / f"{name}.svg"]
    for path in paths:
        fig.savefig(path, dpi=300, transparent=True)
    plt.close(fig)
    return paths
