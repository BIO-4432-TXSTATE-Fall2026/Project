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

from hmp_project.figures.data import CLONE, site_name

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
            "hatch.linewidth": 0.3,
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


EXPLORATORY = "Exploratory; confounded by depth, genus and source"
CLASS_COLORS = {"genuine": PURPLE, "contaminant": PINK}
POINT_COLORS = {**CLASS_COLORS, "isolate": "#6BA5A0"}
ARM_COLORS = {
    "shared_single": CENTER_COLORS[2],
    "shared_mix": CENTER_COLORS[3],
    "per_host": PURPLE,
    "no_spike": MUTED,
}
CANDIDATE_LABEL = "candidate (criteria not frozen)"


def _style(ax: plt.Axes) -> None:
    ax.patch.set_alpha(0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(length=0, labelsize=9)


def _grid(nrows: int, ncols: int, size: tuple[float, float], **kwargs) -> tuple[Figure, list]:
    configure()
    fig, axes = plt.subplots(nrows, ncols, figsize=size, layout="constrained", **kwargs)
    fig.patch.set_alpha(0)
    flat = list(axes.ravel()) if hasattr(axes, "ravel") else [axes]
    for ax in flat:
        _style(ax)
    return fig, flat


def _caption(fig: Figure, text: str) -> None:
    fig.suptitle(text, fontsize=9, color=MUTED, x=0.0, ha="left")


def draw_ladder(
    rows: pd.DataFrame, background: float | None, candidate: int | None, min_excess: float
) -> Figure:
    """Median informative JSD excess and ``frac_p05`` against depth per arm, then the AUC.

    The no_spike background is a dashed horizontal line in panel A, ``min_excess`` a faint
    solid one. The candidate limit, if any, is a vertical line labelled as not frozen.
    """
    arms = rows[(rows["analysis"] == "arm") & (rows["depth"] > 0)]
    contrast = rows[(rows["analysis"] == "contrast") & (rows["depth"] > 0)]
    contrast = contrast.dropna(subset=["auc"])
    n = 3 if len(contrast) else 2
    fig, axes = _grid(1, n, (4.0 * n, 3.4), sharex=True)
    for arm in [a for a in ARM_COLORS if a != "no_spike"]:
        part = arms[arms["arm"] == arm].sort_values("depth")
        for ax, column in zip(axes[:2], ("median_informative_excess", "frac_p05"), strict=True):
            ax.plot(
                part["depth"], part[column], marker="o", markersize=4, linewidth=1.4,
                color=ARM_COLORS[arm], label=arm,
            )  # fmt: skip
    if background is not None:
        axes[0].axhline(background, color=MUTED, linestyle="--", linewidth=1.0)
        axes[0].text(
            0.02, background, "no_spike background", transform=axes[0].get_yaxis_transform(),
            fontsize=8, color=MUTED, va="bottom",
        )  # fmt: skip
    axes[0].axhline(min_excess, color=AXIS, linewidth=0.8, zorder=0, alpha=0.6)
    axes[0].set_ylabel("Median JSD excess, informative loci", fontsize=10)
    axes[1].set_ylabel("Fraction of loci, p < 0.05", fontsize=10)
    if n == 3:
        for arm_b, part in contrast.groupby("arm_b", sort=True):
            part = part.sort_values("depth")
            axes[2].errorbar(
                part["depth"], part["auc"],
                yerr=[part["auc"] - part["auc_lo"], part["auc_hi"] - part["auc"]],
                marker="o", markersize=4, linewidth=1.2, capsize=2,
                color=ARM_COLORS.get(arm_b, MUTED), label=f"vs {arm_b}",
            )  # fmt: skip
        axes[2].axhline(0.5, color=AXIS, linewidth=0.8, zorder=0)
        axes[2].set_ylabel("per_host AUC", fontsize=10)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xlabel("Depth (read pairs)", fontsize=10)
        if candidate is not None:
            ax.axvline(candidate, color=TEXT, linestyle=":", linewidth=1.0)
    if candidate is not None:
        axes[0].text(
            candidate, axes[0].get_ylim()[1], f"{CANDIDATE_LABEL} ", fontsize=8, color=TEXT,
            va="top", ha="right",
        )  # fmt: skip
    else:
        axes[0].text(
            0.98, 0.02, "no depth meets the candidate criteria (not frozen)",
            transform=axes[0].transAxes, fontsize=8, color=MUTED, ha="right",
        )  # fmt: skip
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    if n == 3:
        axes[2].legend(frameon=False, fontsize=8, loc="best")
    return fig


def draw_subjects(pairs: pd.DataFrame) -> Figure:
    """Within against between subjects, per-pair fraction of differing loci, a facet per site."""
    import numpy as np

    sites = list(dict.fromkeys(pairs["site"]))
    most = max(pairs.loc[pairs["site"] == s, "genus"].nunique() for s in sites)
    fig, axes = _grid(1, len(sites), (5.4 * len(sites), 0.5 * most + 2.2), sharex=True)
    rng = np.random.default_rng(0)
    for ax, site in zip(axes, sites, strict=True):
        part = pairs[pairs["site"] == site]
        genera = list(dict.fromkeys(part["genus"]))
        for y, genus in enumerate(genera):
            rows = part[part["genus"] == genus]
            for offset, same, color in ((-0.18, True, PURPLE), (0.18, False, PINK)):
                v = rows.loc[rows["same_subject"] == same, "value"].to_numpy(dtype=float)
                if not len(v):
                    continue
                ax.boxplot(
                    [v], positions=[y + offset], orientation="horizontal", widths=0.3,
                    showfliers=False,
                    patch_artist=True,
                    boxprops={"facecolor": color, "alpha": 0.35, "edgecolor": color},
                    medianprops={"color": TEXT}, whiskerprops={"color": color},
                    capprops={"color": color},
                )  # fmt: skip
                ax.scatter(
                    v, y + offset + rng.uniform(-0.07, 0.07, len(v)), s=4, color=color,
                    alpha=0.5, linewidths=0,
                )  # fmt: skip
            auc, q = rows["auc"].iloc[0], rows["q"].iloc[0]
            if not (pd.isna(auc) and pd.isna(q)):
                ax.text(
                    1.01, y, f"AUC {auc:.2f}, q {q:.2g}", transform=ax.get_yaxis_transform(),
                    fontsize=8, va="center", color=TEXT,
                )  # fmt: skip
        ax.set_yticks(range(len(genera)), [mathtext(f"*{g}*") for g in genera], fontsize=9)
        ax.set_ylim(len(genera) - 0.5, -0.5)
        ax.set_title(site_name(site), fontsize=10, loc="left")
        ax.set_xlabel("Fraction of loci with different alleles", fontsize=10)
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=PURPLE, alpha=0.6, label="Within subject"),
        plt.Rectangle((0, 0), 1, 1, color=PINK, alpha=0.6, label="Between subjects"),
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, frameon=False, fontsize=9)
    return fig


def _tint(color: str):
    from matplotlib.colors import LinearSegmentedColormap

    light = {PURPLE: "#EEE9F4", PINK: "#F8E6EC"}.get(color, "#E5F0EF")
    return LinearSegmentedColormap.from_list("tint", [light, color])


def draw_entropy_by_length(frame: pd.DataFrame, xlabel: str) -> Figure:
    """A hexbin per source: genuine, contaminant and isolate layers, with the stutter-null medians.

    Facets whose rows are simulated (``by_construction``) are hatched and titled so.
    """
    points = frame[frame["kind"] == "point"]
    curve = frame[frame["kind"] == "null_median"]
    sources = sorted(frame["source"].unique())
    fig, axes = _grid(1, len(sources), (3.6 * len(sources), 3.8), sharex=True, sharey=True)
    xmin, xmax = frame["x"].min(), frame["x"].max()
    ymax = max(points["y"].max() if len(points) else 1.0, 1e-9)
    for ax, source in zip(axes, sources, strict=True):
        part = points[points["source"] == source]
        simulated = bool(frame.loc[frame["source"] == source, "by_construction"].max())
        for kind, color in POINT_COLORS.items():
            sub = part[part["class"] == kind]
            if len(sub):
                ax.hexbin(
                    sub["x"], sub["y"], gridsize=20, extent=(xmin, xmax, 0, ymax), mincnt=1,
                    cmap=_tint(color), alpha=0.85, linewidths=0.1, vmin=0,
                )  # fmt: skip
        line = curve[curve["source"] == source].sort_values("x")
        ax.plot(line["x"], line["y"], color=TEXT, linewidth=1.4, marker="o", markersize=3)
        title = f"{source} (by construction, simulated)" if simulated else source
        ax.set_title(title, fontsize=9, loc="left")
        if simulated:
            ax.patch.set_facecolor("none")
            ax.patch.set_edgecolor(AXIS)
            ax.patch.set_hatch("////")
            ax.patch.set_alpha(1)
        ax.set_xlabel(xlabel, fontsize=10)
    axes[0].set_ylabel("Chao-Shen entropy (units)", fontsize=10)
    present = set(points["class"])
    handles = [
        plt.Rectangle((0, 0), 1, 1, color=c, label=k)
        for k, c in POINT_COLORS.items()
        if k in present
    ]
    handles.append(plt.Line2D([], [], color=TEXT, marker="o", markersize=3, label="stutter null"))
    fig.legend(handles=handles, loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    _caption(fig, EXPLORATORY)
    return fig


def draw_panel_ecdf(ecdf: pd.DataFrame, names: dict[str, str]) -> Figure:
    """One ECDF panel per panel feature, contaminant (kit) against genuine (target)."""
    features = list(dict.fromkeys(ecdf["feature"]))
    fig, axes = _grid(2, 3, (9.0, 5.2))
    for ax, feature in zip(axes, features, strict=False):
        for kind, color in CLASS_COLORS.items():
            part = ecdf[(ecdf["feature"] == feature) & (ecdf["class"] == kind)]
            if len(part):
                ax.step(part["value"], part["ecdf"], where="post", color=color, linewidth=1.5)
        ax.set_xlabel(names.get(feature, feature), fontsize=10)
        ax.set_ylabel("ECDF", fontsize=10)
    for ax in axes[len(features) :]:
        ax.set_visible(False)
    handles = [
        plt.Line2D([], [], color=c, label=f"{k} ({'kit' if k == 'contaminant' else 'target'})")
        for k, c in CLASS_COLORS.items()
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, frameon=False, fontsize=9)
    _caption(fig, EXPLORATORY)
    return fig


def draw_nmi(cells: pd.DataFrame) -> Figure:
    """Feature-by-feature NMI heatmaps: a row per source, a column per class."""
    sources = sorted(cells["source"].unique())
    classes = sorted(cells["class"].unique())
    features = list(dict.fromkeys([*cells["feature_a"], *cells["feature_b"]]))
    k = len(features)
    fig, axes = _grid(
        len(sources), len(classes), (2.8 * len(classes) + 0.6, 2.6 * len(sources) + 0.4)
    )
    cmap = _tint(PURPLE)
    for i, source in enumerate(sources):
        for j, kind in enumerate(classes):
            ax = axes[i * len(classes) + j]
            part = cells[(cells["source"] == source) & (cells["class"] == kind)]
            grid = part.pivot(index="feature_a", columns="feature_b", values="nmi")
            grid = grid.reindex(index=features, columns=features)
            ax.imshow(grid.to_numpy(dtype=float), cmap=cmap, vmin=0, vmax=1)
            if k <= 8:
                for a in range(k):
                    for b in range(k):
                        if pd.notna(grid.iloc[a, b]):
                            ax.text(b, a, f"{grid.iloc[a, b]:.2f}", ha="center", va="center",
                                    fontsize=6, color=TEXT)  # fmt: skip
            last = i == len(sources) - 1
            ax.set_xticks(range(k), features if last else [], rotation=60, ha="right", fontsize=7)
            ax.set_yticks(range(k), features if j == 0 else [], fontsize=7)
            ax.set_title(f"{source}, {kind}", fontsize=9, loc="left")
    _caption(fig, EXPLORATORY + "; conditional rows are in the TSV")
    return fig


def draw_forest(rows: pd.DataFrame) -> Figure:
    """Feature AUCs with intervals, a facet per source; overall and each length bin."""
    from hmp_project.figures.data import STRATA

    sources = sorted(rows["source"].unique())
    features = list(dict.fromkeys(rows["feature"]))
    fig, axes = _grid(
        1, len(sources), (3.8 * len(sources) + 1.2, 0.55 * len(features) + 2.4), sharey=True
    )
    step = 0.15
    for ax, source in zip(axes, sources, strict=True):
        part = rows[rows["source"] == source]
        for y, feature in enumerate(features):
            for k, stratum in enumerate(STRATA):
                hit = part[(part["feature"] == feature) & (part["stratum"] == stratum)]
                if hit.empty:
                    continue
                r = hit.iloc[0]
                pos = y + (k - (len(STRATA) - 1) / 2) * step
                lo = r["auc"] - r["auc_lo"] if pd.notna(r["auc_lo"]) else 0
                hi = r["auc_hi"] - r["auc"] if pd.notna(r["auc_hi"]) else 0
                ax.errorbar(
                    r["auc"], pos, xerr=[[lo], [hi]], fmt="o", markersize=3.5, linewidth=1.0,
                    color=CENTER_COLORS[k % len(CENTER_COLORS)],
                )  # fmt: skip
        ax.axvline(0.5, color=TEXT, linewidth=0.8, zorder=0)
        ax.set_title(source, fontsize=9, loc="left")
        ax.set_xlabel("AUC (contaminant > genuine)", fontsize=10)
    axes[0].set_yticks(range(len(features)), features, fontsize=9)
    axes[0].set_ylim(len(features) - 0.5, -0.5)
    handles = [
        plt.Line2D([], [], marker="o", linestyle="none", color=CENTER_COLORS[k], label=s)
        for k, s in enumerate(STRATA)
    ]
    fig.legend(handles=handles, title="Tract-length bin", loc="outside right center",
               frameon=False, fontsize=8, title_fontsize=8)  # fmt: skip
    _caption(fig, EXPLORATORY)
    return fig


def save(fig: Figure, out_dir: Path, name: str) -> list[Path]:
    """Write ``name``.png (300 dpi) and ``name``.svg, transparent, and close the figure."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / f"{name}.png", out_dir / f"{name}.svg"]
    for path in paths:
        fig.savefig(path, dpi=300, transparent=True)
    plt.close(fig)
    return paths
