"""Reductions of the entropy and classifier tables to the frames the figures plot.

Every function is pure: tables in, a small frame out. Bar frames have ``label`` (names between
asterisks are italic), ``value`` and ``kind`` (``genuine`` or ``clone``), in drawing order
from the top or the left.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from hmp_project.entropy.params import LENGTH_BINS
from hmp_project.explore import CONDITIONAL

GENUINE = "genuine"
CLONE = "clone"
BONGORI = "*S. bongori* (clone)"

SITES = {
    "tongue-dorsum": "tongue",
    "subgingival-plaque": "plaque",
}


def _flag(series: pd.Series) -> pd.Series:
    """A boolean column that may have been read as the strings ``true``/``false``."""
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().eq("true")


def site_label(cohort: str, genus: str) -> str:
    """``*Genus* (site)`` for an ``hmp:<site>`` or ``salter:<kit>`` cohort."""
    kind, _, name = cohort.partition(":")
    if kind == "hmp":
        return f"*{genus}* ({SITES.get(name, name)})"
    if kind == "salter":
        return f"*{genus}* (Salter)"
    return f"*{genus}* ({name})"


def clone_label(cohort: str) -> str:
    """``clone:Spyogenes-SF370`` as ``*S. pyogenes* SF370``."""
    name = cohort.partition(":")[2]
    species, _, strain = name.partition("-")
    text = f"*{species[:1]}. {species[1:].lower()}*"
    return f"{text} {strain}" if strain else text


def _bars(labels: list[str], values: list[float], kinds: list[str]) -> pd.DataFrame:
    return pd.DataFrame({"label": labels, "value": values, "kind": kinds})


def _h1_rows(h1: pd.DataFrame, analysis: str, **extra: str) -> pd.DataFrame:
    keep = (
        (h1["analysis"] == analysis)
        & (h1["loci"] == "polymorphic")
        & (h1["metric"] == "jsd_excess")
    )
    for column, value in extra.items():
        keep &= h1[column] == value
    return h1[keep]


def h1_clone(h1: pd.DataFrame) -> pd.DataFrame:
    """Median JSD excess per genus at polymorphic loci, then the real clone's."""
    rows = _h1_rows(h1, "clone_by_genus")
    rows = rows.dropna(subset=["median_genuine"])
    if rows.empty:
        return _bars([], [], [])
    rows = rows.sort_values("median_genuine", ascending=False, kind="stable")
    labels = [site_label(c, g) for c, g in zip(rows["cohort"], rows["genus"], strict=True)]
    values = [float(v) for v in rows["median_genuine"]]
    kinds = [GENUINE] * len(rows)
    clone = rows["median_other"].dropna()
    if not clone.empty:
        labels.append(BONGORI)
        values.append(float(clone.iloc[0]))
        kinds.append(CLONE)
    return _bars(labels, values, kinds)


def h1_isolates(h1: pd.DataFrame, locus: pd.DataFrame, min_samples: int) -> pd.DataFrame:
    """Genuine medians per (cohort, genus), then each lab-strain clone's median JSD excess."""
    rows = _h1_rows(h1, "isolate_clone_by_genus")
    rows = rows[(rows["genus"] != "pooled")].dropna(subset=["median_genuine"])
    if rows.empty:
        return _bars([], [], [])
    rows = rows.sort_values("median_genuine", ascending=False, kind="stable")
    labels = [site_label(c, g) for c, g in zip(rows["cohort"], rows["genus"], strict=True)]
    values = [float(v) for v in rows["median_genuine"]]
    kinds = [GENUINE] * len(rows)
    genera = set(rows["genus"])
    clones = locus[
        locus["cohort"].str.startswith("clone:")
        & (locus["role"] == "target")
        & ~_flag(locus["shared"])
        & (locus["poly_status"] == "polymorphic")
        & (locus["n_samples"] >= min_samples)
        & locus["genus"].isin(genera)
    ].dropna(subset=["jsd_excess"])
    for cohort, group in sorted(clones.groupby("cohort"), key=lambda item: item[0]):
        labels.append(clone_label(cohort))
        values.append(float(group["jsd_excess"].median()))
        kinds.append(CLONE)
    return _bars(labels, values, kinds)


def h1_depth(h1: pd.DataFrame) -> pd.DataFrame:
    """Per depth fraction, the genuine and control medians (NaN where unmeasurable)."""
    rows = _h1_rows(h1, "titration", other="control")
    rows = rows.dropna(subset=["fraction"])
    if rows.empty:
        return pd.DataFrame(columns=["fraction", "genuine", "clone"])
    rows = rows.assign(fraction=rows["fraction"].astype(float))
    out = rows.groupby("fraction").agg(
        genuine=("median_genuine", "first"), clone=("median_other", "first")
    )
    out = out.sort_index(ascending=False).reset_index()
    return out[["fraction", "genuine", "clone"]].astype(float)


def simulated(locus: pd.DataFrame, min_samples: int) -> pd.DataFrame:
    """Mean JSD excess per mouth genus, then the simulated kit contaminants at the top depth."""
    rows = locus[(locus["n_samples"] >= min_samples) & ~_flag(locus["shared"])]
    rows = rows.dropna(subset=["jsd_excess"])
    hmp = rows[rows["cohort"].str.startswith("hmp:") & (rows["role"] == "target")]
    means = hmp.groupby("genus")["jsd_excess"].mean().sort_values(ascending=False, kind="stable")
    labels = [f"*{genus}*" for genus in means.index]
    values = [float(v) for v in means]
    kinds = [GENUINE] * len(means)
    spike = rows[rows["cohort"].str.startswith("spike:") & (rows["role"] == "kit")]
    if not spike.empty:
        depth = spike["cohort"].str.rpartition("@")[2].astype(float)
        top = spike[depth == depth.max()]
        labels.append(f"{top['genus'].nunique()} kit genera (simulated)")
        values.append(float(top["jsd_excess"].mean()))
        kinds.append(CLONE)
    return _bars(labels, values, kinds)


def youden_threshold(scores: np.ndarray, labels: np.ndarray) -> float:
    """The score maximising true minus false positive rate (``>=`` calls a clone)."""
    scores = np.asarray(scores, dtype=float)
    positive = np.asarray(labels) == 1
    n_pos, n_neg = positive.sum(), (~positive).sum()
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    best, best_j = float("nan"), -np.inf
    for cut in np.unique(scores):
        called = scores >= cut
        j = (called & positive).sum() / n_pos - (called & ~positive).sum() / n_neg
        if j > best_j:
            best, best_j = float(cut), j
    return best


def classifier(scores: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    """Median gradient-boosting score per (cohort, genus), clones first, and the threshold."""
    rows = scores[scores["split"].isin(["train", "salter_bongori"])].copy()
    rows["score_gb"] = pd.to_numeric(rows["score_gb"], errors="coerce")
    rows = rows[np.isfinite(rows["score_gb"])]
    if rows.empty:
        return _bars([], [], []), float("nan")
    train = rows[(rows["split"] == "train") & rows["label"].isin([0, 1])]
    threshold = youden_threshold(train["score_gb"].to_numpy(), train["label"].to_numpy())
    rows["is_clone"] = (rows["label"] == 1) | (rows["split"] == "salter_bongori")
    grouped = (
        rows.groupby(["cohort", "genus", "is_clone"], sort=False)["score_gb"].median().reset_index()
    )

    def label(cohort: str, genus: str) -> str:
        if cohort.startswith("clone:"):
            return clone_label(cohort)
        if cohort == "salter:all" and genus == "Salmonella":
            return "*S. bongori* (Salter)"
        return site_label(cohort, genus)

    grouped["label"] = [
        label(c, g) for c, g in zip(grouped["cohort"], grouped["genus"], strict=True)
    ]
    grouped["kind"] = np.where(grouped["is_clone"], CLONE, GENUINE)
    grouped["order"] = (~grouped["is_clone"]).astype(int)
    grouped = grouped.sort_values(["order", "score_gb"], ascending=[True, False], kind="stable")
    out = grouped.rename(columns={"score_gb": "value"})[["label", "value", "kind"]]
    return out.reset_index(drop=True), threshold


def site_name(site: str) -> str:
    """``tongue_dorsum`` or ``tongue-dorsum`` as ``Tongue dorsum``."""
    text = str(site).replace("_", " ").replace("-", " ").strip()
    return text[:1].upper() + text[1:]


def h2_pcoa(pcoa: pd.DataFrame, h2: pd.DataFrame, test: str) -> pd.DataFrame:
    """The ordination rows of ``test`` with its PERMANOVA ``r2``, ``p`` and ``n`` on every row.

    Columns: ``sample``, ``group``, ``stratum`` (a prettified body site), ``pc1``, ``pc2``,
    ``pc1_share``, ``pc2_share``, ``r2``, ``p``, ``n``. Samples without coordinates are dropped.
    """
    rows = pcoa[pcoa["test"] == test].dropna(subset=["pc1", "pc2"])
    stats = h2[h2["test"] == test]
    if rows.empty or stats.empty:
        return pd.DataFrame(
            columns=[
                "sample", "group", "stratum", "pc1", "pc2", "pc1_share", "pc2_share",
                "r2", "p", "n",
            ]
        )  # fmt: skip
    stat = stats.iloc[0]
    out = rows[["sample", "group", "stratum", "pc1", "pc2", "pc1_share", "pc2_share"]].copy()
    out["stratum"] = out["stratum"].map(site_name)
    return out.assign(r2=stat["r2"], p=stat["p"], n=stat["n"]).reset_index(drop=True)


ARMS = ("shared_single", "shared_mix", "per_host", "no_spike")
LADDER_COLUMNS = [
    "analysis", "arm", "arm_b", "depth", "n_measurable", "n_informative", "median_jsd_excess",
    "median_informative_excess", "frac_p05", "p_acat", "auc", "auc_lo", "auc_hi",
]  # fmt: skip


def ladder_rows(ladder: pd.DataFrame, loci: str = "selected") -> pd.DataFrame:
    """The ``arm``, ``contrast`` and ``background`` rows of one locus set, unbinned.

    Columns are :data:`LADDER_COLUMNS`, sorted by analysis, arm and depth.
    """
    keep = (ladder["loci"] == loci) & ~_flag(ladder["binned"])
    rows = ladder[keep & ladder["analysis"].isin(["arm", "contrast", "background"])].copy()
    for column in LADDER_COLUMNS:
        if column not in rows:
            rows[column] = np.nan
    rows["depth"] = pd.to_numeric(rows["depth"], errors="coerce")
    rows = rows[LADDER_COLUMNS].sort_values(["analysis", "arm", "arm_b", "depth"], kind="stable")
    return rows.reset_index(drop=True)


def ladder_background(rows: pd.DataFrame) -> float | None:
    """The ``no_spike`` background's median JSD excess, or None if it was not measured."""
    values = pd.to_numeric(
        rows.loc[rows["analysis"] == "background", "median_jsd_excess"], errors="coerce"
    ).dropna()
    return float(values.iloc[0]) if len(values) else None


def candidate_limit(
    rows: pd.DataFrame, alpha: float, min_informative: int, min_excess: float
) -> int | None:
    """The lowest depth (> 0) where ``per_host`` is rejected and both shared arms are not.

    An arm is rejected at a depth when ``p_acat < alpha`` and ``median_informative_excess >
    min_excess``. At the candidate depth, in the ``arm`` rows:

    - ``per_host`` is rejected;
    - ``shared_mix`` and ``shared_single`` are each measured (both ``p_acat`` and
      ``median_informative_excess`` present) and not rejected, since an absent arm says
      nothing about false calls;
    - ``n_informative`` is at least ``min_informative`` in both ``per_host`` and
      ``shared_mix``.

    A candidate only: the criteria are not frozen. None when no depth qualifies.
    """
    arms = rows[(rows["analysis"] == "arm") & (rows["depth"] > 0)]

    def calls(arm: str) -> tuple[set[int], set[int], set[int]]:
        part = arms[arms["arm"] == arm]
        p = pd.to_numeric(part["p_acat"], errors="coerce")
        m = pd.to_numeric(part["median_informative_excess"], errors="coerce")
        n = pd.to_numeric(part["n_informative"], errors="coerce")
        measured = {int(d) for d in part.loc[p.notna() & m.notna(), "depth"]}
        rejected = {int(d) for d in part.loc[(p < alpha) & (m > min_excess), "depth"]}
        enough = {int(d) for d in part.loc[n >= min_informative, "depth"]}
        return rejected, measured, enough

    per_host, _, per_host_enough = calls("per_host")
    mix, mix_measured, mix_enough = calls("shared_mix")
    single, single_measured, _ = calls("shared_single")
    quiet = (mix_measured - mix) & (single_measured - single)
    depths = sorted(per_host & quiet & per_host_enough & mix_enough)
    return depths[0] if depths else None


#: Mirrors ``entropy.subjects.DIFF_TOLERANCE``; that module needs scipy, the figures do not.
SUBJECTS_DIFF_TOLERANCE = 1e-12


def subjects_pairs(pairs: pd.DataFrame, subjects: pd.DataFrame) -> pd.DataFrame:
    """Per-pair ``frac_diff``, within and between subjects, with each genus's test.

    A pair's value is the fraction of the loci both samples measure whose JSD is above zero,
    over every row of ``pairs`` (the ``selected`` loci), as ``subjects.py`` does.
    Columns: ``site``, ``genus``, ``sample_a``, ``sample_b``, ``same_subject``, ``value``,
    ``auc``, ``p_subject_perm`` and ``q`` (from the ``frac_diff``, ``selected`` row of
    ``subjects``), sorted by site, descending ``auc`` and genus. The pooled ``genus = all``
    rows are left out.
    """
    jsd = pd.to_numeric(pairs["jsd"], errors="coerce")
    rows = pairs.assign(
        same_subject=_flag(pairs["same_subject"]), diff=jsd > SUBJECTS_DIFF_TOLERANCE
    )[jsd.notna()]
    rows = rows[rows["genus"] != "all"]
    out = (
        rows.groupby(["site", "genus", "sample_a", "sample_b"], sort=False)
        .agg(same_subject=("same_subject", "first"), value=("diff", "mean"))
        .reset_index()
    )
    stats = subjects[
        (subjects["metric"] == "frac_diff")
        & (subjects["loci"] == "selected")
        & (subjects["genus"] != "all")
    ]
    out = out.merge(
        stats[["site", "genus", "auc", "p_subject_perm", "q"]], on=["site", "genus"], how="left"
    )
    out["_auc"] = out["auc"].fillna(-1.0)
    out = out.sort_values(
        ["site", "_auc", "genus", "same_subject"], ascending=[True, False, True, False],
        kind="stable",
    )  # fmt: skip
    return out.drop(columns="_auc").reset_index(drop=True)


POINT_COLUMNS = ["kind", "source", "class", "by_construction", "x", "y", "n"]


def entropy_by_length(points: pd.DataFrame, x: str, n_bins: int = 8) -> pd.DataFrame:
    """``chao_shen_units`` against ``x`` (``rep_length`` or ``modal_allele``), plus the null.

    ``kind = point`` rows are the finite (x, y) pairs; ``kind = null_median`` rows are the
    median ``within_null`` in ``n_bins`` equal-width bins of ``x`` per source (bins with fewer
    than three points are dropped), at the bin's median ``x``, with ``n`` points. Columns are
    :data:`POINT_COLUMNS`.
    """
    rows = points.assign(
        x=pd.to_numeric(points[x], errors="coerce"),
        y=pd.to_numeric(points["chao_shen_units"], errors="coerce"),
        null=pd.to_numeric(points["within_null"], errors="coerce"),
    )
    rows["by_construction"] = pd.to_numeric(rows["by_construction"], errors="coerce").fillna(0)
    rows = rows[np.isfinite(rows["x"])]
    point = rows[np.isfinite(rows["y"])]
    frames = [point.assign(kind="point", n=1)[POINT_COLUMNS]]
    for source, group in rows.dropna(subset=["null"]).groupby("source", sort=True):
        if group["x"].nunique() < 2:
            continue
        edges = np.linspace(group["x"].min(), group["x"].max(), n_bins + 1)
        cut = pd.cut(group["x"], edges, include_lowest=True)
        for _, part in group.groupby(cut, observed=True):
            if len(part) >= 3:
                frames.append(
                    pd.DataFrame(
                        [
                            {
                                "kind": "null_median",
                                "source": source,
                                "class": "",
                                "by_construction": part["by_construction"].max(),
                                "x": part["x"].median(),
                                "y": part["null"].median(),
                                "n": len(part),
                            }
                        ]
                    )
                )
    out = pd.concat(frames, ignore_index=True)
    out["by_construction"] = out["by_construction"].astype(int)
    return out[POINT_COLUMNS]


PANEL_FEATURES = ("rep_length", "motif_length", "purity", "rep_over_motif", "motif_gc")


def panel_ecdf(panel: pd.DataFrame) -> pd.DataFrame:
    """Per panel feature and class, the sorted finite values and their ECDF.

    Columns: ``feature``, ``class``, ``value``, ``ecdf``.
    """
    frames = []
    for feature in PANEL_FEATURES:
        values = panel[["class", feature]].copy()
        values[feature] = pd.to_numeric(values[feature], errors="coerce")
        for kind, group in values.dropna().groupby("class", sort=True):
            v = np.sort(group[feature].to_numpy(dtype=float))
            frames.append(
                pd.DataFrame(
                    {
                        "feature": feature,
                        "class": kind,
                        "value": v,
                        "ecdf": np.arange(1, len(v) + 1) / len(v),
                    }
                )
            )
    if not frames:
        return pd.DataFrame(columns=["feature", "class", "value", "ecdf"])
    return pd.concat(frames, ignore_index=True)


def nmi_matrices(mi: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The pairwise rows made symmetric, and the conditional rows kept apart.

    The first frame has ``source``, ``class``, ``feature_a``, ``feature_b``, ``nmi``, ``n``
    with both orders of each pair and the diagonal at 1; the second is the conditional rows.
    """
    conditional = mi[mi["class"] == CONDITIONAL].reset_index(drop=True)
    pairs = mi[mi["class"] != CONDITIONAL].copy()
    pairs["nmi"] = pd.to_numeric(pairs["nmi"], errors="coerce")
    swapped = pairs.rename(columns={"feature_a": "feature_b", "feature_b": "feature_a"})
    both = pd.concat([pairs, swapped], ignore_index=True)
    diagonal = both[["source", "class", "feature_a"]].drop_duplicates().assign(nmi=1.0)
    diagonal["feature_b"] = diagonal["feature_a"]
    diagonal["n"] = np.nan
    both = pd.concat([both, diagonal[list(pairs.columns)]], ignore_index=True)
    both = both.drop_duplicates(["source", "class", "feature_a", "feature_b"], keep="first")
    return both.reset_index(drop=True), conditional


def nmi_figure_table(mi: pd.DataFrame) -> pd.DataFrame:
    """The heatmap cells followed by the conditional rows, for the figure's TSV."""
    cells, conditional = nmi_matrices(mi)
    return pd.concat(
        [cells.assign(kind="heatmap"), conditional.assign(kind="conditional")], ignore_index=True
    )


STRATA = ("all", *LENGTH_BINS)


def forest_rows(contrasts: pd.DataFrame) -> pd.DataFrame:
    """The contrast rows in drawing order: source, feature, then ``all`` and the length bins."""
    rows = contrasts.copy()
    for column in ("auc", "auc_lo", "auc_hi"):
        rows[column] = pd.to_numeric(rows[column], errors="coerce")
    rows = rows.dropna(subset=["auc"])
    rows = rows[rows["stratum"].isin(STRATA)].copy()
    rows["_order"] = rows["stratum"].map({s: i for i, s in enumerate(STRATA)})
    rows = rows.sort_values(["source", "feature", "_order"], kind="stable")
    return rows.drop(columns="_order").reset_index(drop=True)
