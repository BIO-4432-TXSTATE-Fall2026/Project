"""Reductions of the entropy and classifier tables to the frames the figures plot.

Every function is pure: tables in, a small frame out. Bar frames have ``label`` (names between
asterisks are italic), ``value`` and ``kind`` (``genuine`` or ``clone``), in drawing order
from the top or the left.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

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
