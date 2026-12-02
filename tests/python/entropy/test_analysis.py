import itertools
import math

import numpy as np
import pytest

from hmp_project.entropy import analysis

_LOCI = itertools.count()


def row(cohort, genus, role, value, poly="polymorphic"):
    return {
        "cohort": cohort,
        "locus_id": f"L{next(_LOCI)}",
        "genus": genus,
        "role": role,
        "shared": "false",
        "poly_status": poly,
        "motif_length": 6,
        "n_samples": 5,
        "reads": 50,
        "jsd_excess": value,
        "modal_entropy": value,
        "within_median": value,
    }


def isolate_rows(rng):
    out = []
    for cohort in ("hmp:tongue", "hmp:stool"):
        for genus in ("Streptococcus", "Porphyromonas", "Lonely"):
            out += [row(cohort, genus, "target", 0.5 + rng.normal(0, 0.05)) for _ in range(12)]
    for genus in ("Streptococcus", "Porphyromonas"):
        for clone in ("A", "B"):
            out += [
                row(f"clone:{genus[0]}-{clone}", genus, "target", rng.normal(0, 0.05))
                for _ in range(8)
            ]
    out += [row("clone:Other-X", "Other", "target", 0.0) for _ in range(8)]
    return out


def test_isolate_clone_by_genus_compares_genera_with_both_sides_and_pools():
    rows = analysis.isolate_clone_by_genus_rows(
        isolate_rows(np.random.default_rng(0)), ["jsd_excess"]
    )
    keys = {(r["cohort"], r["genus"]) for r in rows}
    assert keys == {
        (cohort, genus)
        for cohort in ("hmp:tongue", "hmp:stool")
        for genus in ("Streptococcus", "Porphyromonas", "pooled")
    }
    assert {r["analysis"] for r in rows} == {"isolate_clone_by_genus"}
    assert {r["other"] for r in rows} == {"isolate"}
    strep = next(r for r in rows if r["cohort"] == "hmp:tongue" and r["genus"] == "Streptococcus")
    assert strep["n_genuine"] == 12 and strep["n_other"] == 16
    assert strep["auc"] == 1.0 and strep["p"] < 0.001
    pooled = next(r for r in rows if r["cohort"] == "hmp:tongue" and r["genus"] == "pooled")
    assert pooled["n_genuine"] == 24 and pooled["n_other"] == 32
    assert all(r["q"] >= r["p"] for r in rows)


def test_isolate_rows_never_count_as_genuine():
    found = analysis.clone_by_genus_rows(isolate_rows(np.random.default_rng(0)), ["jsd_excess"])
    assert found and all(r["cohort"].startswith("hmp:") for r in found)


def test_only_loci_polymorphic_keeps_verified_rows():
    rows = [row("hmp:x", "G", "target", 1, poly) for poly in ("polymorphic", "ineligible")]
    assert analysis._only_loci("all")(rows) == rows
    assert analysis._only_loci("polymorphic")(rows) == rows[:1]


def test_h1_loci_sets_split_the_clone_by_genus_rows():
    rng = np.random.default_rng(1)
    rows = [
        row("hmp:x", "G", "target", 0.4 + rng.normal(0, 0.05), "polymorphic") for _ in range(10)
    ]
    rows += [row("hmp:x", "G", "target", 0.0, "ineligible") for _ in range(10)]
    rows += [row("salter:all", "Sb", "bongori", 0.0, "polymorphic") for _ in range(10)]
    plain = analysis._only_loci("polymorphic")(rows)
    every = analysis.clone_by_genus_rows(rows, ["jsd_excess"])[0]
    poly = analysis.clone_by_genus_rows(plain, ["jsd_excess"])[0]
    assert every["n_genuine"] == 20 and poly["n_genuine"] == 10
    assert poly["auc"] == 1.0 and every["auc"] < 1.0
    assert math.isfinite(poly["p"])
    assert pytest.approx(every["median_other"]) == 0.0
