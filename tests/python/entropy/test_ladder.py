import math

import numpy as np
import pytest

from hmp_project.entropy import ladder, tables

ALLELES = (12, 18, 24, 30)
N_LOCI = 30
N_HOSTS = 8
BACKGROUND = 20


def panel():
    return {f"L{k}": tables.PanelLocus("Streptococcus", "target", False, 6) for k in range(N_LOCI)}


def counts(rng, reads, probs):
    drawn = rng.multinomial(reads, probs)
    return {a: int(n) for a, n in zip(ALLELES, drawn, strict=True) if n}


def spike_probs(arm, host, locus):
    point = np.zeros(len(ALLELES))
    if arm == "shared_single":
        point[0] = 1
    elif arm == "shared_mix":
        point[0] = point[1] = 0.5
    else:
        point[(host + locus) % len(ALLELES)] = 1
    return point


def synthetic_samples(rng, depths=(200, 5, 1)):
    """Every host has the same background; the arm adds a spike that is the same in every host
    (shared arms) or different in each (per_host)."""
    samples = []
    cells = [("no_spike", 0)] + [
        (arm, d) for arm in ("shared_single", "shared_mix", "per_host") for d in depths
    ]
    for arm, depth in cells:
        for host in range(N_HOSTS):
            loci = {}
            for k in range(N_LOCI):
                c = counts(rng, BACKGROUND, np.full(len(ALLELES), 0.25))
                if depth:
                    for a, n in counts(rng, depth, spike_probs(arm, host, k)).items():
                        c[a] = c.get(a, 0) + n
                loci[f"L{k}"] = c
            contaminant = frozenset(loci) if depth else frozenset()
            samples.append(
                tables.Sample(
                    f"h{host}+ladder-{arm}@{depth}",
                    (f"ladder:{arm}@{depth}",),
                    BACKGROUND + depth,
                    loci,
                    contaminant,
                    f"ladder-{arm}",
                )
            )
    return samples


@pytest.fixture(scope="module")
def result():
    pytest.importorskip("scipy")
    rng = np.random.default_rng(1)
    rows = tables.locus_table(
        synthetic_samples(rng), panel(), n_perm=100, n_rep=3, min_samples=3, rng=rng
    )
    return rows, ladder.ladder_rows(rows, n_boot=200, seed=2)


def pick(rows, **want):
    found = [r for r in rows if all(r[k] == v for k, v in want.items())]
    assert len(found) == 1, (want, len(found))
    return found[0]


def test_acat_known_values():
    assert ladder.acat([0.03]) == pytest.approx(0.03)
    assert ladder.acat([1.0, 1.0, 1.0]) == pytest.approx(200 / 201)
    assert ladder.acat([0.5, 0.5]) == pytest.approx(0.5)
    assert ladder.acat([1e-8, 0.9, 0.9], 200) < 0.02
    assert math.isnan(ladder.acat([]))


def test_acat_caps_at_the_permutation_resolution():
    # a p of 1 among small ones does not force the combination to 1
    assert ladder.acat([0.005] * 5 + [1.0], 200) < 0.05
    # the cap is 1/(n_perm+1): a zero and the floor combine alike, and 1 is capped below 1
    assert ladder.acat([0.0], 200) == pytest.approx(1 / 201)
    assert ladder.acat([1.0], 200) == pytest.approx(200 / 201)
    assert ladder.acat([1.0], 9) == pytest.approx(0.9)
    assert ladder.acat([0.0, 0.0], 9) == pytest.approx(0.1)


def test_shared_arms_are_null(result):
    _, rows = result
    for arm in ("shared_single", "shared_mix"):
        for depth in (200, 5, 1):
            r = pick(rows, analysis="arm", arm=arm, depth=depth, loci="selected", binned="false")
            assert r["n_loci"] == N_LOCI and r["n_measurable"] == N_LOCI
            assert r["n_informative"] == N_LOCI
            assert abs(r["median_jsd_excess"]) < 0.03
            assert r["frac_p05"] < 0.2
            assert r["p_acat"] > 0.01


def test_per_host_is_rejected_at_high_depth(result):
    _, rows = result
    r = pick(rows, analysis="arm", arm="per_host", depth=200, loci="selected", binned="false")
    assert r["p_acat"] < 0.05 and r["median_informative_excess"] > 0.05 and r["frac_p05"] > 0.8


def test_contrast_auc_falls_with_depth(result):
    _, rows = result
    auc = {
        d: pick(
            rows, analysis="contrast", arm_b="shared_mix", depth=d, loci="selected", binned="false"
        )
        for d in (200, 5, 1)
    }
    assert auc[200]["auc"] > 0.95 and auc[200]["p"] < 0.01
    assert auc[200]["auc"] > auc[5]["auc"] > auc[1]["auc"]
    assert auc[1]["auc"] < 0.75
    assert auc[200]["auc_lo"] <= auc[200]["auc"] <= auc[200]["auc_hi"]


def test_background_and_no_spike_contrast(result):
    _, rows = result
    bg = pick(rows, analysis="background", arm="no_spike", depth=0, loci="selected", binned="false")
    assert bg["n_loci"] == N_LOCI and bg["arm_b"] is None and bg["auc"] is None
    assert abs(bg["median_jsd_excess"]) < 0.03
    assert not [r for r in rows if r["analysis"] == "arm" and r["arm"] == "no_spike"]
    for depth in (200, 5, 1):
        r = pick(
            rows,
            analysis="contrast",
            arm_b="no_spike",
            depth=depth,
            loci="selected",
            binned="false",
        )
        assert r["depth"] == depth
    high = pick(
        rows, analysis="contrast", arm_b="no_spike", depth=200, loci="selected", binned="false"
    )
    assert high["auc"] > 0.95


def test_ladder_rows_are_seeded(result):
    rows, first = result
    assert ladder.ladder_rows(rows, n_boot=200, seed=2) == first
    other = ladder.ladder_rows(rows, n_boot=200, seed=3)
    differs = [a for a, b in zip(first, other, strict=True) if a != b]
    assert all(r["analysis"] == "contrast" for r in differs)


def test_polymorphic_loci_and_missing_values():
    pytest.importorskip("scipy")

    def row(cohort, locus, status, excess, p, obs="0.3"):
        return {
            "jsd_obs": obs,
            "cohort": cohort,
            "locus_id": locus,
            "poly_status": status,
            "binned": "false",
            "reads": 10,
            "jsd_excess": excess,
            "p_perm": p,
            "within_median": 0.5,
        }

    rows = [
        row("ladder:per_host@10", "a", "polymorphic", "0.4", "0.01"),
        row("ladder:per_host@10", "b", "ineligible", "NA", "NA"),
        row("ladder:shared_mix@10", "a", "polymorphic", "0", "1", "0"),
        row("ladder:shared_mix@10", "b", "ineligible", "0", "1", "0"),
        row("hmp:tongue", "a", "polymorphic", "0", "1"),
    ]
    out = ladder.ladder_rows(rows, n_boot=10, seed=0)
    sel = pick(out, analysis="arm", arm="per_host", loci="selected")
    poly = pick(out, analysis="arm", arm="per_host", loci="polymorphic")
    assert (sel["n_loci"], sel["n_measurable"]) == (2, 1)
    assert (poly["n_loci"], poly["n_measurable"]) == (1, 1)
    assert sel["p_acat"] == pytest.approx(0.01) and math.isnan(sel["median_within_excess"])
    assert {r["analysis"] for r in out} == {"arm", "contrast"}
    assert (sel["n_informative"], sel["median_informative_excess"]) == (1, 0.4)


def test_single_allele_loci_are_not_informative():
    pytest.importorskip("scipy")

    def row(cohort, locus, obs, excess, p):
        return {
            "cohort": cohort, "locus_id": locus, "poly_status": "polymorphic", "binned": "false",
            "reads": 10, "jsd_obs": obs, "jsd_excess": excess, "p_perm": p, "within_median": 0.5,
        }  # fmt: skip

    rows = [row("ladder:per_host@10", f"s{k}", "0", "0", "1") for k in range(5)]
    rows += [row("ladder:per_host@10", f"i{k}", "0.5", "0.4", "0.005") for k in range(5)]
    rows += [row("ladder:shared_mix@10", f"s{k}", "0", "0", "1") for k in range(5)]
    out = ladder.ladder_rows(rows, n_boot=10, seed=0, n_perm=200)
    focal = pick(out, analysis="arm", arm="per_host", loci="selected")
    assert (focal["n_measurable"], focal["n_informative"]) == (10, 5)
    assert focal["median_jsd_excess"] == pytest.approx(0.2)
    assert focal["median_informative_excess"] == pytest.approx(0.4)
    assert focal["p_acat"] == pytest.approx(0.005)
    assert focal["frac_p05"] == 0.5
    single = pick(out, analysis="arm", arm="shared_mix", loci="selected")
    assert (single["n_measurable"], single["n_informative"]) == (5, 0)
    assert math.isnan(single["p_acat"]) and math.isnan(single["median_informative_excess"])


def test_cli_round_trip(tmp_path, result):
    from hmp_project.cli import main

    rows, _ = result
    path = tmp_path / "locus-entropy.tsv"
    tables.write_tsv(path, tables.LOCUS_COLUMNS, rows)
    out = tmp_path / "ladder.tsv"
    main(["entropy", "ladder", "--locus-entropy", str(path), "--out", str(out), "--n-boot", "20"])
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == list(ladder.COLUMNS)
    assert len(lines) > 10
