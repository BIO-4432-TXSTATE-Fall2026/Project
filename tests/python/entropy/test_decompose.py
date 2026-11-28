import numpy as np
import pytest

from hmp_project.entropy import decompose


def clone(rng, n_samples, depth, error=0.1, allele=18):
    """A constant allele plus uniform +-1 unit errors, as sequencing noise would give."""
    samples = {}
    for i in range(n_samples):
        counts = {}
        for _ in range(depth):
            a = allele if rng.random() > error else allele + rng.choice([-6, 6])
            counts[a] = counts.get(a, 0) + 1
        samples[f"s{i}"] = counts
    return samples


def population(rng, n_samples, depth):
    """Each sample is a different single allele, as a diverse population would give."""
    return {f"s{i}": {12 + 6 * i: depth} for i in range(n_samples)}


@pytest.mark.parametrize("depth", [5, 20, 200])
def test_clone_has_no_excess_at_any_depth(depth):
    excess, p = [], []
    for seed in range(40):
        rng = np.random.default_rng(seed)
        m = decompose.locus_metrics(clone(rng, 5, depth), n_perm=100, rng=rng)
        excess.append(m["jsd_excess"])
        p.append(m["p_perm"])
    assert abs(np.mean(excess)) < 0.02
    # p is uniform up to the ties that tiny depths produce, which only make it conservative
    assert np.mean(p) > 0.35
    assert np.mean(np.array(p) < 0.05) < 0.15


def test_pure_clone_is_exactly_zero():
    samples = {f"s{i}": {18: 30} for i in range(6)}
    m = decompose.locus_metrics(samples, rng=np.random.default_rng(0))
    assert m["jsd_obs"] == 0 and m["jsd_excess"] == 0 and m["p_perm"] == 1
    assert m["within_mean"] == 0 and m["modal_entropy"] == 0


@pytest.mark.parametrize("depth", [5, 20, 200])
def test_population_has_large_excess(depth):
    m = decompose.locus_metrics(population(None, 8, depth), rng=np.random.default_rng(0))
    assert m["jsd_excess"] > 0.5
    assert m["p_perm"] < 0.05
    assert m["modal_entropy"] > 1.0


def test_matching_makes_between_independent_of_sample_count():
    rng = np.random.default_rng(3)
    few = decompose.locus_metrics(population(rng, 5, 10), n_perm=50, rng=rng)
    many = decompose.locus_metrics(population(rng, 40, 10), n_perm=50, rng=rng)
    assert few["n_match"] == many["n_match"] == 5
    assert few["jsd_obs"] == pytest.approx(many["jsd_obs"], abs=0.05)


def test_min_reads_and_min_samples_gate():
    samples = {"a": {18: 2}, "b": {18: 30}, "c": {24: 30}}
    m = decompose.locus_metrics(samples, rng=np.random.default_rng(0))
    assert m["n_samples"] == 2 and np.isnan(m["jsd_excess"])
    assert m["within_mean"] == 0.0
    assert decompose.locus_metrics({"a": {18: 1}})["n_samples"] == 0


def test_jsd_of_identical_and_disjoint_rows():
    assert decompose.jsd(np.array([[3.0, 1.0], [6.0, 2.0]])) == pytest.approx(0)
    assert decompose.jsd(np.array([[5.0, 0.0], [0.0, 5.0]])) == pytest.approx(np.log(2))


def test_bin_alleles_merges_within_one_motif_unit_of_the_mode():
    binned = decompose.bin_alleles({18: 10, 24: 2, 12: 1, 36: 3}, 6)
    assert binned == {18: 13, 36: 3}
    assert decompose.bin_alleles({}, 6) == {}


def test_binning_removes_stutter_driven_entropy():
    rng = np.random.default_rng(0)
    samples = clone(rng, 6, 100, error=0.3)
    raw = decompose.locus_metrics(samples, motif_length=6, rng=rng)
    binned = decompose.locus_metrics(samples, motif_length=6, bin_stutter=True, rng=rng)
    assert binned["within_mean"] == 0 < raw["within_mean"]
    with pytest.raises(ValueError, match="motif_length"):
        decompose.locus_metrics(samples, bin_stutter=True)
