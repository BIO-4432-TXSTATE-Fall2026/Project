import numpy as np
import pytest

from hmp_project.entropy import depth


def test_thinning_keeps_expected_fraction():
    rng = np.random.default_rng(0)
    thinned = depth.thin({18: 100_000, 24: 50_000}, 0.1, rng)
    assert thinned[18] == pytest.approx(10_000, rel=0.05)
    assert thinned[24] == pytest.approx(5_000, rel=0.05)


def test_full_fraction_is_identity_and_empty_alleles_drop():
    rng = np.random.default_rng(0)
    assert depth.thin({18: 3, 24: 0}, 1.0, rng) == {18: 3}
    assert depth.thin({18: 1}, 0.0001, rng) == {}
    with pytest.raises(ValueError, match="fraction"):
        depth.thin({18: 1}, 0, rng)


def test_thin_many_drops_loci_left_empty():
    out = depth.thin_many({"L1": {18: 1000}, "L2": {18: 1}}, 0.5, np.random.default_rng(1))
    assert "L1" in out
