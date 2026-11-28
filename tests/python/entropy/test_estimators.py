import numpy as np
import pytest

from hmp_project.entropy import estimators

# Reference values from R `entropy::entropy.ChaoShen`, `entropy.plugin` and
# `entropy.MillerMadow` (entropy package, nats).
REFERENCE = [
    ([5, 3, 1, 1, 2], 1.686698319502157, 1.424129917346773, 1.590796584013440),
    ([10, 1, 1, 1], 1.227216459283781, 0.793730055158425, 0.909114670543040),
    ([1, 1, 1, 1], 3.046482035086619, 1.386294361119891, 1.761294361119891),
    ([20, 10, 5, 2, 1, 1], 1.416812918356831, 1.294998048070398, 1.359100612172963),
    ([7, 7], 0.693189489488747, 0.693147180559945, 0.728861466274231),
    ([3, 1], 0.892267362350930, 0.562335144618808, 0.687335144618808),
]


@pytest.mark.parametrize(("counts", "chao", "plug", "madow"), REFERENCE)
def test_matches_r_entropy_package(counts, chao, plug, madow):
    assert estimators.chao_shen(counts) == pytest.approx(chao, abs=1e-9)
    assert estimators.plugin(counts) == pytest.approx(plug, abs=1e-9)
    assert estimators.miller_madow(counts) == pytest.approx(madow, abs=1e-9)


@pytest.mark.parametrize(
    "estimator", [estimators.plugin, estimators.miller_madow, estimators.chao_shen]
)
def test_degenerate_cases_are_zero(estimator):
    assert estimator([40]) == 0.0
    assert estimator([40, 0, 0]) == 0.0
    assert estimator([1]) == 0.0
    assert estimator([]) == 0.0


@pytest.mark.parametrize(
    "estimator", [estimators.plugin, estimators.miller_madow, estimators.chao_shen]
)
def test_uniform_with_large_n_is_log_k(estimator):
    assert estimator([100_000] * 8) == pytest.approx(np.log(8), abs=1e-3)


def test_negative_counts_rejected():
    with pytest.raises(ValueError, match="negative"):
        estimators.plugin([3, -1])


def test_bootstrap_se_shrinks_with_depth():
    shallow = estimators.bootstrap_se([6, 3, 2, 1], rng=np.random.default_rng(1))
    deep = estimators.bootstrap_se([600, 300, 200, 100], rng=np.random.default_rng(1))
    assert deep < shallow
    assert estimators.bootstrap_se([50]) == 0.0
