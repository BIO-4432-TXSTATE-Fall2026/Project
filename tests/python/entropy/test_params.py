"""``nextflow.config``'s ``entropy_*`` params equal :mod:`hmp_project.entropy.params`."""

import re
from pathlib import Path

import pytest

from hmp_project.entropy import params

CONFIG = Path(__file__).resolve().parents[3] / "nextflow.config"

EXPECTED = {
    "entropy_min_reads": params.MIN_READS,
    "entropy_min_samples": params.MIN_SAMPLES,
    "entropy_n_match": params.N_MATCH,
    "entropy_n_rep": params.N_REP,
    "entropy_n_perm": params.N_PERM,
    "entropy_thin_fractions": params.THIN_FRACTIONS,
    "entropy_salter_min_loci": params.SALTER_MIN_LOCI,
    "entropy_salter_min_fragments": params.SALTER_MIN_FRAGMENTS,
    "entropy_salter_min_runs": params.SALTER_MIN_RUNS,
    "entropy_sensitivity_min_reads": params.SENSITIVITY_MIN_READS,
    "entropy_sensitivity_min_samples": params.SENSITIVITY_MIN_SAMPLES,
    "entropy_stutter_min_locus_samples": params.STUTTER_MIN_LOCUS_SAMPLES,
    "entropy_seed": params.SEED,
}


PREMISE = {
    "premise_l": params.PREMISE_L,
    "premise_r": params.PREMISE_R,
    "premise_min_samples": params.PREMISE_MIN_SAMPLES,
    "premise_n_perm": params.PREMISE_N_PERM,
    "premise_n_boot": params.PREMISE_N_BOOT,
    "premise_seed": params.PREMISE_SEED,
    "premise_alpha": params.PREMISE_ALPHA,
    "premise_min_cohorts": params.PREMISE_MIN_COHORTS,
    "premise_pass_share": params.PREMISE_PASS_SHARE,
}


@pytest.mark.parametrize("name", PREMISE)
def test_config_matches_premise_params(name):
    match = re.search(rf"^\s*{name}\s*=\s*(\S+)\s*$", CONFIG.read_text(), re.MULTILINE)
    assert match, f"{name} is not set in nextflow.config"
    assert float(match.group(1)) == PREMISE[name]


def test_config_sets_no_other_premise_param():
    names = set(re.findall(r"^\s*(premise_\w+)\s*=", CONFIG.read_text(), re.MULTILINE))
    assert names == {*PREMISE, "premise_control_alleles", "premise_control_groups"}


LADDER = {
    "entropy_subjects_n_perm": params.SUBJECT_N_PERM,
    "ladder_species": params.LADDER_SPECIES,
    "ladder_n_boot": params.LADDER_N_BOOT,
    "ladder_min_informative": params.LADDER_MIN_INFORMATIVE,
    "ladder_min_excess": params.LADDER_MIN_EXCESS,
}


@pytest.mark.parametrize("name", LADDER)
def test_config_matches_ladder_params(name):
    match = re.search(rf"^\s*{name}\s*=\s*(.+?)\s*$", CONFIG.read_text(), re.MULTILINE)
    assert match, f"{name} is not set in nextflow.config"
    raw = match.group(1).strip("'\"")
    expected = LADDER[name]
    assert (raw if isinstance(expected, str) else float(raw)) == expected


def config_value(name: str) -> int | tuple[float, ...]:
    match = re.search(rf"^\s*{name}\s*=\s*(.+?)\s*$", CONFIG.read_text(), re.MULTILINE)
    assert match, f"{name} is not set in nextflow.config"
    raw = match.group(1).strip("'\"")
    numbers = [float(x) for x in raw.split()]
    if len(numbers) == 1 and "'" not in match.group(1):
        return int(numbers[0])
    return tuple(int(n) if n.is_integer() and "." not in raw else n for n in numbers)


@pytest.mark.parametrize("name", EXPECTED)
def test_config_matches_params(name):
    expected = EXPECTED[name]
    got = config_value(name)
    if isinstance(expected, tuple):
        assert tuple(float(x) for x in got) == tuple(float(x) for x in expected)
    else:
        assert got == expected


def test_config_sets_no_other_entropy_param():
    names = set(re.findall(r"^\s*(entropy_\w+)\s*=", CONFIG.read_text(), re.MULTILINE))
    assert names == {*EXPECTED, "entropy_subjects_n_perm"}


def test_library_defaults_use_params():
    import inspect

    from hmp_project.entropy.decompose import locus_metrics

    signature = inspect.signature(locus_metrics).parameters
    assert signature["min_reads"].default == params.MIN_READS
    assert signature["min_samples"].default == params.MIN_SAMPLES
    assert signature["n_match"].default == params.N_MATCH
    assert signature["n_rep"].default == params.N_REP
    assert signature["n_perm"].default == params.N_PERM
