"""``nextflow.config``'s ``classify_*`` params equal :mod:`hmp_project.classify.params`."""

import re
from pathlib import Path

import pytest

from hmp_project.classify import params

CONFIG = Path(__file__).resolve().parents[3] / "nextflow.config"

EXPECTED = {
    "classify_seed": params.SEED,
    "classify_min_rows_per_class": params.MIN_ROWS_PER_CLASS,
    "classify_min_genera_per_class": params.MIN_GENERA_PER_CLASS,
    "classify_n_boot": params.N_BOOT,
    "classify_n_sim": params.N_SIM,
    "classify_decontam_threshold": params.DECONTAM_THRESHOLD,
    "classify_loci": params.LOCI,
}


def config_value(name: str) -> float | str:
    match = re.search(rf"^\s*{name}\s*=\s*(.+?)\s*$", CONFIG.read_text(), re.MULTILINE)
    assert match, f"{name} is not set in nextflow.config"
    text = match.group(1)
    return text[1:-1] if text[0] == "'" else float(text)


@pytest.mark.parametrize("name", EXPECTED)
def test_config_matches_params(name):
    assert config_value(name) == EXPECTED[name]


def test_config_sets_no_other_classify_param():
    names = set(re.findall(r"^\s*(classify_\w+)\s*=", CONFIG.read_text(), re.MULTILINE))
    assert names == set(EXPECTED)
