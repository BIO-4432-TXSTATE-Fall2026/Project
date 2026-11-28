import numpy as np
import pytest

from hmp_project.entropy import tables


def write(path, header, rows):
    path.write_text("\n".join(["\t".join(header), *("\t".join(map(str, r)) for r in rows)]) + "\n")


@pytest.fixture
def inputs(tmp_path):
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "genome", "motif_length", "genera", "role", "shared"],
        [
            ["L1", "g1", 6, "Streptococcus", "target", "false"],
            ["L2", "g2", 6, "Ralstonia", "kit", "false"],
            ["L3", "g3", 3, "Ralstonia;Bradyrhizobium", "kit", "true"],
        ],
    )
    write(
        tmp_path / "samples.tsv",
        list(tables.SAMPLE_COLUMNS),
        [
            ["H1", "hmp", "tongue", "BI", "", ""],
            ["H2", "hmp", "tongue", "BI", "", ""],
            ["E1", "salter", "", "UBP", "QIAGEN", 1],
            ["W1", "salter", "", "UBP", "", ""],
        ],
    )
    write(
        tmp_path / "filter.tsv",
        ["sample", "reads_seen"],
        [["H1", 1000], ["H2", 2000], ["E1", 50], ["W1", 10]],
    )
    write(
        tmp_path / "alleles.tsv",
        ["sample", "locus_id", "allele_bp", "reads"],
        [
            ["H1", "L1", 18, 5],
            ["H1", "L1", 24, 4],
            ["H2", "L1", 18, 6],
            ["E1", "L2", 12, 9],
            ["W1", "L2", 12, 3],
        ],
    )
    write(
        tmp_path / "spiked.tsv",
        ["sample", "locus_id", "allele_bp", "reads"],
        [["H1+g2@100", "L1", 18, 5], ["H1+g2@100", "L2", 12, 7]],
    )
    write(
        tmp_path / "labels.tsv",
        [
            "sample",
            "host",
            "batch",
            "depth",
            "locus_id",
            "genome",
            "spike_reads",
            "host_reads",
            "panel_member",
        ],
        [
            ["H1+g2@100", "H1", "b1", 100, "L1", "g2", 0, 5, "false"],
            ["H1+g2@100", "H1", "b1", 100, "L2", "g2", 7, 0, "true"],
        ],
    )
    return tmp_path


def test_panel_columns_are_read(inputs):
    panel = tables.read_panel(inputs / "panel.tsv")
    assert panel["L1"].genus == "Streptococcus" and not panel["L1"].shared
    assert panel["L3"].shared and panel["L3"].genus == ""


def test_cohorts_and_spike_loci(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv",
        inputs / "samples.tsv",
        inputs / "filter.tsv",
        inputs / "spiked.tsv",
        inputs / "labels.tsv",
    )
    cohorts = {s.name: s.cohorts for s in samples}
    assert cohorts["H1"] == ("hmp:tongue",)
    assert cohorts["E1"] == ("salter:QIAGEN", "salter:all")
    assert cohorts["W1"] == ("water",)
    assert cohorts["H1+g2@100"] == ("spike:b1",)
    grouped = tables.cohort_loci(samples)
    assert set(grouped["spike:b1"]) == {"L2"}
    assert set(grouped["salter:all"]) == {"L2"}


def test_locus_and_sample_locus_tables(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv"
    )
    panel = tables.read_panel(inputs / "panel.tsv")
    rows = tables.locus_table(samples, panel, min_samples=2, rng=np.random.default_rng(0))
    by = {(r["cohort"], r["locus_id"]): r for r in rows}
    row = by[("hmp:tongue", "L1")]
    assert row["role"] == "target" and row["genus"] == "Streptococcus"
    assert row["median_depth"] == 1500 and row["n_samples"] == 2 and row["n_match"] == 2
    assert by[("water", "L2")]["n_samples"] == 1
    per_sample = tables.sample_locus_table(samples)
    h1 = next(r for r in per_sample if r["sample"] == "H1")
    assert h1["reads"] == 9 and h1["n_alleles"] == 2 and h1["modal_allele"] == 18
    assert h1["contaminant"] == ""
    out = inputs / "locus.tsv"
    assert tables.write_tsv(out, tables.LOCUS_COLUMNS, rows) == len(rows)
    assert "NA" in out.read_text()


def test_unknown_sample_is_an_error(inputs):
    write(inputs / "samples.tsv", list(tables.SAMPLE_COLUMNS), [["H1", "hmp", "t", "BI", "", ""]])
    with pytest.raises(ValueError, match="not in"):
        tables.load_samples(inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv")


def test_thinned_scales_depth(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv"
    )
    half = tables.thinned(samples, 0.5, np.random.default_rng(0))
    assert {s.name: s.depth for s in half} == {"E1": 25, "H1": 500, "H2": 1000, "W1": 5}
