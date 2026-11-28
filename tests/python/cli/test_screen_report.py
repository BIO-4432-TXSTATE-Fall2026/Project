from __future__ import annotations

import pytest

# intruder lives in the catalog environment: `pixi run -e test-catalog pytest`.
pytest.importorskip("intruder.trcore.motifs")

from hmp_project.cli import main
from hmp_project.cli.screen_report import (
    dust_score,
    read_counts,
    read_groups,
    report,
    rule_rates,
)

HEADER = (
    "locus_id\tspec\tgenome\tcontig\tstart\tend\tmotif\tmotif_length\trep_length\tpurity"
    "\tn_calls\tmotifs\tleft_anchor\tright_anchor\n"
)
COMPLEX = "ACGTTGCAAGCTCGATCGGA"


def row(locus: str, spec: str, motif: str = "AT", anchor: str = COMPLEX, rep: int = 12) -> str:
    return (
        f"{locus}\t{spec}\tg\tc\t100\t{100 + rep}\t{motif}\t{len(motif)}\t{rep}\t1.0\t1\t{motif}"
        f"\t{anchor}\t{COMPLEX}\n"
    )


@pytest.fixture
def table(tmp_path):
    path = tmp_path / "tr-loci.tsv"
    path.write_text(
        HEADER
        + row("L000001", "kit")
        + row("L000002", "kit")
        + row("L000003", "hmp-target")
        + row("L000003", "kit")
        + row("L000004", "hmp-target", anchor="A" * 20)
    )
    return path


def screen(tmp_path, name: str, counts: dict[str, int]):
    path = tmp_path / name
    path.write_text("locus_id\tfragments\n" + "".join(f"{k}\t{v}\n" for k, v in counts.items()))
    return path


def test_dust_scores_repeated_triplets():
    assert dust_score("A" * 20) == 9.0
    assert dust_score("ACGT") == 0.0
    assert dust_score(COMPLEX) < 0.5
    assert dust_score("AC") == 0.0


def test_a_group_with_members_of_two_specs_is_both(table):
    groups = {g.locus_id: g for g in read_groups(table)}

    assert len(groups) == 4
    assert groups["L000003"].spec == "both"
    assert groups["L000001"].spec == "kit"


def test_anchor_complexity_takes_the_worse_anchor(table):
    groups = {g.locus_id: g for g in read_groups(table)}

    assert groups["L000004"].anchor_dust == 9.0
    assert groups["L000004"].anchor_entropy == 0.0
    assert groups["L000001"].anchor_entropy > 1.5


def test_rates_count_groups_at_each_threshold(table, tmp_path):
    groups = read_groups(table)
    human = read_counts(
        screen(tmp_path, "h.tsv", {"L000001": 1, "L000002": 5, "L000003": 2}), groups
    )

    rates = rule_rates(groups, human, None, ks=(1, 2, 5), max_dust=1.0)

    assert rates["all"]["a"] == 3 / 4
    assert rates["all"]["b2"] == 2 / 4
    assert rates["all"]["b5"] == 1 / 4
    assert rates["all"]["c"] is None
    assert rates["kit"]["a"] == 2 / 2  # L000001 and L000002; L000003 is "both"
    assert rates["all"]["low_complexity"] == 1 / 4


def test_masked_rules_add_the_low_complexity_drop(table, tmp_path):
    groups = read_groups(table)
    human = read_counts(screen(tmp_path, "h.tsv", {"L000001": 3}), groups)
    masked = read_counts(screen(tmp_path, "m.tsv", {"L000001": 1}), groups)

    rates = rule_rates(groups, human, masked, ks=(1,), max_dust=1.0)

    assert rates["all"]["c"] == 1 / 4
    assert rates["all"]["d"] == 2 / 4


def test_a_screen_of_another_table_is_refused(table, tmp_path):
    with pytest.raises(ValueError, match="L999999"):
        read_counts(screen(tmp_path, "h.tsv", {"L999999": 1}), read_groups(table))


def test_the_report_marks_masked_rules_pending_without_a_masked_screen(table, tmp_path):
    groups = read_groups(table)
    human = read_counts(screen(tmp_path, "h.tsv", {"L000001": 1}), groups)

    text = report(groups, human, None)

    assert "pending" in text
    assert text.splitlines()[1].split("\t")[:2] == ["spec", "groups"]


def test_screen_report_prints_the_report(table, tmp_path, capsys):
    human = screen(tmp_path, "h.tsv", {"L000001": 4})

    main(["screen-report", str(table), f"--human={human}", "--ks=1,3"])

    out = capsys.readouterr().out
    assert "b3" in out and "b10" not in out
