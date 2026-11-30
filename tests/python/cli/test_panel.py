from __future__ import annotations

import pytest

from hmp_project.cli import main

LOCI_HEADER = (
    "locus_id\tspec\tgenome\tcontig\tstart\tend\tmotif\tmotif_length\trep_length\tpurity"
    "\tn_calls\tmotifs\tleft_anchor\tright_anchor\n"
)


def loci_row(locus: str, genome: str, spec: str = "hmp-target") -> str:
    return f"{locus}\t{spec}\t{genome}\tc1\t100\t112\tAC\t2\t12\t1.0\t1\tAC\tAAAA\tCCCC\n"


@pytest.fixture
def inputs(tmp_path):
    table = tmp_path / "tr-loci.tsv"
    table.write_text(
        LOCI_HEADER
        + loci_row("L000001", "a")
        + loci_row("L000001", "b")
        + loci_row("L000002", "a")
        + loci_row("L000003", "c", "kit")
    )
    fasta = tmp_path / "tr-loci.fa"
    fasta.write_text(
        ">L000001|a|c1:50-162\nAAA\n>L000001|b|c1:50-162\nAAT\n"
        ">L000002|a|c1:0-9\nCCC\n>L000003|c|c1:0-9\nGGG\n"
    )
    return tmp_path, table, fasta


TAXA = (
    "genome\tspec\torganism\tspecies\tgenus\trole\n"
    "a\thmp-target\tStreptococcus mitis\tStreptococcus mitis\tStreptococcus\ttarget\n"
    "b\thmp-target\tPrevotella melaninogenica\tPrevotella melaninogenica\tPrevotella\ttarget\n"
    "c\tkit\tBradyrhizobium japonicum\tBradyrhizobium japonicum\tBradyrhizobium\tkit\n"
)


def run_panel(inputs, human: str, mock: str, taxa: str = TAXA) -> tuple:
    tmp, table, fasta = inputs
    (tmp / "taxa.tsv").write_text(taxa)
    (tmp / "human.tsv").write_text(human)
    (tmp / "mock.tsv").write_text(mock)
    main(
        [
            "panel",
            str(table),
            str(fasta),
            f"--human={tmp / 'human.tsv'}",
            f"--mock={tmp / 'mock.tsv'}",
            f"--taxa={tmp / 'taxa.tsv'}",
            f"--table={tmp / 'tr-panel.tsv'}",
            f"--out={tmp / 'tr-panel.fa'}",
        ]
    )
    return (tmp / "tr-panel.tsv").read_text().splitlines(), (tmp / "tr-panel.fa").read_text()


def test_a_human_hit_excludes_the_whole_group(inputs):
    table, fasta = run_panel(
        inputs,
        human="locus_id\tfragments\nL000001\t3\n",
        mock="locus_id\tfragments\n",
    )

    assert [line.split("\t")[0] for line in table[1:]] == ["L000002", "L000003"]
    # Every record of the excluded group goes, the kept groups' stay in order.
    assert fasta == ">L000002|a|c1:0-9\nCCC\n>L000003|c|c1:0-9\nGGG\n"


def test_the_mock_screen_annotates_and_never_excludes(inputs):
    table, _ = run_panel(
        inputs,
        human="locus_id\tfragments\n",
        mock="locus_id\tfragments\nL000002\t5\n",
    )

    header = table[0].split("\t")
    assert header[:14] == LOCI_HEADER.rstrip("\n").split("\t")
    assert header[14:16] == ["human_fragments", "mock_fragments"]
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in table[1:]]
    assert [r["locus_id"] for r in rows] == ["L000001", "L000001", "L000002", "L000003"]
    assert [r["mock_fragments"] for r in rows] == ["0", "0", "5", "0"]
    assert {r["human_fragments"] for r in rows} == {"0"}


def test_a_screen_from_another_table_is_refused(inputs):
    with pytest.raises(SystemExit, match="human screen names loci not in"):
        run_panel(inputs, human="locus_id\tfragments\nL009999\t1\n", mock="locus_id\tfragments\n")


def test_each_group_is_labelled_with_its_genera_role_and_whether_it_is_shared(inputs):
    table, _ = run_panel(inputs, human="locus_id\tfragments\n", mock="locus_id\tfragments\n")

    header = table[0].split("\t")
    assert header[16:] == ["genera", "role", "shared"]
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in table[1:]]
    labels = {r["locus_id"]: (r["genera"], r["role"], r["shared"]) for r in rows}
    # L000001 spans a and b: two genera, one role. Every member row carries the label.
    assert labels == {
        "L000001": ("Prevotella;Streptococcus", "target", "true"),
        "L000002": ("Streptococcus", "target", "false"),
        "L000003": ("Bradyrhizobium", "kit", "false"),
    }
    assert [r["genera"] for r in rows if r["locus_id"] == "L000001"] == [
        "Prevotella;Streptococcus"
    ] * 2


def test_a_group_mixing_roles_joins_them(inputs):
    taxa = TAXA.replace(
        "c\tkit\tBradyrhizobium japonicum\tBradyrhizobium japonicum\tBradyrhizobium\tkit",
        "c\tkit\tStreptococcus mitis\tStreptococcus mitis\tStreptococcus\tkit",
    ).replace(
        "b\thmp-target\tPrevotella melaninogenica\tPrevotella melaninogenica\tPrevotella\ttarget",
        "b\tkit\tStreptococcus mitis\tStreptococcus mitis\tStreptococcus\tkit",
    )
    table, _ = run_panel(
        inputs, human="locus_id\tfragments\n", mock="locus_id\tfragments\n", taxa=taxa
    )
    header = table[0].split("\t")
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in table[1:]]
    first = next(r for r in rows if r["locus_id"] == "L000001")
    assert (first["genera"], first["role"], first["shared"]) == (
        "Streptococcus",
        "kit;target",
        "false",
    )


def test_a_genome_without_a_taxon_is_refused(inputs):
    with pytest.raises(SystemExit, match="genome c of L000003 is not in the taxa table"):
        run_panel(
            inputs,
            human="locus_id\tfragments\n",
            mock="locus_id\tfragments\n",
            taxa="".join(TAXA.splitlines(keepends=True)[:3]),
        )


@pytest.mark.parametrize("bad", ["AXA", "ANA", "aaa"])
def test_panel_refuses_a_non_acgt_record(inputs, bad):
    _, _, fasta = inputs
    fasta.write_text(fasta.read_text().replace("CCC", bad))

    with pytest.raises(SystemExit, match=r"L000002.*non-ACGT"):
        run_panel(inputs, human="locus_id\tfragments\n", mock="locus_id\tfragments\n")


def test_panel_refuses_a_non_acgt_anchor(inputs):
    _, table, _ = inputs
    table.write_text(table.read_text().replace("AAAA\tCCCC", "AANA\tCCCC", 1))

    with pytest.raises(SystemExit, match="left_anchor has non-ACGT"):
        run_panel(inputs, human="locus_id\tfragments\n", mock="locus_id\tfragments\n")


def test_panel_ignores_a_bad_record_of_an_excluded_locus(inputs):
    _, _, fasta = inputs
    fasta.write_text(fasta.read_text().replace("AAA", "AXA", 1))

    _, out = run_panel(
        inputs, human="locus_id\tfragments\nL000001\t1\n", mock="locus_id\tfragments\n"
    )
    assert "X" not in out
