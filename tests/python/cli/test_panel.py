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
    "genome\tspec\torganism\tspecies\tgenus\trole\tspecies_cluster\n"
    "a\thmp-target\tStreptococcus mitis\tStreptococcus mitis\tStreptococcus\ttarget"
    "\tStreptococcus mitis\n"
    "b\thmp-target\tPrevotella melaninogenica\tPrevotella melaninogenica\tPrevotella\ttarget"
    "\tPrevotella melaninogenica\n"
    "c\tkit\tBradyrhizobium japonicum\tBradyrhizobium japonicum\tBradyrhizobium\tkit"
    "\tBradyrhizobium japonicum\n"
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
            f"--gate-out={tmp / 'tr-gate.fa'}",
        ]
    )
    return (tmp / "tr-panel.tsv").read_text().splitlines(), (tmp / "tr-gate.fa").read_text()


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
    assert header[16:] == ["genera", "role", "shared", "poly_status"]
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


def poly_world(tmp_path, role_a: str = "target", role_b: str = "bongori"):
    """Two species of 4 genomes each (``s1``-``s4`` of Alpha alpha, ``t1``-``t4`` of Beta
    beta), and a species ``u`` of one genome, with five loci:

    - L1: every genome, two lengths in each of the big species (polymorphic);
    - L2: every genome, one length (monomorphic);
    - L3: one genome of each big species, two lengths in total (rare);
    - L4: polymorphic in Alpha alpha only;
    - L5: in the small species only, one length (ineligible, passed through).
    """

    def row(locus, genome, spec, length):
        return (
            f"{locus}\t{spec}\t{genome}\tc1\t100\t{100 + length}\tAC\t2\t{length}\t1.0\t1\tAC"
            "\tAAAA\tCCCC\n"
        )

    rows = ""
    taxa = "genome\tspec\torganism\tspecies\tgenus\trole\tspecies_cluster\n"
    for prefix, species, genus, spec in (
        ("s", "Alpha alpha", "Alpha", role_a),
        ("t", "Beta beta", "Beta", role_b),
    ):
        for i in range(1, 5):
            genome = f"{prefix}{i}"
            # The name-based species of s3 is a synonym; the cluster groups it with the rest.
            name = "Alpha synonym" if genome == "s3" else species
            taxa += f"{genome}\t{spec}\t{name}\t{name}\t{genus}\t{spec}\t{species}\n"
            rows += row("L000001", genome, spec, 12 + 6 * (i % 2))
            rows += row("L000002", genome, spec, 12)
            if i == 1:
                rows += row("L000003", genome, spec, 12 if prefix == "s" else 18)
            if prefix == "s":
                rows += row("L000004", genome, spec, 12 + 3 * (i % 2))
            else:
                rows += row("L000004", genome, spec, 12)
    taxa += "u1\tkit\tGamma gamma\tGamma gamma\tGamma\tkit\tGamma gamma\n"
    rows += row("L000005", "u1", "kit", 12)
    table = tmp_path / "tr-loci.tsv"
    table.write_text(LOCI_HEADER + rows)
    fasta = tmp_path / "tr-loci.fa"
    fasta.write_text("".join(f">L00000{i}|x|c1:0-9\nAAA\n" for i in range(1, 6)))
    return table, fasta, taxa


def run_poly(tmp_path, *extra, **roles):
    table, fasta, taxa = poly_world(tmp_path, **roles)
    (tmp_path / "taxa.tsv").write_text(taxa)
    (tmp_path / "human.tsv").write_text("locus_id\tfragments\n")
    (tmp_path / "mock.tsv").write_text("locus_id\tfragments\n")
    main(
        [
            "panel",
            str(table),
            str(fasta),
            f"--human={tmp_path / 'human.tsv'}",
            f"--mock={tmp_path / 'mock.tsv'}",
            f"--taxa={tmp_path / 'taxa.tsv'}",
            f"--table={tmp_path / 'tr-panel.tsv'}",
            f"--gate-out={tmp_path / 'tr-gate.fa'}",
            f"--species-summary={tmp_path / 'species.tsv'}",
            "--min-genomes=4",
            *extra,
        ]
    )
    rows = [line.split("\t") for line in (tmp_path / "tr-panel.tsv").read_text().splitlines()]
    header = rows[0]
    kept = {}
    for values in rows[1:]:
        r = dict(zip(header, values, strict=True))
        kept.setdefault(r["locus_id"], set()).add((r["genome"][0], r["poly_status"]))
    summary = [line.split("\t") for line in (tmp_path / "species.tsv").read_text().splitlines()]
    return kept, {r[0]: dict(zip(summary[0], r, strict=True)) for r in summary[1:]}


def test_the_table_keeps_every_member_row_with_its_poly_status(tmp_path):
    kept, summary = run_poly(tmp_path)
    assert kept == {
        "L000001": {("s", "polymorphic"), ("t", "polymorphic")},
        "L000002": {("s", "monomorphic"), ("t", "monomorphic")},
        "L000003": {("s", "rare"), ("t", "rare")},
        "L000004": {("s", "polymorphic"), ("t", "monomorphic")},
        "L000005": {("u", "ineligible")},
    }
    assert summary["Alpha alpha"] == {
        "species": "Alpha alpha",
        "genomes": "4",
        "eligible": "true",
        "loci_seen": "4",
        "core_loci": "3",
        "polymorphic_core_loci": "2",
        "kept": "2",
    }
    assert summary["Beta beta"]["polymorphic_core_loci"] == "1"
    gamma = summary["Gamma gamma"]
    assert (gamma["eligible"], gamma["loci_seen"], gamma["kept"]) == ("false", "1", "1")


def test_the_gate_holds_every_locus_that_passes_the_human_screen(tmp_path):
    run_poly(tmp_path)
    records = (tmp_path / "tr-gate.fa").read_text().splitlines()[::2]
    assert [r.split("|")[0] for r in records] == [f">L00000{i}" for i in range(1, 6)]


def test_the_gate_does_not_depend_on_the_polymorphism_thresholds(tmp_path):
    run_poly(tmp_path)
    strict = tmp_path / "strict"
    strict.mkdir()
    run_poly(strict, "--min-alleles=3", "--min-presence=0.9", "--min-genomes=1")
    assert (tmp_path / "tr-gate.fa").read_text() == (strict / "tr-gate.fa").read_text()


def test_the_gate_and_table_drop_only_human_hits(tmp_path):
    table, fasta, taxa = poly_world(tmp_path)
    (tmp_path / "taxa.tsv").write_text(taxa)
    (tmp_path / "human.tsv").write_text("locus_id\tfragments\nL000002\t2\n")
    (tmp_path / "mock.tsv").write_text("locus_id\tfragments\n")
    main(
        [
            "panel",
            str(table),
            str(fasta),
            f"--human={tmp_path / 'human.tsv'}",
            f"--mock={tmp_path / 'mock.tsv'}",
            f"--taxa={tmp_path / 'taxa.tsv'}",
            f"--table={tmp_path / 'tr-panel.tsv'}",
            f"--gate-out={tmp_path / 'tr-gate.fa'}",
            f"--species-summary={tmp_path / 'species.tsv'}",
            "--min-genomes=4",
        ]
    )
    records = (tmp_path / "tr-gate.fa").read_text().splitlines()[::2]
    assert [r.split("|")[0] for r in records] == [">L000001", ">L000003", ">L000004", ">L000005"]
    lines = (tmp_path / "tr-panel.tsv").read_text().splitlines()[1:]
    assert {line.split("\t")[0] for line in lines} == {
        "L000001",
        "L000003",
        "L000004",
        "L000005",
    }


def test_the_species_summary_counts_kept_after_the_human_screen(tmp_path):
    table, fasta, taxa = poly_world(tmp_path)
    (tmp_path / "taxa.tsv").write_text(taxa)
    (tmp_path / "human.tsv").write_text("locus_id\tfragments\nL000001\t2\n")
    (tmp_path / "mock.tsv").write_text("locus_id\tfragments\n")
    main(
        [
            "panel",
            str(table),
            str(fasta),
            f"--human={tmp_path / 'human.tsv'}",
            f"--mock={tmp_path / 'mock.tsv'}",
            f"--taxa={tmp_path / 'taxa.tsv'}",
            f"--table={tmp_path / 'tr-panel.tsv'}",
            f"--gate-out={tmp_path / 'tr-gate.fa'}",
            f"--species-summary={tmp_path / 'species.tsv'}",
            "--min-genomes=4",
        ]
    )
    summary = [line.split("\t") for line in (tmp_path / "species.tsv").read_text().splitlines()]
    alpha = dict(zip(summary[0], next(r for r in summary if r[0] == "Alpha alpha"), strict=True))
    # L000001 is polymorphic in Alpha alpha but hit the human screen, so only L000004 is kept.
    assert (alpha["polymorphic_core_loci"], alpha["kept"]) == ("2", "1")


def test_the_polymorphism_status_does_not_depend_on_role(tmp_path):
    first = run_poly(tmp_path, role_a="target", role_b="bongori")
    swapped = tmp_path / "swapped"
    swapped.mkdir()
    second = run_poly(swapped, role_a="bongori", role_b="target")
    assert first == second


def test_the_polymorphism_thresholds_are_options(tmp_path):
    kept, _ = run_poly(tmp_path, "--min-alleles=3")
    assert {s for statuses in kept.values() for _, s in statuses} == {
        "monomorphic",
        "rare",
        "ineligible",
    }
    swept = tmp_path / "presence"
    swept.mkdir()
    _, summary = run_poly(swept, "--min-presence=0.2")
    # L000003 is in one genome of four: core at 0.2, and monomorphic there.
    assert summary["Alpha alpha"]["core_loci"] == "4"
    assert summary["Alpha alpha"]["kept"] == "2"
