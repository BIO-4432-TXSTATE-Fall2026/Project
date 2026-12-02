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


GENOTYPE_HEADER = "genome\tlocus_id\tcall\tgaps\n"


def write_genotypes(tmp, rows: str = "") -> str:
    (tmp / "genotypes.tsv").write_text(GENOTYPE_HEADER + rows)
    return f"--genotypes={tmp / 'genotypes.tsv'}"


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
            write_genotypes(tmp),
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


def poly_world(tmp_path, role_a: str = "target", role_b: str = "bongori", extra_rows: str = ""):
    """Two species of 4 genomes each (``s1``-``s4`` of Alpha alpha, ``t1``-``t4`` of Beta
    beta), and a species ``u`` of one genome, with five loci:

    - L1: every Alpha genome, two lengths (polymorphic);
    - L2: every Alpha genome, one length (monomorphic);
    - L3: one Alpha genome (rare);
    - L4: every Alpha genome, two lengths (polymorphic) -- as is L11 in Beta;
    - L12-L14: Beta's counterparts of L2-L4, with L14 monomorphic;
    - L5: in the small species only, one length (ineligible, passed through).

    A locus belongs to one species, as the grouping makes it when the species differ.
    ``extra_rows`` are appended to the loci table. Each member row also yields the
    ``single:<length>`` genotype call ``genotype`` would make for it, returned as rows.
    """

    def row(locus, genome, spec, length):
        nonlocal calls
        calls += f"{genome}\t{locus}\tsingle:{length}\t{length}\n"
        return (
            f"{locus}\t{spec}\t{genome}\tc1\t100\t{100 + length}\tAC\t2\t{length}\t1.0\t1\tAC"
            "\tAAAA\tCCCC\n"
        )

    rows = ""
    calls = ""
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
            base = 0 if prefix == "s" else 10
            rows += row(f"L{base + 1:06d}", genome, spec, 12 + 6 * (i % 2))
            rows += row(f"L{base + 2:06d}", genome, spec, 12)
            if i == 1:
                rows += row(f"L{base + 3:06d}", genome, spec, 12)
            if prefix == "s":
                rows += row("L000004", genome, spec, 12 + 3 * (i % 2))
            else:
                rows += row("L000014", genome, spec, 12)
    taxa += "u1\tkit\tGamma gamma\tGamma gamma\tGamma\tkit\tGamma gamma\n"
    rows += row("L000005", "u1", "kit", 12)
    table = tmp_path / "tr-loci.tsv"
    table.write_text(LOCI_HEADER + rows + extra_rows)
    fasta = tmp_path / "tr-loci.fa"
    ids = [1, 2, 3, 4, 5, 11, 12, 13, 14, 21, 22]
    fasta.write_text("".join(f">L{i:06d}|x|c1:0-9\nAAA\n" for i in ids))
    return table, fasta, taxa, calls


def run_poly(tmp_path, *extra, genotype_rows: str = "", extra_rows: str = "", **roles):
    table, fasta, taxa, calls = poly_world(tmp_path, extra_rows=extra_rows, **roles)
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
            write_genotypes(tmp_path, calls + genotype_rows),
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
        "L000001": {("s", "polymorphic")},
        "L000002": {("s", "monomorphic")},
        "L000003": {("s", "rare")},
        "L000004": {("s", "polymorphic")},
        "L000005": {("u", "ineligible")},
        "L000011": {("t", "polymorphic")},
        "L000012": {("t", "monomorphic")},
        "L000013": {("t", "rare")},
        "L000014": {("t", "monomorphic")},
    }
    assert summary["Alpha alpha"] == {
        "species": "Alpha alpha",
        "genomes": "4",
        "eligible": "true",
        "loci_seen": "4",
        "core_loci": "3",
        "polymorphic_core_loci": "2",
        "nonspecific_loci": "0",
        "multicopy_loci": "0",
        "kept": "2",
    }
    assert summary["Beta beta"]["polymorphic_core_loci"] == "1"
    gamma = summary["Gamma gamma"]
    assert (gamma["eligible"], gamma["loci_seen"], gamma["kept"]) == ("false", "1", "1")


def test_the_gate_holds_every_locus_that_passes_the_human_screen(tmp_path):
    run_poly(tmp_path)
    records = (tmp_path / "tr-gate.fa").read_text().splitlines()[::2]
    assert [r.split("|")[0] for r in records] == [
        f">L{i:06d}" for i in (1, 2, 3, 4, 5, 11, 12, 13, 14)
    ]


def test_the_gate_does_not_depend_on_the_polymorphism_thresholds(tmp_path):
    run_poly(tmp_path)
    strict = tmp_path / "strict"
    strict.mkdir()
    run_poly(strict, "--min-alleles=3", "--min-presence=0.9", "--min-genomes=1")
    assert (tmp_path / "tr-gate.fa").read_text() == (strict / "tr-gate.fa").read_text()


def test_the_gate_and_table_drop_only_human_hits(tmp_path):
    table, fasta, taxa, calls = poly_world(tmp_path)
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
            write_genotypes(tmp_path, calls),
            f"--table={tmp_path / 'tr-panel.tsv'}",
            f"--gate-out={tmp_path / 'tr-gate.fa'}",
            f"--species-summary={tmp_path / 'species.tsv'}",
            "--min-genomes=4",
        ]
    )
    records = (tmp_path / "tr-gate.fa").read_text().splitlines()[::2]
    assert [r.split("|")[0] for r in records] == [
        f">L{i:06d}" for i in (1, 3, 4, 5, 11, 12, 13, 14)
    ]
    lines = (tmp_path / "tr-panel.tsv").read_text().splitlines()[1:]
    assert {line.split("\t")[0] for line in lines} == {
        f"L{i:06d}" for i in (1, 3, 4, 5, 11, 12, 13, 14)
    }


def test_the_species_summary_counts_kept_after_the_human_screen(tmp_path):
    table, fasta, taxa, calls = poly_world(tmp_path)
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
            write_genotypes(tmp_path, calls),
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


def test_presence_and_alleles_come_from_the_genotype_calls(tmp_path):
    # L000003 is catalogued in s1 only, but the genome search finds it in every Alpha
    # genome with two gap lengths: alleles the finder missed still count.
    calls = "s2\tL000003\tsingle:9\t9\ns3\tL000003\tsingle:12\t12\ns4\tL000003\tsingle:9\t9\n"
    kept, summary = run_poly(tmp_path, genotype_rows=calls)
    assert statuses(kept)["L000003"] == {"polymorphic"}
    assert summary["Alpha alpha"]["polymorphic_core_loci"] == "3"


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


def extra_row(locus: str, genome: str, length: int) -> str:
    return (
        f"{locus}\tx\t{genome}\tc1\t100\t{100 + length}\tAC\t2\t{length}\t1.0\t1\tAC\tAAAA\tCCCC\n"
    )


def statuses(kept):
    return {locus: {s for _, s in found} for locus, found in kept.items()}


def test_a_locus_spanning_two_species_is_nonspecific_on_every_member_row(tmp_path):
    rows = extra_row("L000021", "s1", 12) + extra_row("L000021", "t1", 12)
    kept, summary = run_poly(tmp_path, extra_rows=rows)
    assert kept["L000021"] == {("s", "nonspecific"), ("t", "nonspecific")}
    assert summary["Alpha alpha"]["nonspecific_loci"] == "1"
    assert summary["Beta beta"]["nonspecific_loci"] == "1"
    assert summary["Alpha alpha"]["kept"] == "2"


def test_a_foreign_genome_with_a_single_or_multi_call_makes_a_locus_nonspecific(tmp_path):
    calls = "t1\tL000002\tsingle:20\t20\nt2\tL000001\tmulti\t20,30\n"
    kept, summary = run_poly(tmp_path, genotype_rows=calls)
    found = statuses(kept)
    assert found["L000001"] == {"nonspecific"}
    assert found["L000002"] == {"nonspecific"}
    assert found["L000004"] == {"polymorphic"}
    assert summary["Alpha alpha"]["nonspecific_loci"] == "2"
    # L000001 was the only polymorphic Alpha locus besides L000004.
    assert summary["Alpha alpha"]["kept"] == "1"


def test_an_edge_call_in_a_foreign_genome_is_ignored(tmp_path):
    kept, summary = run_poly(tmp_path, genotype_rows="t1\tL000002\tedge\t\n")
    assert statuses(kept)["L000002"] == {"monomorphic"}
    assert summary["Alpha alpha"]["nonspecific_loci"] == "0"


def test_a_multi_call_in_the_loci_own_species_makes_it_multicopy(tmp_path):
    kept, summary = run_poly(tmp_path, genotype_rows="s1\tL000001\tmulti\t20,30\n")
    assert statuses(kept)["L000001"] == {"multicopy"}
    assert summary["Alpha alpha"]["multicopy_loci"] == "1"
    assert summary["Alpha alpha"]["nonspecific_loci"] == "0"
    assert summary["Alpha alpha"]["kept"] == "1"


def test_two_member_rows_of_one_genome_make_a_locus_multicopy_not_polymorphic(tmp_path):
    # s1 has two copies of L000002, of different lengths; the other genomes have one.
    kept, summary = run_poly(tmp_path, extra_rows=extra_row("L000002", "s1", 30))
    assert statuses(kept)["L000002"] == {"multicopy"}
    assert summary["Alpha alpha"]["multicopy_loci"] == "1"
    assert summary["Alpha alpha"]["polymorphic_core_loci"] == "2"


def test_nonspecific_wins_over_multicopy(tmp_path):
    calls = "s1\tL000001\tmulti\t20,30\nt1\tL000001\tsingle:20\t20\n"
    kept, _ = run_poly(tmp_path, genotype_rows=calls)
    assert statuses(kept)["L000001"] == {"nonspecific"}


def test_an_ineligible_species_loci_are_kept_unless_overridden(tmp_path):
    kept, summary = run_poly(tmp_path, genotype_rows="u1\tL000005\tmulti\t20,30\n")
    assert statuses(kept)["L000005"] == {"multicopy"}
    assert summary["Gamma gamma"]["kept"] == "0"
    assert summary["Gamma gamma"]["multicopy_loci"] == "1"


def test_the_gate_keeps_nonspecific_and_multicopy_loci(tmp_path):
    run_poly(tmp_path, genotype_rows="s1\tL000001\tmulti\t20,30\nt1\tL000002\tsingle:20\t20\n")
    records = (tmp_path / "tr-gate.fa").read_text().splitlines()[::2]
    assert len(records) == 9 and ">L000001" in {r.split("|")[0] for r in records}


def test_genotypes_naming_an_unknown_locus_or_genome_are_refused(tmp_path):
    with pytest.raises(SystemExit, match="L999999"):
        run_poly(tmp_path, genotype_rows="s1\tL999999\tmulti\t1,2\n")
    other = tmp_path / "other"
    other.mkdir()
    with pytest.raises(SystemExit, match="zz"):
        run_poly(other, genotype_rows="zz\tL000001\tsingle:20\t20\n")
