from __future__ import annotations

import json

import pytest

from hmp_project.cli import main
from hmp_project.cli.species import (
    Pair,
    cluster_genomes,
    common_name,
    control_overlaps,
    name_clusters,
    read_skani,
)


def pair(a, b, ani, af=90.0, af_b=None):
    return Pair(a, b, ani, af, af if af_b is None else af_b)


def groups(clusters):
    return [c.genomes for c in clusters]


def test_clusters_are_the_connected_components_at_the_threshold():
    pairs = [pair("a", "b", 99), pair("b", "c", 96), pair("c", "d", 94.9), pair("d", "e", 97)]
    clusters = cluster_genomes("abcdef", pairs)
    assert groups(clusters) == [("a", "b", "c"), ("d", "e"), ("f",)]


def test_a_pair_exactly_at_the_threshold_is_linked():
    assert groups(cluster_genomes("ab", [pair("a", "b", 95.0)])) == [("a", "b")]


def test_the_aligned_fraction_of_the_shorter_genome_decides():
    # The shorter genome has the larger fraction: 60% of it aligns although only 10% of the
    # longer one does, so the pair is linked; with 40% of both sides it is not.
    assert groups(cluster_genomes("ab", [pair("a", "b", 99, 10, 60)])) == [("a", "b")]
    assert groups(cluster_genomes("ab", [pair("a", "b", 99, 40, 40)])) == [("a",), ("b",)]
    assert groups(cluster_genomes("ab", [pair("a", "b", 99, 40, 40)], min_af=30)) == [("a", "b")]


def test_clusters_do_not_depend_on_order():
    pairs = [pair("a", "b", 99), pair("c", "b", 96), pair("d", "e", 97), pair("f", "e", 50)]
    forward = cluster_genomes("abcdefg", pairs)
    backward = cluster_genomes("gfedcba", [pair(p.b, p.a, p.ani) for p in reversed(pairs)])
    assert forward == backward


def test_a_chained_cluster_is_reported_with_its_lowest_ani():
    # a-b and b-c are linked; a-c is reported by skani below the threshold.
    pairs = [pair("a", "b", 97), pair("b", "c", 96), pair("a", "c", 93.5)]
    (cluster,) = cluster_genomes("abc", pairs)
    assert cluster.genomes == ("a", "b", "c")
    assert cluster.chained and cluster.min_ani == 93.5


def test_a_pair_skani_omits_also_marks_a_chain():
    (cluster,) = cluster_genomes("abc", [pair("a", "b", 97), pair("b", "c", 96)])
    assert cluster.chained and cluster.min_ani == 96


def test_a_fully_linked_cluster_is_not_chained():
    pairs = [pair("a", "b", 99), pair("b", "c", 98), pair("a", "c", 97)]
    (cluster,) = cluster_genomes("abc", pairs)
    assert not cluster.chained and cluster.min_ani == 97
    (single,) = cluster_genomes("a", [])
    assert not single.chained and single.min_ani is None


def test_a_pair_with_a_genome_missing_from_the_taxa_is_an_error():
    with pytest.raises(ValueError, match="not the taxa table"):
        cluster_genomes("a", [pair("a", "z", 99)])


def species_of(**names):
    return names


def test_a_cluster_is_named_by_its_most_common_ncbi_name():
    clusters = cluster_genomes("abcd", [pair("a", "b", 99), pair("b", "c", 99), pair("c", "d", 99)])
    species = species_of(a="Segatella copri", b="Segatella copri", c="Prevotella copri",
                         d="Prevotella copri")  # fmt: skip
    # d is an HMP genome: its name does not vote, so the one ncbi vote of c is outvoted.
    names = name_clusters(clusters, species, {"a", "b", "c"})
    assert names[("a", "b", "c", "d")] == "Segatella copri"


def test_a_tie_goes_to_the_alphabetically_first_name():
    assert common_name(["B b", "A a", "B b", "A a"]) == "A a"
    clusters = cluster_genomes("ab", [pair("a", "b", 99)])
    names = name_clusters(clusters, species_of(a="Zeta z", b="Alpha a"), {"a", "b"})
    assert list(names.values()) == ["Alpha a"]


def test_a_cluster_without_ncbi_genomes_keeps_a_marked_common_name():
    clusters = cluster_genomes("abc", [pair("a", "b", 99), pair("b", "c", 99)])
    species = species_of(a="Fusobacterium sp. 3_1_27", b="Fusobacterium sp. 3_1_27",
                         c="Fusobacterium sp. 1_1_41FAA")  # fmt: skip
    assert list(name_clusters(clusters, species, set()).values()) == [
        "cluster:Fusobacterium sp. 3_1_27"
    ]


def test_clusters_that_share_a_name_are_told_apart():
    pairs = [pair("a", "b", 99), pair("c", "d", 99), pair("d", "e", 99)]
    clusters = cluster_genomes("abcdef", pairs)
    species = species_of(a="X x", b="X x", c="X x", d="X x", e="X x", f="X x")
    names = name_clusters(clusters, species, set("abcdef"))
    assert names[("c", "d", "e")] == "X x"
    assert names[("a", "b")] == "X x #2"
    assert names[("f",)] == "X x #3"


def test_overlaps_are_control_genomes_alike_to_a_panel_genome():
    pairs = [
        pair("p1", "c1", 99.95, 98, 99),  # the control is the second of the pair
        pair("c2", "p1", 99.9, 97, 96),
        pair("p1", "p2", 100),  # both panel
        pair("c1", "c2", 100),  # both control
        pair("c1", "p2", 99.89),  # below the cut
    ]
    rows = control_overlaps(pairs, {"c1", "c2"})
    assert rows == [
        {"control": "c1", "panel": "p1", "ani": "99.95", "af_control": "99.0", "af_panel": "98.0"},
        {"control": "c2", "panel": "p1", "ani": "99.90", "af_control": "97.0", "af_panel": "96.0"},
    ]


def test_read_skani_maps_files_to_genomes(tmp_path):
    table = tmp_path / "ani.tsv"
    table.write_text(
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
        "/x/a.fna.gz\t/x/b.fna.gz\t98.5\t90.1\t80.2\tr\tq\n"
    )
    files = {"/x/a.fna.gz": "a", "/x/b.fna.gz": "b"}
    assert read_skani(table, files) == [Pair("a", "b", 98.5, 90.1, 80.2)]
    with pytest.raises(ValueError, match="not in the genome list"):
        read_skani(table, {"/x/a.fna.gz": "a"})
    table.write_text("a\tb\n")
    with pytest.raises(ValueError, match="not a skani edge list"):
        read_skani(table, files)


def test_species_writes_clusters_the_control_table_and_the_overlap(tmp_path):
    specs = {}
    fields = {
        "strains": {"dataset": "ncbi", "accessions": ["GCF_000000001.1"]},
        "hmp-target": {"dataset": "hmp", "prefix": "reference_genomes", "include": ["*"]},
        "control-diverse": {"dataset": "ncbi", "accessions": ["GCF_000000002.1"]},
    }
    for name, spec in fields.items():
        specs[name] = tmp_path / f"{name}.json"
        specs[name].write_text(json.dumps(spec))
    head = "genome\tspec\torganism\tspecies\tgenus\trole\n"
    rows = [
        ("s1", "strains", "Segatella copri", "target"),
        ("h1", "hmp-target", "Prevotella copri", "target"),
        ("h2", "hmp-target", "Fusobacterium sp. 3_1_27", "target"),
        ("c1", "control-diverse", "Segatella copri", "control"),
    ]
    taxa = tmp_path / "taxa.tsv"
    taxa.write_text(
        head + "".join(f"{g}\t{s}\t{o}\t{o}\t{o.split()[0]}\t{r}\n" for g, s, o, r in rows)
    )
    genomes = tmp_path / "genomes.tsv"
    genomes.write_text("".join(f"{g}\t/x/{g}.fna\n" for g, *_ in rows))
    ani = tmp_path / "ani.tsv"
    ani.write_text(
        "Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
        "/x/s1.fna\t/x/h1.fna\t97\t90\t90\tr\tq\n"
        "/x/s1.fna\t/x/c1.fna\t99.99\t99\t99\tr\tq\n"
        "/x/h1.fna\t/x/c1.fna\t97\t90\t90\tr\tq\n"
    )
    out = tmp_path / "out"
    main(
        [
            "species", *map(str, specs.values()), f"--taxa={taxa}", f"--ani={ani}",
            f"--genomes={genomes}", f"--out={out / 'panel.tsv'}",
            f"--control-out={out / 'control.tsv'}", f"--clusters={out / 'clusters.tsv'}",
            f"--overlap={out / 'overlap.tsv'}",
        ]
    )  # fmt: skip

    def read(name):
        return [line.split("\t") for line in (out / name).read_text().splitlines()]

    panel, control = read("panel.tsv"), read("control.tsv")
    assert panel[0][-1] == "species_cluster"
    assert {row[0]: row[-1] for row in panel[1:]} == {
        "s1": "Segatella copri",
        "h1": "Segatella copri",
        "h2": "cluster:Fusobacterium sp. 3_1_27",
    }
    assert {row[0]: row[-1] for row in control[1:]} == {"c1": "Segatella copri"}
    assert [row[3] for row in panel[1:]][:2] == ["Segatella copri", "Prevotella copri"]
    assert read("overlap.tsv")[1] == ["c1", "s1", "99.99", "99.0", "99.0"]
    clusters = {row[0]: row for row in read("clusters.tsv")[1:]}
    assert clusters["Segatella copri"][1:5] == ["3", "2", "97.00", "false"]
