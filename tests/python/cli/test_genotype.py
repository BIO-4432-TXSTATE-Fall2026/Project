from __future__ import annotations

import csv
import random

import pytest

pytest.importorskip("numpy")

from hmp_project.cli import genotype as G
from hmp_project.cli import main

COMPLEMENT = str.maketrans("ACGT", "TGCA")
LEFT = "ACGTTGCAAGGCTTAACCGG"
RIGHT = "TTGACCATGGCAATCGGTAC"


def rc(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def unique(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def mutate(sequence: str, *positions: int) -> str:
    out = list(sequence)
    for p in positions:
        out[p] = "ACGT"[("ACGT".index(out[p]) + 1) % 4]
    return "".join(out)


def locus(locus_id: str = "L1", left: str = LEFT, right: str = RIGHT, max_gap: int = 62):
    return G.Locus(locus_id, left, right, max_gap)


def call_of(contigs: list[str], **kwargs) -> str:
    """The call at one locus (``L1``, the default) in a genome of ``contigs``."""
    loci = [kwargs.pop("locus", locus())]
    index = G.AnchorIndex(loci, kwargs.pop("mismatches", 2))
    named = [(f"c{i}", s) for i, s in enumerate(contigs)]
    return str(G.genotype_contigs(index, named).get(0, G.ABSENT))


@pytest.fixture
def pad():
    rng = random.Random(7)
    return lambda n=100: unique(rng, n)


def test_a_tract_between_the_anchors_is_single_with_its_gap(pad):
    assert call_of([pad() + LEFT + "CA" * 8 + RIGHT + pad()]) == "single:16"


def test_a_contracted_allele_reads_as_a_gap_not_as_absent(pad):
    assert call_of([pad() + LEFT + RIGHT + pad()]) == "single:0"
    assert call_of([pad() + LEFT + "CA" + RIGHT + pad()]) == "single:2"
    assert call_of([pad() + LEFT + "CACA" + RIGHT + pad()]) == "single:4"


def test_the_other_strand_is_read_the_same(pad):
    assert call_of([pad() + rc(LEFT + "CA" * 5 + RIGHT) + pad()]) == "single:10"
    assert call_of([pad() + rc(LEFT + RIGHT) + pad()]) == "single:0"


def test_anchors_in_the_wrong_order_or_orientation_are_absent(pad):
    assert call_of([pad() + RIGHT + "CA" * 5 + LEFT + pad()]) == "absent"
    assert call_of([pad() + LEFT + "CA" * 5 + rc(RIGHT) + pad()]) == "absent"


@pytest.mark.parametrize("where", [(3,), (3, 17)])
def test_up_to_two_substitutions_per_anchor_are_found(pad, where):
    genome = pad() + mutate(LEFT, *where) + "CA" * 6 + mutate(RIGHT, *where) + pad()
    assert call_of([genome]) == "single:12"


def test_three_substitutions_in_an_anchor_are_not_found(pad):
    assert call_of([pad() + mutate(LEFT, 1, 9, 17) + "CA" * 6 + RIGHT + pad()]) == "absent"
    assert call_of([pad() + LEFT + "CA" * 6 + mutate(RIGHT, 0, 8, 19) + pad()]) == "absent"


def test_the_mismatch_limit_is_the_argument(pad):
    genome = pad() + mutate(LEFT, 1, 9, 17) + "CA" * 6 + RIGHT + pad()
    assert call_of([genome], mismatches=3) == "single:12"
    assert call_of([pad() + mutate(LEFT, 4) + RIGHT + pad()], mismatches=0) == "absent"
    assert call_of([pad() + LEFT + RIGHT + pad()], mismatches=0) == "single:0"
    assert call_of([pad() + mutate(LEFT, 4) + RIGHT + pad()], mismatches=1) == "single:0"


def test_a_gap_longer_than_max_gap_is_absent(pad):
    near = pad() + LEFT + "CA" * 31 + RIGHT + pad()
    far = pad() + LEFT + "CA" * 32 + RIGHT + pad()
    assert call_of([near]) == "single:62"
    assert call_of([far]) == "absent"
    assert call_of([far], locus=locus(max_gap=64)) == "single:64"


def test_two_copies_are_multi_and_list_each_gap(pad):
    genome = pad() + LEFT + "CA" * 4 + RIGHT + pad() + LEFT + "CA" * 7 + RIGHT + pad()
    assert call_of([genome]) == "multi"
    index = G.AnchorIndex([locus()], 2)
    (found,) = G.genotype_contigs(index, [("c", genome)]).values()
    assert found.gaps == (8, 14)
    both_strands = pad() + LEFT + RIGHT + pad() + rc(LEFT + "CA" + RIGHT) + pad()
    assert call_of([both_strands]) == "multi"
    assert call_of([pad() + LEFT + RIGHT + pad(), pad() + LEFT + RIGHT + pad()]) == "multi"


def test_an_anchor_at_a_contig_end_whose_partner_is_missing_is_edge(pad):
    assert call_of([pad() + LEFT + "CACA"]) == "edge"
    assert call_of([pad() + LEFT]) == "edge"
    assert call_of(["CACA" + RIGHT + pad()]) == "edge"
    assert call_of([pad() + rc(RIGHT) + "TG"]) == "edge"
    assert call_of(["TG" + rc(LEFT) + pad()]) == "edge"


def test_a_pair_beats_an_edge_hit_elsewhere(pad):
    assert call_of([pad() + LEFT + RIGHT + pad(), pad() + LEFT + "CA"]) == "single:0"


def test_an_anchor_with_room_for_its_partner_but_none_is_absent(pad):
    assert call_of([pad() + LEFT + pad(120)]) == "absent"
    assert call_of([pad(120) + RIGHT + pad()]) == "absent"


def test_the_anchors_do_not_pair_across_contigs(pad):
    assert call_of([pad() + LEFT, RIGHT + pad()]) == "edge"


def test_a_window_with_a_non_acgt_base_matches_nothing(pad):
    n = LEFT[:5] + "N" + LEFT[6:]
    assert call_of([pad() + n + "CA" * 4 + RIGHT + pad()]) == "absent"
    assert call_of([pad() + LEFT.lower() + "ca" * 4 + RIGHT.lower() + pad()]) == "single:8"


def test_each_locus_is_called_on_its_own(pad):
    other = G.Locus("L2", pad(20), pad(20), 62)
    loci = [locus(), other]
    genome = pad() + LEFT + RIGHT + pad() + other.left + "AT" * 3 + other.right + pad()
    index = G.AnchorIndex(loci, 2)
    calls = G.genotype_contigs(index, [("c", genome)])
    assert {i: str(c) for i, c in calls.items()} == {0: "single:0", 1: "single:6"}


def test_default_max_gap_is_sixty_plus_the_motif_length(tmp_path):
    table = tmp_path / "tr-loci.tsv"
    table.write_text(
        "locus_id\tgenome\tmotif_length\tleft_anchor\tright_anchor\n"
        f"L1\ta\t3\t{LEFT}\t{RIGHT}\nL1\tb\t3\t{LEFT}\t{RIGHT}\n"
    )
    assert [m.max_gap for m in G.read_loci(table, max_gap=None)] == [63]
    assert [m.max_gap for m in G.read_loci(table, max_gap=10)] == [10]


def test_a_locus_with_two_anchor_pairs_is_refused(tmp_path):
    table = tmp_path / "tr-loci.tsv"
    table.write_text(
        "locus_id\tgenome\tmotif_length\tleft_anchor\tright_anchor\n"
        f"L1\ta\t2\t{LEFT}\t{RIGHT}\nL1\tb\t2\t{mutate(LEFT, 0)}\t{RIGHT}\n"
    )
    with pytest.raises(ValueError, match="more than one anchor pair"):
        G.read_loci(table, max_gap=None)


def brute_calls(loci, contigs, h):
    """Every anchor pair by comparing each window, as a reference for the seeded search."""

    def near(a, b):
        return sum(x != y for x, y in zip(a, b, strict=True)) <= h

    found = {}
    for i, lc in enumerate(loci):
        length = len(lc.left)
        gaps = []
        for _, seq in contigs:
            at = {}
            for name, anchor in (
                ("L", lc.left),
                ("R", lc.right),
                ("rR", rc(lc.right)),
                ("rL", rc(lc.left)),
            ):
                at[name] = [
                    p for p in range(len(seq) - length + 1) if near(seq[p : p + length], anchor)
                ]
            for a, b in (("L", "R"), ("rR", "rL")):
                gaps += [
                    q - p - length
                    for p in at[a]
                    for q in at[b]
                    if 0 <= q - p - length <= lc.max_gap
                ]
        found[i] = sorted(gaps)
    return found


def test_the_seeded_search_agrees_with_comparing_every_window():
    rng = random.Random(3)
    contigs = [(f"c{i}", unique(rng, rng.randrange(300, 1500))) for i in range(4)]
    loci = []
    for i in range(12):
        _, seq = contigs[rng.randrange(len(contigs))]
        p = rng.randrange(0, len(seq) - 120)
        left, right = seq[p : p + 20], seq[p + 20 + rng.randrange(0, 40) :][:20]
        right = right if len(right) == 20 else unique(rng, 20)
        for _ in range(rng.randrange(0, 5)):
            left = mutate(left, rng.randrange(20))
        for _ in range(rng.randrange(0, 5)):
            right = mutate(right, rng.randrange(20))
        loci.append(G.Locus(f"L{i}", left, right, 62))
    for strand in (False, True):
        genome = [(n, rc(s) if strand else s) for n, s in contigs]
        for h in (0, 1, 2, 3):
            index = G.AnchorIndex(loci, h)
            calls = G.genotype_contigs(index, genome)
            truth = brute_calls(loci, genome, h)
            for i in range(len(loci)):
                got = calls.get(i, G.ABSENT)
                if truth[i]:
                    assert list(got.gaps) == truth[i], (strand, h, i)
                else:
                    assert got.state in ("absent", "edge"), (strand, h, i)


@pytest.fixture
def species_world(tmp_path):
    rng = random.Random(11)
    other = G.Locus("L2", unique(rng, 20), unique(rng, 20), 62)
    genomes = {
        "own": [("c", unique(rng, 50) + LEFT + "CA" * 5 + RIGHT + unique(rng, 50))],
        "foreign": [("c", unique(rng, 50) + mutate(LEFT, 2) + "CA" * 9 + RIGHT + unique(rng, 50))],
        "twice": [("c", unique(rng, 40) + rc(LEFT + RIGHT) + unique(rng, 40) + LEFT + RIGHT)],
        "clean": [("c", unique(rng, 400))],
    }
    species = {"own": "X", "foreign": "Y", "twice": "Y", "clean": "Z", "m": "X", "n": "X"}
    loci = [
        G.Locus("L1", LEFT, RIGHT, 62, frozenset({"X"})),
        G.Locus("L2", other.left, other.right, 62, frozenset({"X"})),
    ]
    return loci, genomes, species


def test_specificity_reports_the_foreign_genomes_with_a_hit(species_world):
    loci, genomes, species = species_world
    rows = {
        name: (searched, {loci[i].locus_id: str(c) for i, c in calls.items()})
        for name, searched, calls in G.genotype_genomes(
            loci, genomes, mismatches=2, foreign_of=species
        )
    }
    assert rows == {
        "clean": (2, {}),
        "foreign": (2, {"L1": "single:18"}),
        "own": (0, {}),
        "twice": (2, {"L1": "multi"}),
    }


def test_the_cli_writes_calls_and_counts_and_lists_nothing_for_absent(tmp_path):
    pytest.importorskip("intruder.trcore.io")
    pytest.importorskip("pyfastx")
    rng = random.Random(5)
    present = unique(rng, 50) + LEFT + "CA" * 3 + RIGHT + unique(rng, 50)
    missing = unique(rng, 200)
    (tmp_path / "a.fa").write_text(f">c1 desc\n{present}\n")
    (tmp_path / "b.fa").write_text(f">c1\n{missing}\n")
    (tmp_path / "genomes.tsv").write_text(f"a\t{tmp_path / 'a.fa'}\nb\t{tmp_path / 'b.fa'}\n")
    (tmp_path / "tr-loci.tsv").write_text(
        "locus_id\tgenome\tmotif_length\tleft_anchor\tright_anchor\n"
        f"L1\ta\t2\t{LEFT}\t{RIGHT}\nL1\tb\t2\t{LEFT}\t{RIGHT}\n"
    )
    out, summary = tmp_path / "g.tsv", tmp_path / "s.tsv"
    main(
        [
            "genotype",
            str(tmp_path / "tr-loci.tsv"),
            f"--genomes={tmp_path / 'genomes.tsv'}",
            f"--out={out}",
            f"--summary={summary}",
        ]
    )
    with out.open(newline="") as f:
        assert list(csv.reader(f, delimiter="\t")) == [
            ["genome", "locus_id", "call", "gaps"],
            ["a", "L1", "single:6", "6"],
        ]
    with summary.open(newline="") as f:
        assert list(csv.reader(f, delimiter="\t")) == [
            ["genome", "loci", "single", "multi", "edge", "absent"],
            ["a", "1", "1", "0", "0", "0"],
            ["b", "1", "0", "0", "0", "1"],
        ]
