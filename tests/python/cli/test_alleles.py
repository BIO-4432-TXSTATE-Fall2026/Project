from __future__ import annotations

import csv
import gzip
import io
import random

import pytest

from hmp_project.cli import alleles as alleles_cli
from hmp_project.cli import main

rng = random.Random(7)


def dna(n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


L1, R1 = dna(20), dna(20)  # locus L000001's anchors
L2, R2 = dna(20), dna(20)  # locus L000002's
PANEL_HEADER = "locus_id\tgenome\tleft_anchor\tright_anchor\n"
PANEL = PANEL_HEADER + f"L000001\ta\t{L1}\t{R1}\nL000001\tb\t{L1}\t{R1}\nL000002\ta\t{L2}\t{R2}\n"


def repeat(units: int, motif: str = "CAG") -> str:
    return motif * units


def rc(sequence: str) -> str:
    return alleles_cli.reverse_complement(sequence)


def record(name: str, sequence: str, *matches: str) -> str:
    """A FASTQ record whose header lists ``matches`` as ``filter`` writes them; the caller
    ignores the list, so most tests give none."""
    header = "\t".join([f"@{name}", *(f"{m}|a|c:0-9=7" for m in matches)])
    return f"{header}\n{sequence}\n+\n{'I' * len(sequence)}\n"


def call(*reads: str, mismatches: int = 1, anchors=None, max_read_length: int = 100):
    anchors = anchors or {"L000001": (L1, R1), "L000002": (L2, R2)}
    return alleles_cli.call_alleles(
        io.StringIO("".join(reads)), anchors, mismatches, max_read_length
    )[:2]


def test_a_spanning_read_gives_the_gap_between_its_anchors():
    read = record("r/1", dna(5) + L1 + repeat(8) + R1 + dna(5))
    alleles, stats = call(read)
    assert alleles == {("L000001", 24): 1}
    assert (stats["reads_in"], stats["spanning"], stats["flanking"]) == (1, 1, 0)


def test_the_reverse_complement_of_a_read_is_called_the_same():
    read = record("r/1", rc(L1 + repeat(11) + R1), "L000001")
    assert call(read)[0] == {("L000001", 33): 1}


def test_one_anchor_mismatch_is_tolerated_and_two_are_not():
    one = L1[:7] + ("A" if L1[7] != "A" else "C") + L1[8:]
    two = one[:15] + ("A" if one[15] != "A" else "C") + one[16:]
    ok = record("a/1", one + repeat(6) + R1)
    bad = record("b/1", two + repeat(6) + R1)
    alleles, stats = call(ok, bad)
    assert alleles == {("L000001", 18): 1}
    # The bad read still shows the right anchor, so it flanks.
    assert (stats["spanning"], stats["flanking"]) == (1, 1)
    assert call(ok, mismatches=0)[1]["spanning"] == 0


def test_a_read_with_one_anchor_is_flanking_and_gives_no_length():
    read = record("r/1", dna(10) + L1 + repeat(10))
    alleles, stats = call(read)
    assert not alleles
    assert (stats["spanning"], stats["flanking"], stats["unassigned"]) == (0, 1, 0)


def test_a_read_that_shows_none_of_its_candidates_is_unassigned():
    alleles, stats = call(record("r/1", dna(60)), record("s/1", dna(60)))
    assert not alleles
    assert (stats["reads_in"], stats["unassigned"]) == (2, 2)


def test_a_read_goes_to_the_locus_with_fewer_mismatches():
    off = L2[:3] + ("A" if L2[3] != "A" else "C") + L2[4:]
    read = record("r/1", L2 + repeat(5) + R2)
    alleles, stats = call(read, anchors={"L000001": (off, R2), "L000002": (L2, R2)})
    assert alleles == {("L000002", 15): 1}
    assert stats["ambiguous"] == 0


def test_a_tie_between_loci_is_ambiguous_and_counts_nowhere():
    same = {"L000001": (L1, R1), "L000002": (L1, R1)}
    read = record("r/1", L1 + repeat(5) + R1)
    alleles, stats = call(read, anchors=same)
    assert not alleles
    assert (stats["ambiguous"], stats["spanning"]) == (1, 0)


def test_spanning_beats_flanking_across_loci():
    read = record("r/1", L1 + repeat(4) + R1 + L2)
    alleles, stats = call(read)
    assert alleles == {("L000001", 12): 1}
    assert (stats["spanning"], stats["ambiguous"]) == (1, 0)


def test_mates_of_one_fragment_count_once_and_agree():
    body = L1 + repeat(7) + R1
    mate1 = record("frag/1", body)
    mate2 = record("frag/2", rc(body))
    other = record("solo", body)
    alleles, stats = call(mate1, mate2, other)
    assert alleles == {("L000001", 21): 2}
    assert (stats["spanning"], stats["pairs_collapsed"], stats["pairs_discordant"]) == (3, 1, 0)


def test_mates_that_span_different_lengths_are_discordant_and_count_once():
    mate1 = record("frag/1", L1 + repeat(7) + R1)
    mate2 = record("frag/2", L1 + repeat(8) + R1)
    alleles, stats = call(mate1, mate2)
    assert alleles == {("L000001", 21): 1}
    assert (stats["pairs_collapsed"], stats["pairs_discordant"]) == (1, 1)


def test_a_mate_that_flanks_does_not_hide_its_mates_span():
    mate1 = record("frag/1", dna(5) + L1 + repeat(5))
    mate2 = record("frag/2", L1 + repeat(7) + R1)
    alleles, stats = call(mate1, mate2)
    assert alleles == {("L000001", 21): 1}
    assert (stats["pairs_collapsed"], stats["pairs_discordant"]) == (1, 0)


def test_illumina_comments_are_not_part_of_the_fragment_stem():
    assert alleles_cli.fragment_stem("@SYN_1_a 1:\tL000001|g|c:0-9=5\n") == "SYN_1_a"
    assert alleles_cli.fragment_stem("@SRR1.7/2\tL000003|g|c:0-9=5\n") == "SRR1.7"
    assert alleles_cli.fragment_stem("@plain\n") == "plain"


def test_the_header_loci_do_not_choose_the_candidates():
    # The header credits the read to L000002 and a locus the panel lacks; it is L000001's.
    read = record("r/1", L1 + repeat(8) + R1, "L000002", "L999999")
    assert call(read)[0] == {("L000001", 24): 1}


def test_a_read_is_called_at_its_locus_whichever_locus_the_header_names():
    reads = [
        record("a/1", L2 + repeat(5) + R2, "L000001"),
        record("b/1", rc(L1 + repeat(6) + R1), "L000002"),
        record("c/1", L1 + repeat(7) + R1),
    ]
    alleles, stats = call(*reads)
    assert alleles == {("L000002", 15): 1, ("L000001", 18): 1, ("L000001", 21): 1}
    assert stats["unassigned"] == 0


def mutate(anchor: str, *positions: int) -> str:
    bases = list(anchor)
    for position in positions:
        bases[position] = "A" if bases[position] != "A" else "C"
    return "".join(bases)


@pytest.mark.parametrize("strand", [str, rc])
def test_anchors_with_one_or_two_mismatches_are_found_by_the_index(strand):
    spans = [
        record("one/1", strand(mutate(L1, 3) + repeat(6) + R1)),
        record("two/1", strand(L1 + repeat(7) + mutate(R1, 0, 19))),
        record("both/1", strand(mutate(L1, 9, 10) + repeat(8) + mutate(R1, 5, 12))),
        record("three/1", strand(mutate(L1, 1, 8, 15) + repeat(5) + R1)),
    ]
    alleles, stats = call(*spans, mismatches=2)
    assert alleles == {("L000001", 18): 1, ("L000001", 21): 1, ("L000001", 24): 1}
    # Three mismatches in the left anchor leave the right anchor: a flank.
    assert (stats["spanning"], stats["flanking"]) == (3, 1)


def test_a_read_matching_two_loci_equally_stays_ambiguous():
    twins = {"L000001": (L1, R1), "L000002": (L1, R1), "L000003": (L2, R2)}
    read = record("r/1", rc(L1 + repeat(5) + R1))
    alleles, stats = call(read, anchors=twins, mismatches=2)
    assert not alleles
    assert (stats["ambiguous"], stats["spanning"]) == (1, 0)


def test_one_locus_a_mismatch_closer_wins_over_another_found_by_the_index():
    near = {"L000001": (mutate(L1, 4), R1), "L000002": (L1, R1)}
    read = record("r/1", L1 + repeat(5) + R1)
    assert call(read, anchors=near, mismatches=2)[0] == {("L000002", 15): 1}


def test_mates_at_different_loci_count_once_at_each():
    mate1 = record("frag/1", L1 + repeat(7) + R1)
    mate2 = record("frag/2", L2 + repeat(5) + R2)
    alleles, stats = call(mate1, mate2)
    assert alleles == {("L000001", 21): 1, ("L000002", 15): 1}
    assert (stats["spanning"], stats["pairs_collapsed"]) == (2, 0)


def test_a_read_cut_to_the_maximum_length_loses_what_lies_beyond_it():
    body = L1 + repeat(35) + R1  # the right anchor spans bases 125 to 145
    long_read = body + dna(5)
    assert len(long_read) == 150
    alleles, stats = call(record("r/1", long_read), max_read_length=150)
    assert alleles == {("L000001", 105): 1}
    alleles, stats = call(record("r/1", long_read))
    assert not alleles
    assert (stats["flanking"], stats["spanning"]) == (1, 0)


def test_the_cut_keeps_the_first_bases_of_each_read():
    read = record("r/1", dna(30) + L1 + repeat(10) + R1 + dna(40))  # R1 ends at base 100
    assert call(read, max_read_length=100)[0] == {("L000001", 30): 1}
    assert call(read, max_read_length=99)[1]["flanking"] == 1


def test_mates_are_cut_on_their_own():
    # Mate 1 spans within 100 bases; mate 2's right anchor lies past base 100.
    mate1 = record("frag/1", L1 + repeat(10) + R1 + dna(60))
    mate2 = record("frag/2", L1 + repeat(30) + R1 + dna(40))
    alleles, stats = call(mate1, mate2)
    assert alleles == {("L000001", 30): 1}
    assert (stats["spanning"], stats["flanking"], stats["pairs_collapsed"]) == (1, 1, 1)


def test_the_maximum_read_length_must_be_a_positive_integer(tmp_path):
    panel = tmp_path / "tr-panel.tsv"
    panel.write_text(PANEL)
    reads = tmp_path / "S1.loci.fastq"
    reads.write_text(record("r/1", L1 + repeat(5) + R1))
    for bad in ("0", "-5"):
        with pytest.raises(SystemExit):
            main(["alleles", str(reads), f"--panel={panel}", f"--max-read-length={bad}"])


def test_the_command_cuts_reads_to_the_maximum_length(tmp_path):
    panel = tmp_path / "tr-panel.tsv"
    panel.write_text(PANEL)
    reads = tmp_path / "S1.loci.fastq"
    reads.write_text(record("r/1", L1 + repeat(35) + R1 + dna(5)))
    for option, expected in (("--max-read-length=150", ["spanning", "1"]), ("", ["spanning", "0"])):
        out = tmp_path / f"out{option[-3:]}"
        main(
            ["alleles", str(reads), f"--panel={panel}", f"--out-dir={out}", *filter(None, [option])]
        )
        with (out / "S1.allele-stats.tsv").open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        assert row[expected[0]] == expected[1]


def test_the_index_agrees_with_a_brute_force_scan():
    for _ in range(50):
        anchor = dna(20)
        sequence = dna(10) + mutate(anchor, *rng.sample(range(20), rng.randrange(3))) + dna(10)
        brute = [
            (i, d)
            for i in range(len(sequence) - 19)
            if (d := sum(a != b for a, b in zip(sequence[i : i + 20], anchor, strict=True))) <= 2
        ]
        other = dna(20)
        index = alleles_cli.AnchorIndex({"L1": (anchor, other)}, 2)
        assert index.find(sequence).get(anchor, []) == brute


def test_the_command_writes_the_tables(tmp_path):
    panel = tmp_path / "tr-panel.tsv"
    panel.write_text(PANEL)
    reads = tmp_path / "S1.loci.fastq.gz"
    body = L1 + repeat(6) + R1
    with gzip.open(reads, "wt") as f:
        f.write(record("f/1", body) + record("f/2", rc(body)))
        f.write(record("g/1", dna(50)))
    main(["alleles", str(reads), f"--panel={panel}", f"--out-dir={tmp_path / 'out'}"])
    with (tmp_path / "out" / "S1.alleles.tsv").open() as f:
        assert list(csv.reader(f, delimiter="\t")) == [
            ["sample", "locus_id", "allele_bp", "reads"],
            ["S1", "L000001", "18", "1"],
        ]
    with (tmp_path / "out" / "S1.allele-stats.tsv").open() as f:
        row = next(csv.DictReader(f, delimiter="\t"))
    assert row == {
        "sample": "S1",
        "reads_in": "3",
        "spanning": "2",
        "flanking": "0",
        "ambiguous": "0",
        "unassigned": "1",
        "pairs_collapsed": "1",
        "pairs_discordant": "0",
    }


def test_fragments_option_lists_each_spanning_fragment(tmp_path):
    panel = tmp_path / "tr-panel.tsv"
    panel.write_text(PANEL)
    reads = tmp_path / "S1.loci.fastq.gz"
    body = L1 + repeat(6) + R1
    with gzip.open(reads, "wt") as f:
        f.write(record("f/1", body) + record("f/2", rc(body)))
        f.write(record("h/1", L1 + repeat(9) + R1))
        f.write(record("g/1", dna(50)))
    out = tmp_path / "out"
    main(["alleles", str(reads), f"--panel={panel}", f"--out-dir={out}", "--fragments"])
    with gzip.open(out / "S1.fragments.tsv.gz", "rt") as f:
        assert list(csv.reader(f, delimiter="\t")) == [
            ["fragment", "locus_id", "allele_bp"],
            ["f", "L000001", "18"],
            ["h", "L000001", "27"],
        ]
    main(["alleles", str(reads), f"--panel={panel}", f"--out-dir={tmp_path / 'plain'}"])
    assert not (tmp_path / "plain" / "S1.fragments.tsv.gz").exists()


def test_anchor_option_matches_only_the_bases_next_to_the_repeat(tmp_path):
    panel = tmp_path / "tr-panel.tsv"
    panel.write_text(PANEL)
    anchors = alleles_cli.read_anchors(panel, 10)
    assert anchors["L000001"] == (L1[10:], R1[:10])
    with pytest.raises(ValueError, match="longer"):
        alleles_cli.read_anchors(panel, 30)
