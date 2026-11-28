from __future__ import annotations

import pytest

from hmp_project.cli import main
from hmp_project.cli.screen import count_fragments, matched_loci

# bbduk.sh ... int=f rename=t outm=stdout.fa, fed by shred.sh length=100 overlap=50. The
# sequence is wrapped at 70 columns, as bbmap writes FASTA. The fragment names are
# shred's: the contig's whole header, then ``_<start>-<end>``. The second fragment hit two
# references, which rename=t lists tab-separated after the name.
BBDUK_OUTPUT = (
    ">chrT desc_100-199\tL000001|g1|c1:0-144=26\n"
    "AGCCCAGCCGTCACGATTGTTATGCGTATAAGCCCGGTTCACTACGTCCGCAGATTTTCATATTATGCAG\n"
    "AAAATCTACTTCGCCTGATACGAGTCGGTT\n"
    ">chrT desc_150-249\tL000001|g1|c1:0-144=76\n"
    "CAGATTTTCATATTATGCAGAAAATCTACTTCGCCTGATACGAGTCGGTTATCTTCGGATCACACACACA\n"
    "CACACACACACACAACTGTATAGTCCCACC\n"
    ">c_0-99\tL000007|a|c:0-1=16\tL000009|b|c:0-1=6\n"
    "ACGT\n"
    ">c_50-139\tL000009|b|c:0-1=16\n"
    "ACGT\n"
)


def test_each_locus_is_counted_once_per_fragment():
    counts = count_fragments(BBDUK_OUTPUT.splitlines(keepends=True))

    assert counts == {"L000001": 2, "L000007": 1, "L000009": 2}


def test_a_locus_hit_through_two_of_its_records_counts_once():
    # tr-loci.fa holds several records per locus, one per distinct member sequence.
    header = ">c_0-99\tL000003|g1|c1:0-9=10\tL000003|g2|c1:5-14=4\tL000004|g1|c2:0-9=1\n"

    assert matched_loci(header) == {"L000003", "L000004"}


def test_a_header_without_matches_names_no_locus():
    assert matched_loci(">c_0-99\n") == set()


def test_a_reference_name_may_contain_an_equals_sign():
    assert matched_loci(">c_0-99\tL000001|g=1|c:0-9=7\n") == {"L000001"}


def test_a_match_without_a_count_is_refused():
    with pytest.raises(ValueError, match="name=count"):
        matched_loci(">c_0-99\tL000001|g1|c1:0-9\n")


def test_screen_writes_the_counts_sorted(tmp_path):
    source = tmp_path / "matched.fa"
    source.write_text(BBDUK_OUTPUT)
    out = tmp_path / "chm13.screen.tsv"

    main(["screen", f"--in={source}", f"--out={out}"])

    assert out.read_text() == "locus_id\tfragments\nL000001\t2\nL000007\t1\nL000009\t2\n"


def test_screen_reads_stdin(tmp_path, monkeypatch):
    import io

    monkeypatch.setattr("sys.stdin", io.StringIO(BBDUK_OUTPUT))
    out = tmp_path / "screen.tsv"

    main(["screen", f"--out={out}"])

    assert out.read_text().splitlines()[0] == "locus_id\tfragments"
    assert len(out.read_text().splitlines()) == 4


def test_screen_with_no_matches_writes_only_the_header(tmp_path):
    source = tmp_path / "matched.fa"
    source.write_text("")
    out = tmp_path / "screen.tsv"

    main(["screen", f"--in={source}", f"--out={out}"])

    assert out.read_text() == "locus_id\tfragments\n"


TABLE_HEADER = "locus_id\tspec\tgenome\tcontig\tstart\tend\n"


def write_mask_inputs(tmp_path, fasta: str, rows: str):
    fa = tmp_path / "tr-loci.fa"
    fa.write_text(fasta)
    table = tmp_path / "tr-loci.tsv"
    table.write_text(TABLE_HEADER + rows)
    return fa, table


def test_mask_tracts_replaces_the_tract_and_keeps_the_flanks(tmp_path):
    # Padded 10-20 of contig c; the tract is 13-17, so offsets 3-7 of the record.
    fa, table = write_mask_inputs(
        tmp_path, ">L000001|g1|c:10-20\nAAACACACTT\n", "L000001\tk\tg1\tc\t13\t17\n"
    )
    out = tmp_path / "masked.fa"

    main(["mask-tracts", str(fa), str(table), f"--out={out}"])

    assert out.read_text() == ">L000001|g1|c:10-20\nAAANNNNCTT\n"


def test_mask_tracts_masks_every_member_tract_inside_the_record(tmp_path):
    fa, table = write_mask_inputs(
        tmp_path,
        ">L000001|g1|c:0-12\nGGAAGGGGTTCC\n>L000002|g1|c:0-4\nACGT\n",
        "L000001\tk\tg1\tc\t2\t4\nL000001\tk\tg1\tc\t6\t8\nL000001\tk\tg1\tc2\t0\t3\n"
        "L000002\tk\tg1\tc\t1\t2\n",
    )
    out = tmp_path / "masked.fa"

    main(["mask-tracts", str(fa), str(table), f"--out={out}"])

    assert out.read_text().splitlines() == [
        ">L000001|g1|c:0-12",
        "GGNNGGNNTTCC",
        ">L000002|g1|c:0-4",
        "ANGT",
    ]


def test_mask_tracts_joins_wrapped_sequence_lines(tmp_path):
    fa, table = write_mask_inputs(
        tmp_path, ">L000001|g1|c:0-6\nACG\nTAC\n", "L000001\tk\tg1\tc\t2\t4\n"
    )
    out = tmp_path / "masked.fa"

    main(["mask-tracts", str(fa), str(table), f"--out={out}"])

    assert out.read_text() == ">L000001|g1|c:0-6\nACNNAC\n"


def test_mask_tracts_refuses_a_record_with_no_tract(tmp_path):
    fa, table = write_mask_inputs(
        tmp_path, ">L000001|g1|c:0-6\nACGTAC\n", "L000002\tk\tg1\tc\t2\t4\n"
    )

    with pytest.raises(SystemExit, match="no tract"):
        main(["mask-tracts", str(fa), str(table), f"--out={tmp_path / 'm.fa'}"])


def test_mask_tracts_refuses_a_record_whose_span_is_not_its_length(tmp_path):
    fa, table = write_mask_inputs(
        tmp_path, ">L000001|g1|c:0-9\nACGTAC\n", "L000001\tk\tg1\tc\t2\t4\n"
    )

    with pytest.raises(SystemExit, match="spans 9"):
        main(["mask-tracts", str(fa), str(table), f"--out={tmp_path / 'm.fa'}"])


def test_mask_tracts_leaves_no_partial_file_on_failure(tmp_path):
    fa, table = write_mask_inputs(
        tmp_path, ">L000001|g1|c:0-6\nACGTAC\n", "L000002\tk\tg1\tc\t2\t4\n"
    )
    out = tmp_path / "m.fa"

    with pytest.raises(SystemExit):
        main(["mask-tracts", str(fa), str(table), f"--out={out}"])

    assert not out.exists()
