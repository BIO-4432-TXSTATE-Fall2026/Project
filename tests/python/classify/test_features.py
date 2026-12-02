import pytest

from hmp_project.classify import features


def locus_row(cohort, role, genus="G", shared="false"):
    return {"cohort": cohort, "role": role, "genus": genus, "shared": shared, "split": None}


@pytest.mark.parametrize(
    ("cohort", "role", "expected"),
    [
        ("hmp:stool", "target", ("train", 0)),
        ("spike:b1@1000", "kit", ("train", 1)),
        ("clone:Spyogenes-SF370", "target", ("train", 1)),
        ("clone:Spyogenes-SF370", "kit", None),
        ("salter:KitA", "kit", ("salter_kit", None)),
        ("salter:all", "bongori", ("salter_bongori", None)),
        ("hmp:stool", "kit", ("hmp_other", None)),
    ],
)
def test_split_and_label_of_each_cohort(cohort, role, expected):
    assert features._split(locus_row(cohort, role)) == expected


def test_a_shared_clone_locus_has_no_split():
    assert features._split(locus_row("clone:X", "target", shared="true")) is None


def test_source_of_names_the_label_one_sources():
    assert features.source_of({"cohort": "spike:b@1", "split": "train"}) == "spike"
    assert features.source_of({"cohort": "clone:X", "split": "train"}) == "isolate"
    assert (
        features.source_of({"cohort": "salter:all", "split": "salter_bongori"}) == "salter_bongori"
    )
    assert features.source_of({"cohort": "hmp:x", "split": "train"}) is None
