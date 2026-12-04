import pytest

from hmp_project.classify import features


def locus_row(cohort, role, genus="G", shared="false"):
    return {"cohort": cohort, "role": role, "genus": genus, "shared": shared, "split": None}


@pytest.mark.parametrize(
    ("cohort", "role", "expected"),
    [
        ("hmp:stool", "target", ("train", 0)),
        ("spike:b@1000", "kit", None),
        ("ladder:shared_mix@1000", "target", None),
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
    assert features.source_of({"cohort": "spike:b@1", "split": "train"}) is None
    assert features.source_of({"cohort": "clone:X", "split": "train"}) == "isolate"
    assert (
        features.source_of({"cohort": "salter:all", "split": "salter_bongori"}) == "salter_bongori"
    )
    assert features.source_of({"cohort": "hmp:x", "split": "train"}) is None


@pytest.mark.parametrize("role", ["kit", "target", "bongori", "other"])
@pytest.mark.parametrize("cohort", ["spike:b@1000", "ladder:shared_mix@1000", "ladder:no_spike@0"])
def test_spike_and_ladder_cohorts_reach_neither_training_class(cohort, role):
    assert features._split(locus_row(cohort, role)) is None


def test_label_one_comes_only_from_real_clones():
    cohorts = ["spike:b@1000", "ladder:per_host@1000", "clone:X", "salter:KitA", "salter:all"]
    roles = ["kit", "target", "bongori"]
    labelled = {(c, r): features._split(locus_row(c, r)) for c in cohorts for r in roles}
    assert {c for (c, _), v in labelled.items() if v and v[1] == 1} == {"clone:X"}
    assert {c for (c, _), v in labelled.items() if v and v[0] == "salter_kit"} == {"salter:KitA"}


def test_a_ladder_sample_takes_its_cohort_from_its_name():
    assert features._membership("SRS1+ladder-per_host@100000", {}, {}) == (
        "ladder:per_host@100000",
    )
    assert features._membership("SRS1+ladder-no_spike@0", {}, {}) == ("ladder:no_spike@0",)


def test_an_unknown_sample_is_still_an_error():
    with pytest.raises(ValueError, match=r"not in samples\.tsv"):
        features._membership("SRS1", {}, {})


def feature_row(split, label):
    return {"split": split, "label": label}


def test_a_missing_class_is_an_error():
    ok = [feature_row("train", 0), feature_row("train", 1)]
    features._require_both_classes(ok)
    features._require_both_classes([feature_row("train", 0), feature_row("salter_bongori", "")])
    with pytest.raises(ValueError, match="label 1"):
        features._require_both_classes([feature_row("train", 0), feature_row("salter_kit", "")])
    with pytest.raises(ValueError, match="label 0"):
        features._require_both_classes([feature_row("train", 1)])
