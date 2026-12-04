import numpy as np
import pytest

from hmp_project.entropy import params, stutter
from hmp_project.entropy.estimators import chao_shen
from hmp_project.entropy.tables import PanelLocus

OFFSET_P = {-1: 0.1, 0: 0.7, 1: 0.2}


def clone_counts(rng, mode, motif, depth, offsets=OFFSET_P):
    units = rng.choice(list(offsets), size=depth, p=list(offsets.values()))
    out = {}
    for unit in units:
        out[mode + int(unit) * motif] = out.get(mode + int(unit) * motif, 0) + 1
    return out


def synthetic(n_samples, motif=3, mode=30, depth=4000, seed=0):
    rng = np.random.default_rng(seed)
    loci = {f"s{i}": {"L1": clone_counts(rng, mode, motif, depth)} for i in range(n_samples)}
    selection = {name: {"L1"} for name in loci}
    return loci, {"L1": motif}, selection


def test_known_offsets_are_recovered():
    loci, lengths, selection = synthetic(20)
    profile = stutter.stutter_profile(loci, lengths, selection)
    p = profile.distribution(3, 30)
    assert profile.n_informative == 20
    assert p[stutter.OFFSET_NAMES.index("m1")] == pytest.approx(0.1, abs=0.01)
    assert p[stutter.OFFSET_NAMES.index("0")] == pytest.approx(0.7, abs=0.01)
    assert p[stutter.OFFSET_NAMES.index("p1")] == pytest.approx(0.2, abs=0.01)
    assert p[stutter.OFFSET_NAMES.index("other")] == 0


def test_far_offsets_lump_and_thin_samples_are_skipped():
    loci = {"a": {"L1": {30: 10, 30 + 3 * 5: 2}}, "b": {"L1": {30: 2}}}
    profile = stutter.stutter_profile(loci, {"L1": 3}, {"a": {"L1"}, "b": {"L1"}, "c": {"L1"}})
    assert profile.n_informative == 1
    assert profile.cells[("3", "25-36")].reads[-1] == 2


def test_cells_split_by_motif_class_and_length_bin():
    loci = {"a": {"S": {10: 5}, "L": {80: 5}}}
    profile = stutter.stutter_profile(loci, {"S": 2, "L": 7}, {"a": {"S", "L"}})
    assert set(profile.cells) == {
        ("2", "<=24"),
        ("6+", ">60"),
        ("2", "all"),
        ("6+", "all"),
        ("all", "all"),
    }


def test_write_and_read_round_trip(tmp_path):
    loci, lengths, selection = synthetic(5)
    profile = stutter.stutter_profile(loci, lengths, selection)
    path = tmp_path / "stutter-profile.tsv"
    stutter.write_profile(path, profile)
    assert path.read_text().splitlines()[0].split("\t") == list(stutter.COLUMNS)
    back = stutter.read_profile(path)
    assert back.distribution(3, 30) == pytest.approx(profile.distribution(3, 30))
    assert back.n_informative == 5


def test_zero_stutter_clone_has_no_excess():
    profile = stutter.stutter_profile({"a": {"L1": {30: 500}}}, {"L1": 3}, {"a": {"L1"}})
    rng = np.random.default_rng(1)
    assert stutter.simulate_within_null(profile, 200, 3, 20, rng) == 0.0
    rows = [
        {"locus_id": "L1", "reads": 200, "modal_allele": 30, "chao_shen_units": chao_shen([200])}
    ]
    out = stutter.add_within_excess(rows, profile, {"L1": 3}, rng=rng)
    assert out[0]["within_excess"] == pytest.approx(0.0)


def test_null_matches_a_clone_from_the_same_profile():
    loci, lengths, selection = synthetic(20)
    profile = stutter.stutter_profile(loci, lengths, selection)
    rng = np.random.default_rng(2)
    null = stutter.simulate_within_null(profile, 300, 3, 300, rng, allele_bp=30)
    observed = np.mean(
        [chao_shen(list(clone_counts(rng, 30, 3, 300).values())) for _ in range(300)]
    )
    assert null == pytest.approx(observed, abs=0.02)
    rows = [{"locus_id": "L1", "reads": 300, "modal_allele": 30, "chao_shen_units": 1.5}]
    out = stutter.add_within_excess(rows, profile, lengths, rng=rng)
    assert out[0]["within_excess"] > 0.5
    thin = stutter.add_within_excess([{**rows[0], "reads": 2}], profile, lengths)
    assert np.isnan(thin[0]["within_excess"])


PANEL = {
    "B1": PanelLocus("Salmonella", "bongori", False, 3),
    "T1": PanelLocus("Escherichia", "target", False, 3),
}
META = {
    "r1": {"source": "salter", "kit": "MOBIO", "dilution": "1"},
    "r3": {"source": "salter", "kit": "QIAGEN", "dilution": "3"},
    "r4": {"source": "salter", "kit": "MOBIO", "dilution": "4"},
    "blank": {"source": "salter", "kit": "", "dilution": ""},
    "h1": {"source": "hmp", "kit": "", "dilution": ""},
}


def test_bongori_selection_takes_steps_one_to_three_of_salter_kits():
    assert stutter.select_bongori_high_template(META, PANEL) == {
        "r1": frozenset({"B1"}),
        "r3": frozenset({"B1"}),
    }


def salter_inputs(n):
    rng = np.random.default_rng(4)
    meta = {f"r{i}": {"source": "salter", "kit": "K", "dilution": "1"} for i in range(n)}
    loci = {name: {"B1": clone_counts(rng, 30, 3, 50)} for name in meta}
    return loci, meta


def test_bongori_profile_needs_enough_locus_samples():
    salter, meta = salter_inputs(params.STUTTER_MIN_LOCUS_SAMPLES)
    profile = stutter.build_stutter_profile(salter, meta, PANEL)
    assert profile.n_informative == params.STUTTER_MIN_LOCUS_SAMPLES
    salter, meta = salter_inputs(params.STUTTER_MIN_LOCUS_SAMPLES - 1)
    with pytest.raises(ValueError, match="informative locus-samples"):
        stutter.build_stutter_profile(salter, meta, PANEL)


def test_shifts_follow_the_profile_in_motif_units():
    loci = {"a": {"L1": {30: 80, 27: 10, 33: 6, 39: 4}}}
    profile = stutter.stutter_profile(loci, {"L1": 3}, {"a": {"L1"}})
    offsets, weights = profile.shifts(3, 30)
    shift = dict(zip(offsets, weights, strict=True))
    assert shift == pytest.approx({-3: 0.1, 0: 0.8, 3: 0.06, -9: 0.02, 9: 0.02})
    assert sum(weights) == pytest.approx(1.0)


def test_shifts_never_leave_less_than_one_motif_unit():
    loci = {"a": {"L1": {6: 60, 3: 40}}}
    profile = stutter.stutter_profile(loci, {"L1": 3}, {"a": {"L1"}})
    offsets, weights = profile.shifts(3, 3)
    assert offsets == [0] and weights == [1.0]


def test_clone_profile_never_shifts():
    profile = stutter.stutter_profile({"a": {"L1": {30: 500}}}, {"L1": 3}, {"a": {"L1"}})
    assert profile.shifts(3, 30) == ([0], [1.0])


def test_empty_profile_has_no_distribution():
    profile = stutter.stutter_profile({}, {}, {})
    with pytest.raises(ValueError):
        profile.distribution(3)


def clone_inputs(per_clone=8, clones=("CA", "CB", "CC"), depth=600):
    """Isolate clones drawn from one offset distribution, plus a few *S. bongori* runs."""
    rng = np.random.default_rng(7)
    meta, loci = {}, {}
    for clone in clones:
        for i in range(per_clone):
            name = f"{clone}-{i}"
            meta[name] = {"source": "clone", "site": clone, "kit": "", "dilution": ""}
            loci[name] = {"T1": clone_counts(rng, 30, 3, depth)}
    for i in range(per_clone):
        name = f"bon{i}"
        meta[name] = {"source": "salter", "kit": "K", "dilution": "1"}
        loci[name] = {"B1": clone_counts(rng, 30, 3, depth)}
    return loci, meta


def test_clone_selection_takes_isolate_targets_and_bongori():
    _, meta = clone_inputs(per_clone=1)
    meta["h1"] = {"source": "hmp", "site": "stool", "kit": "", "dilution": ""}
    chosen = stutter.select_clone_locus_samples(meta, PANEL)
    assert chosen["CA-0"] == frozenset({"T1"})
    assert chosen["bon0"] == frozenset({"B1"})
    assert "h1" not in chosen
    assert stutter.clone_labels(meta, chosen) == {
        "CA-0": "CA",
        "CB-0": "CB",
        "CC-0": "CC",
        "bon0": "Sbongori",
    }


def test_held_out_fit_contains_no_locus_samples_of_the_clone():
    loci, meta = clone_inputs()
    everything = stutter.build_stutter_profile(loci, meta, PANEL, min_locus_samples=10)
    left_out = stutter.build_stutter_profile(loci, meta, PANEL, hold_out="CA", min_locus_samples=10)
    assert everything.n_informative == 4 * 8
    assert left_out.n_informative == 3 * 8
    salter_only = {k: v for k, v in meta.items() if v["source"] != "clone"}
    only = stutter.build_stutter_profile(loci, salter_only, PANEL, min_locus_samples=5)
    assert only.n_informative == 8
    with pytest.raises(ValueError, match="unknown clone"):
        stutter.build_stutter_profile(loci, meta, PANEL, hold_out="nope", min_locus_samples=10)


def test_each_fit_is_checked_for_enough_locus_samples():
    loci, meta = clone_inputs(per_clone=2, clones=("CA",))
    need = len(meta) - 1
    stutter.build_stutter_profile(loci, meta, PANEL, min_locus_samples=need)
    with pytest.raises(ValueError, match="leaving out CA"):
        stutter.build_stutter_profile(loci, meta, PANEL, hold_out="CA", min_locus_samples=need)


def sample_rows(loci):
    rows = []
    for name, by_locus in loci.items():
        for locus, counts in by_locus.items():
            rows.append(
                {
                    "sample": name,
                    "locus_id": locus,
                    "reads": sum(counts.values()),
                    "modal_allele": max(counts, key=counts.get),
                    "chao_shen_units": chao_shen([counts[a] for a in sorted(counts)]),
                }
            )
    return rows


def test_held_out_excess_centres_on_zero():
    loci, meta = clone_inputs()
    profiles = stutter.build_clone_profiles(loci, meta, PANEL, min_locus_samples=10)
    assert set(profiles) == {"none", "CA", "CB", "CC", "Sbongori"}
    clone_of = stutter.clone_labels(meta, stutter.select_clone_locus_samples(meta, PANEL))
    table = stutter.held_out_calibration(
        sample_rows(loci),
        profiles,
        clone_of,
        {"T1": 3, "B1": 3},
        n_sim=100,
        rng=np.random.default_rng(3),
    )
    assert [r["clone"] for r in table] == ["CA", "CB", "CC", "Sbongori"]
    for row in table:
        assert row["n"] == 8
        assert abs(row["median"]) < 0.05
        assert row["q25"] <= row["median"] <= row["q75"]


def test_add_within_excess_routes_clones_to_their_own_fit():
    pooled = stutter.stutter_profile({"a": {"L1": {30: 500}}}, {"L1": 3}, {"a": {"L1"}})
    noisy_loci, lengths, selection = synthetic(10)
    noisy = stutter.stutter_profile(noisy_loci, lengths, selection)
    base = {"locus_id": "L1", "reads": 300, "modal_allele": 30, "chao_shen_units": 1.5}
    rows = [{**base, "sample": "clone-run"}, {**base, "sample": "hmp-run"}]
    out = stutter.add_within_excess(
        rows,
        {"none": pooled, "CA": noisy},
        {"L1": 3},
        clone_of={"clone-run": "CA"},
        rng=np.random.default_rng(1),
    )
    assert out[0]["within_null"] > 0.5  # the noisy fit that leaves CA out
    assert out[1]["within_null"] == 0.0  # everyone else: the fit on every clone
    with pytest.raises(ValueError, match="none"):
        stutter.add_within_excess(rows, {"CA": noisy}, {"L1": 3})


def test_read_profile_by_held_out_label(tmp_path):
    loci, meta = clone_inputs()
    profiles = stutter.build_clone_profiles(loci, meta, PANEL, min_locus_samples=10)
    path = tmp_path / "stutter-profile.tsv"
    stutter.write_profiles(path, profiles)
    lines = path.read_text().splitlines()
    assert lines[0].split("\t")[0] == "held_out"
    assert lines[1].split("\t")[0] == "none"
    assert stutter.read_profile(path).n_informative == profiles["none"].n_informative
    assert stutter.read_profile(path, held_out="CB").n_informative == 3 * 8
    assert set(stutter.read_profiles(path)) == set(profiles)
    with pytest.raises(ValueError, match="held_out 'CZ'"):
        stutter.read_profile(path, held_out="CZ")


def test_old_profile_file_without_held_out_reads_as_none(tmp_path):
    loci, lengths, selection = synthetic(5)
    profile = stutter.stutter_profile(loci, lengths, selection)
    new = tmp_path / "new.tsv"
    stutter.write_profile(new, profile)
    rows = [line.split("\t")[1:] for line in new.read_text().splitlines()]
    old = tmp_path / "old.tsv"
    old.write_text("".join("\t".join(r) + "\n" for r in rows))
    assert stutter.read_profile(old).n_informative == 5
    with pytest.raises(ValueError, match="held_out"):
        stutter.read_profile(old, held_out="CA")
