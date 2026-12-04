import numpy as np
import pytest

from hmp_project.entropy import tables


def write(path, header, rows):
    path.write_text("\n".join(["\t".join(header), *("\t".join(map(str, r)) for r in rows)]) + "\n")


@pytest.fixture
def inputs(tmp_path):
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "genome", "motif_length", "genera", "role", "shared"],
        [
            ["L1", "g1", 6, "Streptococcus", "target", "false"],
            ["L2", "g2", 6, "Ralstonia", "kit", "false"],
            ["L3", "g3", 3, "Ralstonia;Bradyrhizobium", "kit", "true"],
        ],
    )
    write(
        tmp_path / "samples.tsv",
        list(tables.SAMPLE_COLUMNS),
        [
            ["H1", "hmp", "tongue", "BI", "", ""],
            ["H2", "hmp", "tongue", "BI", "", ""],
            ["E1", "salter", "", "UBP", "QIAGEN", 1],
            ["W1", "salter", "", "UBP", "", ""],
        ],
    )
    write(
        tmp_path / "filter.tsv",
        ["sample", "reads_seen"],
        [["H1", 1000], ["H2", 2000], ["E1", 50], ["W1", 10]],
    )
    write(
        tmp_path / "alleles.tsv",
        ["sample", "locus_id", "allele_bp", "reads"],
        [
            ["H1", "L1", 18, 5],
            ["H1", "L1", 24, 4],
            ["H2", "L1", 18, 6],
            ["E1", "L2", 12, 9],
            ["W1", "L2", 12, 3],
        ],
    )
    write(
        tmp_path / "spiked.tsv",
        ["sample", "locus_id", "allele_bp", "reads"],
        [["H1+g2@100", "L1", 18, 5], ["H1+g2@100", "L2", 12, 7]],
    )
    write(
        tmp_path / "labels.tsv",
        [
            "sample",
            "host",
            "batch",
            "depth",
            "locus_id",
            "genome",
            "spike_reads",
            "host_reads",
            "panel_member",
            "tier",
        ],
        [
            ["H1+g2@100", "H1", "b1", 100, "L1", "g2", 0, 5, "false", ""],
            ["H1+g2@100", "H1", "b1", 100, "L2", "g2", 7, 0, "true", "strain"],
        ],
    )
    return tmp_path


def test_panel_columns_are_read(inputs):
    panel = tables.read_panel(inputs / "panel.tsv")
    assert panel["L1"].genus == "Streptococcus" and not panel["L1"].shared
    assert panel["L3"].shared and panel["L3"].genus == ""


def test_cohorts_and_spike_loci(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv",
        inputs / "samples.tsv",
        inputs / "filter.tsv",
        inputs / "spiked.tsv",
        inputs / "labels.tsv",
    )
    cohorts = {s.name: s.cohorts for s in samples}
    assert cohorts["H1"] == ("hmp:tongue",)
    assert cohorts["E1"] == ("salter:QIAGEN", "salter:all")
    assert cohorts["W1"] == ("water",)
    assert cohorts["H1+g2@100"] == ("spike:b1@100",)
    grouped = tables.cohort_loci(samples)
    assert set(grouped["spike:b1@100"]) == {"L2"}
    assert set(grouped["salter:all"]) == {"L2"}


def test_locus_and_sample_locus_tables(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv"
    )
    panel = tables.read_panel(inputs / "panel.tsv")
    rows = tables.locus_table(samples, panel, min_samples=2, rng=np.random.default_rng(0))
    by = {(r["cohort"], r["locus_id"]): r for r in rows}
    row = by[("hmp:tongue", "L1")]
    assert row["role"] == "target" and row["genus"] == "Streptococcus"
    assert row["median_depth"] == 1500 and row["n_samples"] == 2 and row["n_match"] == 2
    assert by[("water", "L2")]["n_samples"] == 1
    per_sample = tables.sample_locus_table(samples, {k: v.motif_length for k, v in panel.items()})
    h1 = next(r for r in per_sample if r["sample"] == "H1")
    assert h1["reads"] == 9 and h1["n_alleles"] == 2 and h1["modal_allele"] == 18
    assert h1["contaminant"] == ""
    out = inputs / "locus.tsv"
    assert tables.write_tsv(out, tables.LOCUS_COLUMNS, rows) == len(rows)
    assert "NA" in out.read_text()


def test_read_labels_records_the_tier_of_each_contaminant_locus(inputs):
    info = tables.read_labels(inputs / "labels.tsv")["H1+g2@100"]
    assert info["contaminant"] == frozenset({"L2"})
    assert info["tiers"] == {"L2": "strain"}


def test_locus_table_tier_is_the_contaminants_tier_in_spike_cohorts_only(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv",
        inputs / "samples.tsv",
        inputs / "filter.tsv",
        inputs / "spiked.tsv",
        inputs / "labels.tsv",
    )
    assert next(s for s in samples if s.batch).tiers == {"L2": "strain"}
    panel = tables.read_panel(inputs / "panel.tsv")
    rows = tables.locus_table(samples, panel, min_samples=1, rng=np.random.default_rng(0))
    tier = {(r["cohort"], r["locus_id"]): r["tier"] for r in rows}
    assert tier[("spike:b1@100", "L2")] == "strain"
    assert tier[("hmp:tongue", "L1")] == tier[("salter:all", "L2")] == ""
    assert "tier" in tables.LOCUS_COLUMNS


def test_cohort_with_disagreeing_tiers_is_mixed():
    def spiked(name, tier):
        return tables.Sample(
            name, ("spike:b@1",), 1, {"L": {1: 5}}, frozenset({"L"}), "b", {"L": tier}
        )

    panel = {"L": tables.PanelLocus("G", "kit", False, 4)}
    rng = np.random.default_rng(0)
    both = tables.locus_table([spiked("a", "catalog"), spiked("b", "species")], panel, rng=rng)
    same = tables.locus_table([spiked("a", "catalog"), spiked("b", "catalog")], panel, rng=rng)
    assert both[0]["tier"] == "mixed" and same[0]["tier"] == "catalog"


def test_unknown_sample_is_an_error(inputs):
    write(inputs / "samples.tsv", list(tables.SAMPLE_COLUMNS), [["H1", "hmp", "t", "BI", "", ""]])
    with pytest.raises(ValueError, match="not in"):
        tables.load_samples(inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv")


def test_thinned_scales_depth(inputs):
    samples = tables.load_samples(
        inputs / "alleles.tsv", inputs / "samples.tsv", inputs / "filter.tsv"
    )
    half = tables.thinned(samples, 0.5, np.random.default_rng(0))
    assert {s.name: s.depth for s in half} == {"E1": 25, "H1": 500, "H2": 1000, "W1": 5}


def crossed_spike(tmp_path, hosts=7, batches=("b1", "b2"), depths=(100, 1000)):
    """Spike tables with every batch on every host at every depth, each sample one locus."""
    mixed, labels = [], []
    for h in range(hosts):
        for b, batch in enumerate(batches):
            for d in depths:
                name = f"H{h}+{batch}@{d}"
                mixed.append([name, "L2", 12 + 3 * b, 4 + h % 3])
                tier = "catalog" if b == 0 else "species"
                labels.append([name, f"H{h}", batch, d, "L2", "g2", 4, 0, "true", tier])
    write(tmp_path / "spiked.tsv", ["sample", "locus_id", "allele_bp", "reads"], mixed)
    write(
        tmp_path / "labels.tsv",
        ["sample", "host", "batch", "depth", "locus_id", "genome", "spike_reads", "host_reads",
         "panel_member", "tier"],
        labels,
    )  # fmt: skip


def test_crossed_spike_cohorts_split_by_batch_and_depth_and_hold_every_host(inputs):
    from hmp_project.entropy import analysis, hypotheses

    crossed_spike(inputs)
    samples = tables.load_samples(
        inputs / "alleles.tsv",
        inputs / "samples.tsv",
        inputs / "filter.tsv",
        inputs / "spiked.tsv",
        inputs / "labels.tsv",
    )
    spike = [s for s in samples if s.contaminant is not None]
    assert len(spike) == 28
    assert {(s.batch, s.depth) for s in spike} == {
        (b, d) for b in ("b1", "b2") for d in (100, 1000)
    }
    assert {s.cohorts[0] for s in spike} == {
        f"spike:{b}@{d}" for b in ("b1", "b2") for d in (100, 1000)
    }
    panel = tables.read_panel(inputs / "panel.tsv")
    rows = tables.locus_table(samples, panel, min_samples=2, rng=np.random.default_rng(0))
    cohorts = [r for r in rows if r["cohort"].startswith("spike:")]
    assert len(cohorts) == 4 and {r["n_samples"] for r in cohorts} == {7}
    assert {hypotheses.classify(r) for r in cohorts} == {"contaminant"}
    h2, h2_pcoa = analysis.h2_rows(
        samples,
        panel,
        tables.read_sample_table(inputs / "samples.tsv"),
        n_perm=49,
        rng=np.random.default_rng(0),
    )
    spike_h2 = next(r for r in h2 if r["test"] == "spike_by_batch")
    assert spike_h2["n"] == 28 and spike_h2["n_groups"] == 2
    spike_pcoa = [r for r in h2_pcoa if r["test"] == "spike_by_batch"]
    assert len(spike_pcoa) == 28 and set(spike_pcoa[0]) == set(analysis.H2_PCOA_COLUMNS)


def test_a_locus_is_selected_by_a_polymorphic_or_ineligible_member(tmp_path):
    header = ["locus_id", "genome", "motif_length", "genera", "role", "shared", "poly_status"]
    write(
        tmp_path / "panel.tsv",
        header,
        [
            ["L1", "g1", 6, "A", "target", "false", "monomorphic"],
            ["L1", "g2", 6, "A", "target", "false", "polymorphic"],
            ["L2", "g1", 6, "A", "target", "false", "rare"],
            ["L3", "g1", 6, "A", "kit", "false", "ineligible"],
        ],
    )
    panel = tables.read_panel(tmp_path / "panel.tsv")
    assert {locus: info.selected for locus, info in panel.items()} == {
        "L1": True,
        "L2": False,
        "L3": True,
    }
    assert set(tables.selected_loci(panel)) == {"L1", "L3"}


def test_restrict_drops_unselected_loci_and_keeps_unknown_ones():
    panel = {
        "L1": tables.PanelLocus("A", "target", False, 6),
        "L2": tables.PanelLocus("A", "target", False, 6, selected=False),
    }
    sample = tables.Sample(
        "S", ("c",), 10, {"L1": {12: 3}, "L2": {12: 3}, "L9": {12: 1}}, frozenset({"L1", "L2"})
    )
    (kept,) = tables.restrict([sample], panel)
    assert set(kept.loci) == {"L1", "L9"}
    assert kept.contaminant == frozenset({"L1"})


def test_unit_counts_merge_off_unit_alleles_and_lump_far_ones_by_sign():
    # Mode 30, motif 3: 31 is the same unit as 30; 33 and 27 are +-1; 21 and 18 are both -3
    # and beyond, 40 is +3 and beyond.
    counts = {30: 10, 31: 2, 33: 3, 27: 1, 21: 1, 18: 2, 40: 4}
    assert sorted(tables.unit_counts(counts, 3)) == sorted([12, 3, 1, 3, 4])
    from hmp_project.entropy.estimators import chao_shen

    assert chao_shen(tables.unit_counts({30: 9, 31: 1}, 3)) == 0.0


def test_clone_samples_belong_to_their_clone_cohort_only():
    meta = {"sample": "C1", "source": "clone", "site": "Spyogenes-SF370", "center": "X"}
    assert tables.cohorts_of({**meta, "kit": "", "dilution": ""}) == ("clone:Spyogenes-SF370",)


def test_panel_poly_status_prefers_polymorphic_then_ineligible(tmp_path):
    header = ["locus_id", "genome", "motif_length", "genera", "role", "shared", "poly_status"]
    write(
        tmp_path / "panel.tsv",
        header,
        [
            ["L1", "g1", 6, "A", "target", "false", "monomorphic"],
            ["L1", "g2", 6, "A", "target", "false", "polymorphic"],
            ["L2", "g1", 6, "A", "target", "false", "rare"],
            ["L2", "g2", 6, "A", "target", "false", "ineligible"],
        ],
    )
    panel = tables.read_panel(tmp_path / "panel.tsv")
    assert {k: v.poly_status for k, v in panel.items()} == {
        "L1": "polymorphic",
        "L2": "ineligible",
    }


def test_locus_table_carries_poly_status():
    panel = {"L1": tables.PanelLocus("A", "target", False, 6, poly_status="ineligible")}
    sample = tables.Sample("S", ("hmp:x",), 10, {"L1": {12: 3}})
    (row,) = tables.locus_table([sample], panel, min_reads=1, min_samples=1, n_match=1, n_rep=1)
    assert row["poly_status"] == "ineligible"


def depth_panel():
    return {
        "T1": tables.PanelLocus("A", "target", False, 6),
        "T2": tables.PanelLocus("A", "target", False, 6),
        "T3": tables.PanelLocus("A", "target", True, 6),
        "K1": tables.PanelLocus("B", "kit", False, 6),
    }


def depth_samples():
    hmp = [
        tables.Sample(f"H{i}", ("hmp:x",), 100, {"T1": {12: 10}, "T2": {12: 20}, "T3": {12: 500}})
        for i in range(3)
    ]
    clone = tables.Sample(
        "C1", ("clone:A-x",), 5000, {"T1": {12: 150, 18: 50}, "T2": {12: 400}, "T3": {12: 2}}
    )
    return [*hmp, clone, tables.Sample("W", ("water",), 5, {"K1": {12: 400}})]


def test_depth_match_fraction_is_target_over_clone_median():
    out, rows = tables.depth_match(depth_samples(), depth_panel(), min_reads=3, seed=1)
    (row,) = rows
    # The HMP median over non-shared target pairs is 15; the clone's loci at 3+ are 200 and 400.
    assert row["target"] == 15
    assert row["median_fragments_before"] == 300
    assert row["fraction"] == pytest.approx(15 / 300)
    assert row["cohort"] == "clone:A-x"
    assert row["median_fragments_after"] == pytest.approx(
        np.median([sum(c.values()) for c in out[3].loci.values() if sum(c.values()) >= 3])
    )
    assert out[3].depth == 250


def test_depth_match_changes_only_clone_samples_and_is_deterministic():
    samples = depth_samples()
    first, _ = tables.depth_match(samples, depth_panel(), min_reads=3, seed=1)
    again, _ = tables.depth_match(list(reversed(samples)), depth_panel(), min_reads=3, seed=1)
    other, _ = tables.depth_match(samples, depth_panel(), min_reads=3, seed=2)
    for before, after in zip(samples, first, strict=True):
        if before.name != "C1":
            assert after is before
    clone = next(s for s in first if s.name == "C1")
    assert clone.loci == next(s for s in again if s.name == "C1").loci
    assert clone.loci != next(s for s in other if s.name == "C1").loci
    assert sum(sum(c.values()) for c in clone.loci.values()) < 600


def test_depth_match_leaves_a_shallow_clone_alone():
    shallow = tables.Sample("C2", ("clone:A-y",), 40, {"T1": {12: 6}, "T2": {12: 8}})
    out, rows = tables.depth_match([*depth_samples(), shallow], depth_panel(), min_reads=3, seed=1)
    row = next(r for r in rows if r["sample"] == "C2")
    assert row["fraction"] == 1
    assert row["median_fragments_after"] == row["median_fragments_before"] == 7
    assert next(s for s in out if s.name == "C2") is shallow


def test_depth_match_without_clones_is_a_no_op_and_without_hmp_is_an_error():
    hmp_only = [s for s in depth_samples() if s.name != "C1"]
    out, rows = tables.depth_match(hmp_only, depth_panel(), min_reads=3, seed=1)
    assert rows == [] and out == hmp_only
    clone = [s for s in depth_samples() if s.name == "C1"]
    with pytest.raises(ValueError, match="HMP"):
        tables.depth_match(clone, depth_panel(), min_reads=3, seed=1)


def ladder_inputs(tmp_path):
    """Ladder samples of one host: per_host and no_spike reach other loci than the species'."""
    tmp_path.mkdir(exist_ok=True)
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "genome", "motif_length", "genera", "role", "shared", "poly_status"],
        [
            ["P1", "gp", 6, "Streptococcus", "target", "false", "polymorphic"],
            ["P2", "gp", 6, "Streptococcus", "target", "false", "ineligible"],
            ["P3", "gp", 6, "Streptococcus", "target", "false", "monomorphic"],
            ["P4", "gq", 6, "Streptococcus", "target", "false", "polymorphic"],
            ["P5", "gp", 6, "Streptococcus", "target", "false", "polymorphic"],
            ["P5", "gq", 6, "Streptococcus", "target", "false", "polymorphic"],
        ],
    )
    write(
        tmp_path / "taxa.tsv",
        ["genome", "species", "species_cluster"],
        [["gp", "Streptococcus pyogenes", "S. pyogenes cluster"], ["gq", "Other", "Other"]],
    )
    write(tmp_path / "samples.tsv", list(tables.SAMPLE_COLUMNS), [])
    write(tmp_path / "filter.tsv", ["sample", "reads_seen"], [])
    write(tmp_path / "alleles.tsv", ["sample", "locus_id", "allele_bp", "reads"], [])
    names = {
        "H1+ladder-per_host@500": ("per_host", 500, ["P1", "P4"], 3),
        "H1+ladder-shared_mix@500": ("shared_mix", 500, ["P1"], 2),
        "H1+ladder-no_spike@0": ("no_spike", 0, ["P2", "P4"], 0),
    }
    mixed, labels = [], []
    for name, (arm, d, loci, spike) in names.items():
        for locus in loci:
            mixed.append([name, locus, 12, 9])
            labels.append(
                [name, "H1", f"ladder-{arm}", d, locus, "run1" if spike else "", spike, 5,
                 "true", "isolate" if spike else ""]
            )  # fmt: skip
    write(tmp_path / "spiked.tsv", ["sample", "locus_id", "allele_bp", "reads"], mixed)
    write(
        tmp_path / "labels.tsv",
        ["sample", "host", "batch", "depth", "locus_id", "genome", "spike_reads", "host_reads",
         "panel_member", "tier"],
        labels,
    )  # fmt: skip
    return tmp_path


def load_ladder(ladder):
    return tables.load_samples(
        ladder / "alleles.tsv",
        ladder / "samples.tsv",
        ladder / "filter.tsv",
        ladder / "spiked.tsv",
        ladder / "labels.tsv",
    )


def test_ladder_labels_make_ladder_cohorts_and_keep_the_simulated_ones(inputs):
    samples = load_ladder(ladder_inputs(inputs / "ladder"))
    by_name = {s.name: s for s in samples}
    assert by_name["H1+ladder-per_host@500"].cohorts == ("ladder:per_host@500",)
    assert by_name["H1+ladder-no_spike@0"].cohorts == ("ladder:no_spike@0",)
    assert by_name["H1+ladder-no_spike@0"].contaminant == frozenset()
    assert by_name["H1+ladder-per_host@500"].contaminant == frozenset({"P1", "P4"})
    simulated = tables.load_samples(
        inputs / "alleles.tsv",
        inputs / "samples.tsv",
        inputs / "filter.tsv",
        inputs / "spiked.tsv",
        inputs / "labels.tsv",
    )
    assert any(s.cohorts == ("spike:b1@100",) for s in simulated)


def test_ladder_loci_are_the_selected_loci_of_the_species(tmp_path):
    ladder = ladder_inputs(tmp_path / "ladder")
    found = tables.ladder_loci(ladder / "panel.tsv", ladder / "taxa.tsv", "S. pyogenes cluster")
    assert found == frozenset({"P1", "P2", "P5"})
    write(
        ladder / "taxa-species.tsv",
        ["genome", "species"],
        [["gp", "Streptococcus pyogenes"], ["gq", "Other"]],
    )
    by_species = tables.ladder_loci(
        ladder / "panel.tsv", ladder / "taxa-species.tsv", "Streptococcus pyogenes"
    )
    assert by_species == found


def test_ladder_cohorts_keep_exactly_the_ladder_loci_including_no_spike(tmp_path):
    ladder = ladder_inputs(tmp_path / "ladder")
    samples = load_ladder(ladder)
    panel = tables.read_panel(ladder / "panel.tsv")
    keep = tables.ladder_loci(ladder / "panel.tsv", ladder / "taxa.tsv", "S. pyogenes cluster")
    rows = tables.locus_table(
        samples, panel, min_samples=1, rng=np.random.default_rng(0), ladder_loci=keep
    )
    seen = {}
    for r in rows:
        seen.setdefault(r["cohort"], set()).add(r["locus_id"])
    assert seen == {
        "ladder:per_host@500": set(keep),
        "ladder:shared_mix@500": set(keep),
        "ladder:no_spike@0": set(keep),
    }
    by = {(r["cohort"], r["locus_id"]): r for r in rows}
    assert by[("ladder:no_spike@0", "P2")]["n_samples"] == 1
    assert by[("ladder:no_spike@0", "P1")]["n_samples"] == 0
    assert by[("ladder:per_host@500", "P5")]["n_samples"] == 0
    assert by[("ladder:per_host@500", "P1")]["tier"] == "isolate"
    assert by[("ladder:no_spike@0", "P2")]["tier"] == ""
    without = tables.locus_table(samples, panel, min_samples=1, rng=np.random.default_rng(0))
    assert {r["locus_id"] for r in without if r["cohort"] == "ladder:no_spike@0"} == {"P2", "P4"}
