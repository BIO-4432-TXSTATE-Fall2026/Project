from __future__ import annotations

import csv
import gzip

import pytest

from hmp_project.cli import main
from hmp_project.cli import spike_check as check_cli
from hmp_project.cli import spike_mix as mix_cli

PANEL = (
    "locus_id\tgenome\trep_length\tmotif_length\n"
    "L000001\tg1\t30\t3\n"
    "L000002\tg1\t20\t2\n"
    "L000003\tg1\t12\t4\n"
    "L000001\tg2\t33\t3\n"
    "L000004\tg2\t40\t5\n"
)
ALLELES = (
    "sample\tlocus_id\tallele_bp\treads\n"
    # g1@1000: L000001 exact, L000002 one unit off, L000003 far off, L000004 unexpected.
    # L000001 also has a minority wrong allele that the modal call ignores.
    "g1@1000\tL000001\t30\t9\n"
    "g1@1000\tL000001\t33\t2\n"
    "g1@1000\tL000002\t22\t4\n"
    "g1@1000\tL000003\t20\t3\n"
    "g1@1000\tL000004\t40\t5\n"
    "g1@10\tL000001\t30\t1\n"
    "H1\tL000001\t30\t8\n"
    "H1\tL000009\t50\t3\n"
    "H2\tL000002\t20\t5\n"
)
STATS = "sample\treads_in\n" + "".join(f"{s}\t1\n" for s in ("g1@10", "g1@1000", "g2@10"))


@pytest.fixture(autouse=True)
def _in_tmp_path(tmp_path, monkeypatch):
    """Run each test in its own directory, so an output left at its default path, such as
    ``spike-recruitment.tsv``, never lands in the repository."""
    monkeypatch.chdir(tmp_path)


def write(tmp_path, name: str, text: str):
    path = tmp_path / name
    path.write_text(text)
    return path


def rows(path) -> list[dict[str, str]]:
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_spike_check_scores_modal_calls_against_the_panel(tmp_path):
    out = tmp_path / "spike-check.tsv"
    main(
        [
            "spike-check",
            f"--panel={write(tmp_path, 'panel.tsv', PANEL)}",
            f"--alleles={write(tmp_path, 'alleles.tsv', ALLELES)}",
            f"--stats={write(tmp_path, 'stats.tsv', STATS)}",
            f"--out={out}",
        ]
    )
    by_sample = {(r["genome"], r["reads"]): r for r in rows(out)}
    deep = by_sample[("g1", "1000")]
    assert deep["loci_expected"] == "3"
    assert deep["loci_called"] == "3"
    assert deep["exact_fraction"] == "0.3333"
    assert deep["within_one_unit_fraction"] == "0.6667"
    assert deep["loci_unexpected"] == "1"
    assert by_sample[("g1", "10")]["exact_fraction"] == "1.0000"
    # A sample with no allele at all is still reported, with nothing to score.
    empty = by_sample[("g2", "10")]
    assert (empty["loci_called"], empty["exact_fraction"]) == ("0", "NA")


def test_spike_check_scores_a_heldout_genome_as_expecting_no_loci(tmp_path):
    out = tmp_path / "spike-check.tsv"
    alleles = ALLELES + "h1@1000\tL000001\t30\t4\nh1@1000\tL000004\t41\t2\n"
    stats = STATS + "h1@1000\t1\n"
    main(
        [
            "spike-check",
            f"--panel={write(tmp_path, 'panel.tsv', PANEL)}",
            f"--alleles={write(tmp_path, 'alleles.tsv', alleles)}",
            f"--stats={write(tmp_path, 'stats.tsv', stats)}",
            f"--out={out}",
        ]
    )
    heldout = {(r["genome"], r["reads"]): r for r in rows(out)}[("h1", "1000")]
    assert (heldout["loci_expected"], heldout["loci_called"]) == ("0", "0")
    assert (heldout["exact_fraction"], heldout["loci_unexpected"]) == ("NA", "2")


def test_a_tie_between_alleles_goes_to_the_shorter():
    from collections import Counter

    counts = Counter({("L1", 30): 2, ("L1", 33): 2, ("L2", 9): 1})
    assert check_cli.modal_calls(counts) == {"L1": 30, "L2": 9}


def test_spike_check_rejects_a_sample_that_is_not_a_spike(tmp_path):
    not_a_spike = "sample\treads_in\nSRS1\t1\n"
    with pytest.raises(SystemExit, match="not a spike sample"):
        main(
            [
                "spike-check",
                f"--panel={write(tmp_path, 'panel.tsv', PANEL)}",
                f"--alleles={write(tmp_path, 'alleles.tsv', ALLELES)}",
                f"--stats={write(tmp_path, 'stats.tsv', not_a_spike)}",
            ]
        )


def test_split_sample_keeps_dots_and_at_signs_in_a_genome_name():
    assert check_cli.split_sample("GCF_000009045.2@1000") == ("GCF_000009045.2", 1000)
    assert check_cli.split_sample("a@b@10") == ("a@b", 10)


GENERA = {"g1": "A", "g2": "A", "g3": "B", "g4": "B"}
SPECIES = {"g1": "A a", "g2": "A b", "g3": "B a", "g4": "B b"}
TAXA = "genome\tgenus\tspecies\n" + "".join(
    f"{g}\t{genus}\t{SPECIES[g]}\n" for g, genus in GENERA.items()
)
POOL = 40  # read pairs per pool; the first 10 are spanning fragments
PANEL_MIX = PANEL + "L000005\tg3\t20\t2\nL000005\tg4\t20\t2\n"
HOSTS = (
    "sample\tlocus_id\tallele_bp\treads\n"
    "H1\tL000001\t30\t8\nH1\tL000009\t50\t3\nH2\tL000002\t20\t5\nH3\tL000001\t30\t1\n"
)


def write_pool(tmp_path, genome: str, locus: str, allele: int, pairs: int = POOL):
    path = tmp_path / f"{genome}@{pairs}.fragments.tsv.gz"
    with gzip.open(path, "wt") as f:
        f.write("fragment\tlocus_id\tallele_bp\n")
        for i in range(10):
            f.write(f"f{i:02d}\t{locus}\t{allele}\n")
    return path


def run_mix(tmp_path, *extra: str, depths: str = "10 20"):
    pools = [
        write_pool(tmp_path, "g1", "L000001", 30),
        write_pool(tmp_path, "g2", "L000001", 33),
        write_pool(tmp_path, "g3", "L000005", 20),
        write_pool(tmp_path, "g4", "L000005", 22),
    ]
    main(
        [
            "spike-mix",
            f"--panel={write(tmp_path, 'panel.tsv', PANEL_MIX)}",
            f"--hosts={write(tmp_path, 'hosts.tsv', HOSTS)}",
            f"--taxa={write(tmp_path, 'taxa.tsv', TAXA)}",
            f"--depths={depths}",
            "--duplicates=1",
            f"--out={tmp_path / 'alleles-spiked.tsv'}",
            f"--labels={tmp_path / 'spike-labels.tsv'}",
            f"--batches={tmp_path / 'spike-batches.tsv'}",
            "--host-pattern=^H",
            "--fragments",
            *map(str, pools),
            *extra,
        ]
    )
    return (
        rows(tmp_path / "alleles-spiked.tsv"),
        rows(tmp_path / "spike-labels.tsv"),
        rows(tmp_path / "spike-batches.tsv"),
    )


def test_batches_take_one_species_per_genus_and_duplicate_a_set(tmp_path):
    _, _, batches = run_mix(tmp_path)
    members: dict[str, set[str]] = {}
    for r in batches:
        members.setdefault(r["batch"], set()).add(r["genome"])
        assert r["genus"] == GENERA[r["genome"]]
    assert set(members) == {"b1", "b2", "dup1"}
    for genomes in members.values():
        assert {GENERA[g] for g in genomes} == {"A", "B"} and len(genomes) == 2
    assert members["b1"] | members["b2"] == set(GENERA)
    assert members["b1"].isdisjoint(members["b2"])
    assert members["dup1"] in (members["b1"], members["b2"])
    for batch in members:
        assert sum(float(r["weight"]) for r in batches if r["batch"] == batch) == pytest.approx(1)


def test_cross_puts_every_batch_on_every_host_at_every_depth(tmp_path):
    genomes = {f"c{i}": "A" if i < 6 else "B" for i in range(12)}
    panel = "locus_id\tgenome\trep_length\tmotif_length\n" + "".join(
        f"L000001\t{g}\t30\t3\n" for g in genomes
    )
    taxa = "genome\tgenus\tspecies\n" + "".join(
        f"{g}\t{genus}\t{g}\n" for g, genus in genomes.items()
    )
    hosts = "sample\tlocus_id\tallele_bp\treads\n" + "".join(
        f"H{i}\tL000001\t30\t1\n" for i in range(7)
    )
    pools = [write_pool(tmp_path, g, "L000001", 30) for g in genomes]
    common = [
        "spike-mix",
        f"--panel={write(tmp_path, 'panel.tsv', panel)}",
        f"--hosts={write(tmp_path, 'hosts.tsv', hosts)}",
        f"--taxa={write(tmp_path, 'taxa.tsv', taxa)}",
        "--depths=10 20 30",
        "--duplicates=2",
        "--host-pattern=^H",
        f"--out={tmp_path / 'a.tsv'}",
        f"--labels={tmp_path / 'l.tsv'}",
        f"--batches={tmp_path / 'b.tsv'}",
    ]
    main([*common, "--cross", "--fragments", *map(str, pools)])
    samples = {r["sample"] for r in rows(tmp_path / "a.tsv")}
    assert len(samples) == 7 * 8 * 3 == 168
    labels = rows(tmp_path / "l.tsv")
    assert {(r["host"], r["batch"], r["depth"]) for r in labels} == {
        (f"H{h}", b, str(d))
        for h in range(7)
        for b in [f"b{i}" for i in range(1, 7)] + ["dup1", "dup2"]
        for d in (10, 20, 30)
    }
    main([*common, "--fragments", *map(str, pools)])
    assert len({r["sample"] for r in rows(tmp_path / "a.tsv")}) == 7 * 3


def test_batches_are_seeded(tmp_path):
    first = run_mix(tmp_path)[2]
    assert run_mix(tmp_path)[2] == first
    other = run_mix(tmp_path, "--seed=2")[2]
    assert other != first


def test_hosts_are_dealt_to_batches_in_order_and_every_depth_is_a_sample(tmp_path):
    alleles, labels, _ = run_mix(tmp_path)
    samples = {r["sample"] for r in alleles}
    assert samples == {
        f"{h}+{b}@{d}" for h, b in (("H1", "b1"), ("H2", "b2"), ("H3", "dup1")) for d in (10, 20)
    }
    assert {(r["sample"], r["host"], r["batch"], r["depth"]) for r in labels} >= {
        ("H1+b1@10", "H1", "b1", "10")
    }


def test_the_draw_is_a_subsample_without_replacement_proportional_to_weight(tmp_path):
    alleles, labels, batches = run_mix(tmp_path, depths="20")
    weights = {(r["batch"], r["genome"]): float(r["weight"]) for r in batches}
    reads = {(r["sample"], r["genome"]): int(r["spike_reads"]) for r in labels if r["genome"]}
    for (sample, genome), n in reads.items():
        batch = sample.split("+")[1].split("@")[0]
        # 20 * w positions of 40 hold 10 spanning fragments: never more than 10 or 20 * w.
        assert n <= min(10, round(20 * weights[(batch, genome)]))
    total = sum(int(r["reads"]) for r in alleles if r["sample"] == "H1+b1@20")
    assert total == sum(n for (s, _), n in reads.items() if s == "H1+b1@20") + 11


def test_hosts_in_the_same_batch_draw_independently(tmp_path):
    pools = [write_pool(tmp_path, g, "L000001", 30 + i, pairs=1000) for i, g in enumerate(GENERA)]
    hosts = "sample\tlocus_id\tallele_bp\treads\n" + "".join(
        f"H{i}\tL000009\t50\t1\n" for i in range(4)
    )
    main(
        [
            "spike-mix",
            f"--panel={write(tmp_path, 'panel.tsv', PANEL_MIX)}",
            f"--hosts={write(tmp_path, 'hosts.tsv', hosts)}",
            f"--taxa={write(tmp_path, 'taxa.tsv', TAXA)}",
            "--depths=1000",
            "--duplicates=0",
            "--host-pattern=^H",
            f"--out={tmp_path / 'a.tsv'}",
            f"--labels={tmp_path / 'l.tsv'}",
            f"--batches={tmp_path / 'b.tsv'}",
            "--fragments",
            *map(str, pools),
        ]
    )
    by_sample: dict[str, dict] = {}
    for r in rows(tmp_path / "a.tsv"):
        by_sample.setdefault(r["sample"], {})[(r["locus_id"], r["allele_bp"])] = r["reads"]
    # H0 and H2 share batch b1; a pool of 1000 holding 10 fragments gives each its own count.
    assert by_sample["H0+b1@1000"] != by_sample["H2+b1@1000"]


def test_batches_sharing_a_genome_on_one_host_draw_independently():
    pool = mix_cli.Pool("g", 1000, [[("L000001", i)] for i in range(1000)])
    first = mix_cli.draw(pool, 100, 1, "H0", "b1", 1000)
    again = mix_cli.draw(pool, 100, 1, "H0", "b1", 1000)
    duplicate = mix_cli.draw(pool, 100, 1, "H0", "dup1", 1000)
    assert first == again
    assert first != duplicate


def test_spike_labels_follow_the_provenance_schema(tmp_path):
    _, labels, _ = run_mix(tmp_path, depths="40")
    assert list(labels[0]) == [
        "sample", "host", "batch", "depth", "locus_id", "genome",
        "spike_reads", "host_reads", "panel_member", "tier",
    ]  # fmt: skip
    assert "contaminant" not in labels[0]
    members = {("L000001", "g1"), ("L000001", "g2"), ("L000005", "g3"), ("L000005", "g4")}
    spiked = [r for r in labels if r["genome"]]
    assert spiked
    for r in spiked:
        assert int(r["spike_reads"]) > 0
        assert (r["panel_member"] == "true") == ((r["locus_id"], r["genome"]) in members)
        assert r["tier"] == "catalog"
    host_only = [r for r in labels if r["sample"].startswith("H1+") and r["locus_id"] == "L000009"]
    assert [(r["genome"], r["spike_reads"], r["host_reads"], r["panel_member"], r["tier"])
            for r in host_only] == [("", "0", "3", "false", "")]  # fmt: skip


def test_a_spike_at_a_locus_the_genome_is_not_a_member_of_is_still_a_contaminant(tmp_path):
    panel = PANEL_MIX + "L000009\tg9\t1\t1\n"
    pool = write_pool(tmp_path, "g1", "L000009", 50)  # not g1's locus in the panel
    others = [write_pool(tmp_path, g, "L000009", 50) for g in ("g2", "g3", "g4")]
    main(
        [
            "spike-mix",
            f"--panel={write(tmp_path, 'panel.tsv', panel)}",
            f"--hosts={write(tmp_path, 'hosts.tsv', HOSTS)}",
            f"--taxa={write(tmp_path, 'taxa.tsv', TAXA)}",
            "--depths=40",
            "--duplicates=0",
            "--host-samples=H1",
            f"--out={tmp_path / 'a.tsv'}",
            f"--labels={tmp_path / 'l.tsv'}",
            f"--batches={tmp_path / 'b.tsv'}",
            "--fragments",
            str(pool),
            *map(str, others),
        ]
    )
    spiked = [r for r in rows(tmp_path / "l.tsv") if r["locus_id"] == "L000009" and r["genome"]]
    assert spiked and all(int(r["spike_reads"]) > 0 for r in spiked)
    assert all(r["panel_member"] == "false" for r in spiked)


def test_spike_mix_takes_the_named_hosts_and_rejects_an_unknown_one(tmp_path):
    alleles, _, _ = run_mix(tmp_path, "--host-samples=H2")
    assert {r["sample"].split("+")[0] for r in alleles} == {"H2"}
    with pytest.raises(SystemExit, match=r"not in .*hosts\.tsv: H9"):
        run_mix(tmp_path, "--host-samples=H9")


def test_spike_mix_spikes_only_the_hosts_the_pattern_names(tmp_path):
    hosts = "sample\tlocus_id\tallele_bp\treads\nSRS1\tL000001\t30\t4\nERR1\tL000001\t30\t4\n"
    pools = [write_pool(tmp_path, g, "L000001", 30) for g in GENERA]
    common = [
        f"--panel={write(tmp_path, 'panel.tsv', PANEL_MIX)}",
        f"--hosts={write(tmp_path, 'hosts.tsv', hosts)}",
        f"--taxa={write(tmp_path, 'taxa.tsv', TAXA)}",
        "--depths=10",
        "--duplicates=0",
    ]
    out = tmp_path / "mixed.tsv"
    outputs = [
        f"--out={out}",
        f"--labels={tmp_path / 'labels.tsv'}",
        f"--batches={tmp_path / 'batches.tsv'}",
    ]
    main(["spike-mix", *common, *outputs, "--fragments", *map(str, pools)])
    assert {r["sample"] for r in rows(out)} == {"SRS1+b1@10"}

    with pytest.raises(SystemExit, match=r"no sample in .*hosts\.tsv matches '\^NONE'"):
        main(["spike-mix", *common, "--host-pattern=^NONE", "--fragments", *map(str, pools)])


def test_a_depth_larger_than_the_pool_is_rejected(tmp_path):
    with pytest.raises(SystemExit, match="exceeds the smallest pool"):
        run_mix(tmp_path, depths="41")


def test_uneven_genera_are_rejected(tmp_path):
    taxa = TAXA.replace("g4\tB", "g4\tA")
    pools = [write_pool(tmp_path, g, "L000001", 30) for g in GENERA]
    with pytest.raises(SystemExit, match="unequal numbers"):
        main(
            [
                "spike-mix",
                f"--panel={write(tmp_path, 'panel.tsv', PANEL_MIX)}",
                f"--hosts={write(tmp_path, 'hosts.tsv', HOSTS)}",
                f"--taxa={write(tmp_path, 'taxa.tsv', taxa)}",
                "--host-pattern=^H",
                "--depths=10",
                "--fragments",
                *map(str, pools),
            ]
        )


PROFILE = (
    "motif_length\tlength_bin\tn_locus_samples\tn_reads\treads_m2\treads_m1\treads_0\treads_p1"
    "\treads_p2\treads_other\tp_m2\tp_m1\tp_0\tp_p1\tp_p2\tp_other\n"
    "3\tall\t10\t100\t0\t20\t70\t10\t0\t0\t0\t0.2\t0.7\t0.1\t0\t0\n"
    "all\tall\t10\t100\t0\t20\t70\t10\t0\t0\t0\t0.2\t0.7\t0.1\t0\t0\n"
)


def test_stutter_shifts_spike_fragments_by_whole_motif_units(tmp_path):
    profile = write(tmp_path, "stutter-profile.tsv", PROFILE)
    alleles, labels, _ = run_mix(tmp_path, f"--stutter={profile}", depths="40")
    (tmp_path / "plain").mkdir()
    plain, plain_labels, _ = run_mix(tmp_path / "plain", depths="40")
    # g1 sits at 30 and g2 at 33, so a shift of one unit lands on 27 to 36.
    assert {int(r["allele_bp"]) for r in alleles if r["locus_id"] == "L000001"} <= {
        27,
        30,
        33,
        36,
    }
    assert alleles != plain
    # Stutter moves reads between alleles of a locus, never between loci or samples.
    per_locus = lambda table: sorted(  # noqa: E731
        (r["sample"], r["locus_id"], int(r["reads"])) for r in table
    )
    summed = lambda table: {  # noqa: E731
        key: sum(n for s, locus, n in per_locus(table) if (s, locus) == key)
        for key in {(r["sample"], r["locus_id"]) for r in table}
    }
    assert summed(alleles) == summed(plain)
    assert labels == plain_labels


def test_stutter_draws_are_seeded():
    class Profile:
        def shifts(self, motif_length, allele):
            return [-motif_length, 0, motif_length], [0.25, 0.5, 0.25]

    pool = mix_cli.Pool("g", 200, [[("L1", 30)] for _ in range(200)])
    shift = mix_cli.Stutter(Profile(), {"L1": 3})
    first = mix_cli.draw(pool, 200, 1, "H0", "b1", 200, shift)
    again = mix_cli.draw(pool, 200, 1, "H0", "b1", 200, shift)
    assert first == again
    assert set(first) == {("L1", 27), ("L1", 30), ("L1", 33)}
    assert sum(first.values()) == 200
    assert mix_cli.draw(pool, 200, 1, "H0", "b1", 200) == {("L1", 30): 200}


# Held-out genomes: h1 and h2 are another strain of g1's species (A a) and another species of
# genus B, so the tiers are strain and species. Each has a pool but no panel row.
HELDOUT_TAXA = "genome\tgenus\tspecies\nh1\tA\tA a\nh2\tB\tB c\n"


def heldout_mix(
    tmp_path, *, taxa: list[str], heldout=("h1", "h2"), catalog=("g1", "g2", "g3", "g4")
):
    pools = [write_pool(tmp_path, g, "L000001", 30 + i) for i, g in enumerate(catalog)]
    pools += [write_pool(tmp_path, g, "L000001", 31) for g in heldout]
    taxa_paths = [write(tmp_path, f"taxa{i}.tsv", text) for i, text in enumerate(taxa)]
    main(
        [
            "spike-mix",
            f"--panel={write(tmp_path, 'panel.tsv', PANEL_MIX)}",
            f"--hosts={write(tmp_path, 'hosts.tsv', HOSTS)}",
            "--depths=10 20",
            "--duplicates=0",
            "--host-samples=H1",
            "--cross",
            f"--out={tmp_path / 'a.tsv'}",
            f"--labels={tmp_path / 'l.tsv'}",
            f"--batches={tmp_path / 'b.tsv'}",
            f"--recruitment={tmp_path / 'r.tsv'}",
            "--fragments",
            *map(str, pools),
            "--taxa",
            *map(str, taxa_paths),
        ]
    )
    return rows(tmp_path / "l.tsv"), rows(tmp_path / "b.tsv"), rows(tmp_path / "r.tsv")


def test_heldout_genomes_get_their_own_batches_and_tiers(tmp_path):
    labels, batches, _ = heldout_mix(tmp_path, taxa=[TAXA, HELDOUT_TAXA])
    members: dict[str, set[str]] = {}
    for r in batches:
        members.setdefault(r["batch"], set()).add(r["genome"])
    assert set(members) == {"b1", "b2", "h1"}
    assert members["h1"] == {"h1", "h2"}
    assert {r["genome"]: r["tier"] for r in batches} == {
        "g1": "catalog",
        "g2": "catalog",
        "g3": "catalog",
        "g4": "catalog",
        "h1": "strain",
        "h2": "species",
    }
    spiked = {r["genome"]: r["tier"] for r in labels if r["genome"]}
    assert spiked["h1"] == "strain" and spiked["h2"] == "species"
    assert all(r["panel_member"] == "false" for r in labels if r["genome"] in ("h1", "h2"))
    assert {r["tier"] for r in labels if not r["genome"]} == {""}


def test_recruitment_counts_calls_and_scales_them_to_a_million_pairs(tmp_path):
    _, batches, recruitment = heldout_mix(tmp_path, taxa=[TAXA, HELDOUT_TAXA])
    weights = {(r["batch"], r["genome"]): float(r["weight"]) for r in batches}
    assert list(recruitment[0]) == list(mix_cli.RECRUITMENT_COLUMNS)
    assert len(recruitment) == 3 * 2 * 2  # batches x genomes x depths
    for r in recruitment:
        pairs = round(int(r["depth"]) * weights[(r["batch"], r["genome"])])
        assert int(r["pairs"]) == pairs
        assert r["hosts"] == "1"
        assert float(r["calls"]) <= min(pairs, 10)
        if pairs:
            assert float(r["calls_per_mpairs"]) == pytest.approx(
                float(r["calls"]) / pairs * 1e6, abs=0.06
            )
        else:
            assert r["calls_per_mpairs"] == "NA"
    assert {r["tier"] for r in recruitment if r["genome"] == "h1"} == {"strain"}


def test_recruitment_rate_arithmetic():
    out = {("b1", "g", 100): [(4, 2), (6, 4)]}
    design = {"b1": {"g": 0.5}}
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "r.tsv"
        mix_cli.write_recruitment(path, out, design, {"g": "A"}, {"g": "catalog"})
        (row,) = rows(path)
    assert row == {
        "batch": "b1",
        "genome": "g",
        "genus": "A",
        "tier": "catalog",
        "depth": "100",
        "hosts": "2",
        "pairs": "50",
        "calls": "5.00",
        "calls_per_mpairs": "100000.0",
        "loci": "3.00",
    }


def test_two_taxa_tables_are_merged_and_a_missing_genome_is_rejected(tmp_path):
    labels, _, _ = heldout_mix(tmp_path, taxa=[TAXA, HELDOUT_TAXA])
    assert {r["genome"] for r in labels} >= {"h1", "h2"}
    (tmp_path / "again").mkdir()
    with pytest.raises(SystemExit, match=r"not in .*taxa0\.tsv.*: h1, h2"):
        heldout_mix(tmp_path / "again", taxa=[TAXA])


def test_a_pool_set_with_no_catalog_genome_is_rejected(tmp_path):
    with pytest.raises(SystemExit, match="no pool's genome is in"):
        heldout_mix(tmp_path, taxa=[HELDOUT_TAXA], catalog=())
