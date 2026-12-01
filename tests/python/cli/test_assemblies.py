from __future__ import annotations

import urllib.parse

import pytest

from hmp_project.cli import main
from hmp_project.cli.assemblies import one_per_strain, select, select_species


def report(accession, strain, date):
    return {
        "accession": accession,
        "organism": {
            "organism_name": f"Species x {strain}",
            "infraspecific_names": {"strain": strain},
        },
        "assembly_info": {"release_date": date},
    }


def row(accession, strain, date=""):
    return {"accession": accession, "strain": strain, "organism": "", "release_date": date}


class FakeNCBI:
    """Serves ``reports`` in pages of two; a one-row request returns only a count."""

    def __init__(self, reports):
        self.reports = reports
        self.urls = []

    def __call__(self, url):
        self.urls.append(url)
        query = urllib.parse.parse_qs(urllib.parse.urlsplit(url).query)
        if query["page_size"] == ["1"]:
            return {"total_count": len(self.reports)}
        start = int(query.get("page_token", ["0"])[0])
        page = {"reports": self.reports[start : start + 2]}
        if start + 2 < len(self.reports):
            page["next_page_token"] = str(start + 2)
        return page


def test_one_assembly_per_strain_keeps_the_latest_release():
    rows = [
        row("GCF_1.1", "A", "2020-01-01"),
        row("GCF_2.1", "a", "2021-01-01"),
        row("GCF_3.1", ""),
        row("GCF_4.1", ""),
    ]
    assert [r["accession"] for r in one_per_strain(rows)] == ["GCF_2.1", "GCF_3.1", "GCF_4.1"]
    required = frozenset({"GCF_1.1"})
    assert one_per_strain(rows, required)[0]["accession"] == "GCF_1.1"


def test_selection_is_seeded_and_independent_of_input_order():
    rows = [row(f"GCF_{i:03}.1", f"s{i}") for i in range(30)]
    first = select(rows, limit=20, seed=1)
    assert len(first) == 20
    assert first == select(rows[::-1], limit=20, seed=1)
    assert first != select(rows, limit=20, seed=2)
    assert select(rows[:5], limit=20, seed=1) == rows[:5]


def test_required_accessions_are_always_selected():
    rows = [row(f"GCF_{i:03}.1", f"s{i}") for i in range(30)]
    chosen = select(rows, limit=5, seed=1, required=frozenset({"GCF_029.1", "GCF_028.1"}))
    assert len(chosen) == 5
    assert {"GCF_029.1", "GCF_028.1"} <= {r["accession"] for r in chosen}


def test_species_pages_through_reports_and_counts_each_rule():
    fake = FakeNCBI([report(f"GCF_{i}.1", f"s{i}", "2020-01-01") for i in range(5)])
    counts, selected = select_species("Streptococcus mitis", fake, limit=3, seed=1)
    assert [label for label, _ in counts] == [
        "refseq",
        "complete",
        "typical",
        "not-mag",
        "one-per-strain",
        "selected",
    ]
    assert counts[-2:] == [("one-per-strain", 5), ("selected", 3)]
    assert len(selected) == 3
    last = fake.urls[-1]
    assert "page_token=" in last
    assert "Streptococcus%20mitis" in last
    assert "filters.exclude_atypical=true" in last
    assert "filters.assembly_source=refseq" in last
    assert "filters.assembly_level=complete_genome" in last
    assert "filters.is_metagenome_derived=metagenome_derived_exclude" in last
    # The count requests add the rules one at a time.
    assert "assembly_level" not in fake.urls[0]
    assert "exclude_atypical" not in fake.urls[1]


def test_cli_writes_the_selection(tmp_path, monkeypatch, capsys):
    fake = FakeNCBI(
        [report("GCF_9.1", "NCTC 1", "2020-01-01"), report("GCF_8.1", "B", "2020-01-01")]
    )
    monkeypatch.setattr("hmp_project.cli.assemblies.fetch_json", fake)
    out = tmp_path / "sel.tsv"
    main(["assemblies", "Salmonella bongori", "--require=GCF_9.1", f"--out={out}"])
    lines = out.read_text().splitlines()
    assert lines[0] == "species\taccession\tstrain\torganism"
    assert [line.split("\t")[:2] for line in lines[1:]] == [
        ["Salmonella bongori", "GCF_8.1"],
        ["Salmonella bongori", "GCF_9.1"],
    ]
    assert "2 assemblies" in capsys.readouterr().out


def test_cli_rejects_a_required_accession_that_fails_the_rules(tmp_path, monkeypatch):
    monkeypatch.setattr(
        "hmp_project.cli.assemblies.fetch_json", FakeNCBI([report("GCF_8.1", "B", "2020-01-01")])
    )
    with pytest.raises(SystemExit, match=r"GCF_7\.1"):
        main(["assemblies", "X y", "--require=GCF_7.1", f"--out={tmp_path / 'o.tsv'}"])


def test_excluded_accessions_are_dropped_after_the_one_per_strain_rule():
    rows = [
        row("GCF_001.1", "A", "2020-01-01"),
        row("GCF_002.1", "a", "2021-01-01"),  # the chosen assembly of strain A
        row("GCF_003.1", "B"),
    ]
    chosen = select(rows, limit=10, seed=1, exclude=frozenset({"GCF_002.1"}))
    # Strain A is dropped, not replaced by its older assembly.
    assert [r["accession"] for r in chosen] == ["GCF_003.1"]


def test_exclusion_leaves_the_seeded_draw_to_the_remaining_candidates():
    rows = [row(f"GCF_{i:03}.1", f"s{i}") for i in range(30)]
    exclude = frozenset(f"GCF_{i:03}.1" for i in range(10))
    chosen = select(rows, limit=10, seed=2, exclude=exclude)
    assert len(chosen) == 10
    assert not exclude & {r["accession"] for r in chosen}
    assert chosen == select(rows[::-1], limit=10, seed=2, exclude=exclude)


def test_species_counts_the_candidates_left_after_exclusion():
    fake = FakeNCBI([report(f"GCF_{i}.1", f"s{i}", "2020-01-01") for i in range(5)])
    counts, selected = select_species(
        "X y", fake, limit=10, seed=1, exclude=frozenset({"GCF_0.1", "GCF_1.1"})
    )
    assert counts[-3:] == [("one-per-strain", 5), ("not-excluded", 3), ("selected", 3)]
    assert [r["accession"] for r in selected] == ["GCF_2.1", "GCF_3.1", "GCF_4.1"]


def test_cli_excludes_every_accession_of_the_specs_it_is_given(tmp_path, monkeypatch):
    specs = tmp_path / "specs"
    specs.mkdir()
    (specs / "a.json").write_text('{"accessions": ["GCF_8.1"]}')
    (specs / "a.lock.json").write_text('{"files": []}')
    monkeypatch.setattr(
        "hmp_project.cli.assemblies.fetch_json",
        FakeNCBI([report("GCF_8.1", "A", "2020-01-01"), report("GCF_9.1", "B", "2020-01-01")]),
    )
    out = tmp_path / "sel.tsv"
    main(["assemblies", "X y", f"--exclude-specs={specs}/*.json", f"--out={out}"])
    assert [line.split("\t")[1] for line in out.read_text().splitlines()[1:]] == ["GCF_9.1"]
    with pytest.raises(SystemExit, match="matches no spec"):
        main(["assemblies", "X y", f"--exclude-specs={specs}/none*.json", f"--out={out}"])
