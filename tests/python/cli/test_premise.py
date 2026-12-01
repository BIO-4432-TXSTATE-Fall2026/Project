import csv

import pytest

pytest.importorskip("scipy")

from hmp_project.cli import main

FAST = ["-L", "5", "-R", "20", "--n-perm", "300", "--n-boot", "100"]


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.fixture
def inputs(tmp_path):
    # g2 is named for a synonym of g1's species: the cluster, not the name, groups them.
    taxa = [("g1", "Alpha one", "Alpha one"), ("g2", "Alpha synonym", "Alpha one"),
            ("gb", "Salmonella bongori", "Salmonella bongori"),
            ("gx", "Other two", "Other two")]  # fmt: skip
    write(
        tmp_path / "taxa.tsv",
        ["genome", "spec", "organism", "species", "genus", "role", "species_cluster"],
        [(g, "s", name, name, name.split()[0], "target", cluster) for g, name, cluster in taxa],
    )
    panel = [(f"A{i}", "g1", "polymorphic") for i in range(8)]
    panel += [(f"A{i}", "g2", "monomorphic") for i in range(8)]
    panel += [(f"B{i}", "gb", "polymorphic") for i in range(8)]
    panel += [("M0", "g1", "polymorphic"), ("M0", "gx", "monomorphic")]
    write(tmp_path / "panel.tsv", ["locus_id", "genome", "poly_status"], panel)

    meta, alleles = [], []
    for site in ("a", "b", "c"):
        for h in range(6):
            meta.append((f"{site}{h}", "hmp", site, "BI", "", ""))
            alleles += [(f"{site}{h}", f"A{i}", 20 + (h + i) % 3, 4) for i in range(8)]
            alleles += [(f"{site}{h}", "M0", 20, 4)]
    for r in range(6):
        meta.append((f"run{r}", "salter", "", "", "kit", "1"))
        alleles += [(f"run{r}", f"B{i}", 30, 4) for i in range(8)]
    write(tmp_path / "samples.tsv", ["sample", "source", "site", "center", "kit", "dilution"], meta)
    write(tmp_path / "alleles.tsv", ["sample", "locus_id", "allele_bp", "reads"], alleles)
    return tmp_path


def run(inputs, *extra):
    main(
        ["entropy", "premise", "--alleles", str(inputs / "alleles.tsv"),
         "--panel", str(inputs / "panel.tsv"), "--taxa", str(inputs / "taxa.tsv"),
         "--samples", str(inputs / "samples.tsv"), *FAST, *extra,
         "--out-samples", str(inputs / "ps.tsv"), "--out-cohorts", str(inputs / "pc.tsv"),
         "--out-gate", str(inputs / "pg.tsv")]
    )  # fmt: skip


def test_premise_writes_the_three_tables(inputs, capsys):
    run(inputs)
    gate = read(inputs / "pg.tsv")
    assert len(gate) == 1
    # the three Alpha one cohorts run against the 6 clonal runs; no method controls given
    assert gate[0]["verdict"] == "pass_pending_controls"
    assert gate[0]["n_evaluable"] == "3" and gate[0]["controls"] == "missing"
    assert gate[0]["n_loci_multispecies"] == "1"  # M0 spans two species
    assert (gate[0]["L"], gate[0]["R"], gate[0]["seed"]) == ("5", "20", "1")
    cohorts = {r["cohort"]: r for r in read(inputs / "pc.tsv")}
    assert cohorts["control:Salmonella bongori"]["kind"] == "control"
    assert cohorts["Alpha one@a"]["evaluable"] == "true"
    assert float(cohorts["Alpha one@a"]["q"]) < 0.05
    samples = read(inputs / "ps.tsv")
    assert {r["eligible_loci"] for r in samples if r["cohort"] == "Alpha one@a"} == {"8"}
    assert "multi-species" in capsys.readouterr().out


def test_premise_is_reproducible(inputs):
    run(inputs)
    first = (inputs / "ps.tsv").read_text(), (inputs / "pc.tsv").read_text()
    run(inputs)
    assert first == ((inputs / "ps.tsv").read_text(), (inputs / "pc.tsv").read_text())


def test_premise_scores_method_controls(inputs):
    pseudo, groups = [], []
    for group, locus_prefix in (("clonal", "B"), ("diverse:Alpha one", "A")):
        for i in range(6):
            name = f"sim-{group}-{i}"
            groups.append((name, group))
            pseudo += [
                (name, f"{locus_prefix}{k}", 30 if group == "clonal" else 20 + (i + k) % 3, 3)
                for k in range(8)
            ]
    write(inputs / "pseudo.tsv", ["sample", "locus_id", "allele_bp", "reads"], pseudo)
    write(inputs / "groups.tsv", ["sample", "control_group"], groups)
    run(
        inputs,
        "--control-alleles", str(inputs / "pseudo.tsv"),
        "--control-groups", str(inputs / "groups.tsv"),
    )  # fmt: skip
    gate = read(inputs / "pg.tsv")[0]
    # the required Streptococcus groups are absent, so the controls are still missing
    assert gate["controls"] == "missing"
    kinds = {r["cohort"]: r["kind"] for r in read(inputs / "pc.tsv")}
    assert kinds["clonal"] == "clonal" and kinds["diverse:Alpha one"] == "diverse"


def test_premise_needs_both_control_inputs(inputs):
    write(inputs / "pseudo.tsv", ["sample", "locus_id", "allele_bp", "reads"], [])
    with pytest.raises(SystemExit, match="go together"):
        run(inputs, "--control-alleles", str(inputs / "pseudo.tsv"))


def test_premise_rejects_a_panel_genome_without_taxa(inputs):
    write(
        inputs / "panel.tsv", ["locus_id", "genome", "poly_status"], [("A0", "zz", "polymorphic")]
    )
    with pytest.raises(SystemExit, match="zz"):
        run(inputs)
