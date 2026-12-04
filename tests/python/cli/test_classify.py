import csv
import math

import numpy as np
import pytest

pytest.importorskip("scipy")
pytest.importorskip("sklearn")
pytest.importorskip("lightgbm")
pytest.importorskip("shap")

from hmp_project.classify import features, params
from hmp_project.cli import main

FAST = ["--min-samples", "3", "--n-match", "3", "--n-rep", "2", "--n-perm", "20"]


def write(path, header, rows):
    path.write_text("\n".join("\t".join(map(str, r)) for r in [header, *rows]) + "\n")


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader((x for x in f if not x.startswith("#")), delimiter="\t"))


@pytest.fixture
def inputs(tmp_path):
    rng = np.random.default_rng(0)
    panel = []
    for genus in ("G1", "G2", "G3"):
        panel += [(f"T{genus}{i}", 6, genus, "target", "false") for i in range(3)]
    for genus in ("K1", "K2"):
        panel += [(f"K{genus}{i}", 4, genus, "kit", "false") for i in range(3)]
    panel += [("B0", 3, "Sb", "bongori", "false"), ("S0", 2, "G1,K1", "target", "true")]
    write(
        tmp_path / "panel.tsv",
        ["locus_id", "motif_length", "genera", "role", "shared", "purity", "rep_length", "motif"],
        [(*p, 0.9, 5 * p[1], "AC" * (p[1] // 2) or "A") for p in panel],
    )
    meta, alleles, depths = [], [], []

    def sample(name, source, site, center, kit, dilution, clonal):
        meta.append((name, source, site, center, kit, dilution))
        depths.append((name, 5000))
        for locus, motif, *_ in panel:
            base = 30 + int(rng.integers(0, 4)) * motif
            counts = {base: int(rng.integers(8, 12))}
            if not clonal:
                for offset in (-2, -1, 1, 2):
                    counts[base + offset * motif] = int(rng.integers(1, 6))
            for bp, reads in counts.items():
                alleles.append((name, locus, bp, reads))

    for i in range(6):
        sample(f"SRS{i}", "hmp", "stool", "AB"[i % 2], "", "", clonal=False)
    for kit in ("KitA", "KitB"):
        for step in range(1, 7):
            sample(f"{kit}{step}", "salter", "", "UBP", kit, step, clonal=True)
    sample("Blank", "salter", "", "UBP", "", "", clonal=True)
    for clone in ("Spyogenes-A", "Spyogenes-B"):
        for run in range(6):
            sample(f"{clone}-R{run}", "clone", clone, "", "", "", clonal=True)
    write(tmp_path / "samples.tsv", ["sample", "source", "site", "center", "kit", "dilution"], meta)
    write(tmp_path / "alleles.tsv", ["sample", "locus_id", "allele_bp", "reads"], alleles)
    write(tmp_path / "summary.tsv", ["sample", "reads_seen"], depths)
    spiked, labels = [], []
    for host in range(6):
        for batch in ("b1", "b2"):
            name = f"SRS{host}+{batch}@1000"
            for locus in ("KK10", "KK11", "KK12", "KK20", "KK21", "KK22"):
                base = 40 if batch == "b1" else 52
                spiked.append((name, locus, base, 9))
                labels.append(
                    (name, f"SRS{host}", batch, 1000, locus, "g", 9, 0, "true", "catalog")
                )
    write(tmp_path / "spiked.tsv", ["sample", "locus_id", "allele_bp", "reads"], spiked)
    write(
        tmp_path / "labels.tsv",
        ["sample", "host", "batch", "depth", "locus_id", "genome", "spike_reads", "host_reads",
         "panel_member", "tier"],
        labels,
    )  # fmt: skip
    cells = [(m[0], "", "", m[4], m[5], 0, 10**8) for m in meta if m[1] == "salter" and m[4]]
    write(
        tmp_path / "concentration.tsv",
        ["run", "sample", "alias", "kit", "dilution_step", "dilution_number", "input_cells"],
        [*cells[:-2], (*cells[-2][:-1], ""), ("Blank", "", "", "", "", "", "")],
    )
    entropy = [
        "--alleles", str(tmp_path / "alleles.tsv"),
        "--spiked", str(tmp_path / "spiked.tsv"), "--labels", str(tmp_path / "labels.tsv"),
        "--panel", str(tmp_path / "panel.tsv"), "--samples", str(tmp_path / "samples.tsv"),
        "--filter-summary", str(tmp_path / "summary.tsv"),
    ]  # fmt: skip
    main(["entropy", "tables", *entropy, *FAST, "--out-locus", str(tmp_path / "locus.tsv"),
          "--out-sample", str(tmp_path / "sample.tsv"),
          "--out-depth-match", str(tmp_path / "depth-match.tsv")])  # fmt: skip
    main(["entropy", "stutter", *entropy[:2], *entropy[6:], "--min-locus-samples", "5",
          "--out", str(tmp_path / "stutter.tsv")])  # fmt: skip
    return tmp_path


def run_features(d, out, seed=1):
    main(["classify", "features", "--locus-table", str(d / "locus.tsv"),
          "--sample-table", str(d / "sample.tsv"), "--stutter-profile", str(d / "stutter.tsv"),
          "--panel", str(d / "panel.tsv"), "--samples", str(d / "samples.tsv"),
          "--labels", str(d / "labels.tsv"), "--n-sim", "20", "--seed", str(seed),
          "--out", str(out)])  # fmt: skip


def test_features_command(inputs):
    run_features(inputs, inputs / "features.tsv")
    rows = read(inputs / "features.tsv")
    assert tuple(rows[0]) == features.COLUMNS
    by_split = {r["split"] for r in rows}
    assert by_split == {"train", "salter_kit", "salter_bongori", "hmp_other"}
    assert {r["cohort"] for r in rows if r["split"] == "salter_kit"} == {
        "salter:KitA",
        "salter:KitB",
    }
    assert {r["cohort"] for r in rows if r["split"] == "salter_bongori"} == {"salter:all"}
    keys = [(r["cohort"], r["locus_id"]) for r in rows]
    assert len(keys) == len(set(keys))
    assert {r["cohort"] for r in rows if r["label"] == "1"} == {
        "clone:Spyogenes-A",
        "clone:Spyogenes-B",
    }
    assert {r["cohort"] for r in rows if r["label"] == "0"} == {"hmp:stool"}
    assert not any(r["cohort"].startswith("spike:") for r in rows)
    assert all(r["locus_id"] != "S0" for r in rows)
    clone = next(r for r in rows if r["cohort"] == "clone:Spyogenes-A")
    assert math.isfinite(float(clone["log_fragments"]))
    hmp = next(r for r in rows if r["cohort"] == "hmp:stool")
    assert float(hmp["motif_length"]) == 3
    assert float(hmp["motif_gc"]) == pytest.approx(0.5)
    assert float(hmp["rep_over_motif"]) == pytest.approx(5.0)


def test_unmeasurable_rows_are_left_out(inputs):
    lines = (inputs / "locus.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    column = header.index("n_samples")
    edited = [lines[0]]
    for line in lines[1:]:
        cells = line.split("\t")
        if cells[0] == "clone:Spyogenes-A":
            cells[column] = "1"
        edited.append("\t".join(cells))
    (inputs / "locus.tsv").write_text("\n".join(edited) + "\n")
    run_features(inputs, inputs / "features.tsv")
    rows = read(inputs / "features.tsv")
    assert "clone:Spyogenes-A" not in {r["cohort"] for r in rows}
    assert "clone:Spyogenes-B" in {r["cohort"] for r in rows}


def test_train_command_writes_every_table(inputs):
    run_features(inputs, inputs / "features.tsv")
    out = inputs / "model"
    main(["classify", "train", "--features", str(inputs / "features.tsv"), "--n-boot", "20",
          "--out-dir", str(out)])  # fmt: skip
    names = {"cv", "scores", "shap", "shap-summary", "genus-calls", "ablation"}
    assert {p.stem for p in out.glob("*.tsv")} == names
    cv = read(out / "cv.tsv")
    assert {r["unit"] for r in cv} == {"genus", "pooled", "source"}
    assert {r["source"] for r in cv if r["unit"] == "source"} == {"isolate", "salter_bongori"}
    assert {r["genus"] for r in cv if r["unit"] == "genus"} >= {"G1", "G2", "G3"}
    assert len(read(out / "scores.tsv")) == len(read(inputs / "features.tsv"))
    assert {r["feature"] for r in read(out / "shap-summary.tsv")} == set(features.HEADLINE)
    assert {r["model"] for r in read(out / "genus-calls.tsv")} == {"isolation_forest"}


def test_train_loci_all_keeps_the_bongori_clone_out_of_training(inputs):
    run_features(inputs, inputs / "features.tsv")
    for loci in ("all", "polymorphic"):
        main(["classify", "train", "--features", str(inputs / "features.tsv"), "--n-boot", "10",
              "--loci", loci, "--out-dir", str(inputs / loci)])  # fmt: skip
    kinds = {
        loci: {r["score_kind"] for r in read(inputs / loci / "scores.tsv")
               if r["split"] == "salter_bongori"}
        for loci in ("all", "polymorphic")
    }  # fmt: skip
    assert kinds["all"] == {"final"} and "oof" in kinds["polymorphic"]


def test_seed_makes_every_table_byte_identical(inputs):
    for name in ("a", "b"):
        run_features(inputs, inputs / f"{name}-features.tsv", seed=2)
        main(["classify", "train", "--features", str(inputs / f"{name}-features.tsv"),
              "--n-boot", "20", "--seed", "2", "--out-dir", str(inputs / name)])  # fmt: skip
    assert (inputs / "a-features.tsv").read_bytes() == (inputs / "b-features.tsv").read_bytes()
    for path in (inputs / "a").glob("*.tsv"):
        assert path.read_bytes() == (inputs / "b" / path.name).read_bytes()


def test_abundance_drops_runs_without_concentration(inputs):
    main(["classify", "abundance", "--alleles", str(inputs / "alleles.tsv"),
          "--panel", str(inputs / "panel.tsv"), "--samples", str(inputs / "samples.tsv"),
          "--concentration", str(inputs / "concentration.tsv"),
          "--out-abundance", str(inputs / "abundance.tsv"),
          "--out-concentration", str(inputs / "used.tsv")])  # fmt: skip
    matrix = read(inputs / "abundance.tsv")
    assert [r["run"] for r in matrix] == [f"KitA{i}" for i in range(1, 7)] + [
        f"KitB{i}" for i in range(1, 5)
    ]
    assert "S0" not in matrix[0] and {"G1", "K1", "Sb"} <= set(matrix[0])
    last = (inputs / "abundance.tsv").read_text().splitlines()[-1]
    assert last == "# dropped (no input_cells): Blank,KitB5,KitB6"
    used = read(inputs / "used.tsv")
    assert list(used[0]) == ["run", "kit", "input_cells"] and len(used) == 10


def test_compare_scores_methods_against_the_truth(inputs):
    write(
        inputs / "calls.tsv",
        ["cohort", "genus", "role", "split", "n_loci", "median_score", "threshold", "flagged",
         "model"],
        [("salter:KitA", "K1", "kit", "salter_kit", 3, 0.9, 0.5, "true", "gb"),
         ("salter:KitB", "K1", "kit", "salter_kit", 3, 0.2, 0.5, "false", "gb"),
         ("salter:KitA", "K2", "kit", "salter_kit", 3, 0.2, 0.5, "false", "gb"),
         ("salter:all", "Sb", "bongori", "salter_bongori", 1, 0.8, 0.5, "true", "gb")],
    )  # fmt: skip
    write(
        inputs / "decontam.tsv",
        ["genus", "freq", "prev", "p", "p_batch", "contaminant", "mode"],
        [("K1", 1, 2, 0.01, "NA", "TRUE", "pooled"), ("K2", 1, 2, 0.5, "NA", "FALSE", "pooled"),
         ("Sb", 1, 2, 0.9, "NA", "FALSE", "pooled"), ("K1", 1, 2, "NA", 0.02, "NA", "batch"),
         ("Sb", 1, 2, "NA", 0.04, "TRUE", "batch")],
    )  # fmt: skip
    main(["classify", "compare", "--decontam", str(inputs / "decontam.tsv"),
          "--genus-calls", str(inputs / "calls.tsv"), "--panel", str(inputs / "panel.tsv"),
          "--out", str(inputs / "baseline.tsv")])  # fmt: skip
    rows = read(inputs / "baseline.tsv")
    method = {r["method"]: r for r in rows if r["row_type"] == "method"}
    assert method["classify"]["tp"] == "1" and method["classify"]["fn"] == "1"
    assert float(method["classify"]["sensitivity"]) == 0.5
    assert method["classify"]["fp"] == "0" and method["classify"]["tn"] == "0"
    assert method["classify"]["n_control"] == "0"
    assert method["classify"]["specificity"] == "NA"
    truth = {(r["method"], r["genus"]): r["truth"] for r in rows if r["row_type"] == "genus"}
    assert truth[("classify", "Sb")] == "clone" and truth[("decontam_pooled", "Sb")] == "control"
    called = {(r["method"], r["genus"]): r["called"] for r in rows if r["row_type"] == "genus"}
    assert called[("classify", "Sb")] == "true"
    assert method["decontam_pooled"]["tp"] == "1" and method["decontam_pooled"]["n_control"] == "1"
    assert method["decontam_batch"]["fp"] == "1" and method["decontam_batch"]["tp"] == "0"
    genus = [r for r in rows if r["row_type"] == "genus" and r["method"] == "decontam_batch"]
    assert {r["genus"]: r["called"] for r in genus}["K2"] == "NA"


def test_transfer_reports_the_label_split(inputs):
    write(
        inputs / "calls.tsv",
        ["cohort", "genus", "role", "split", "n_loci", "median_score", "threshold", "flagged",
         "model"],
        [("hmp:stool", "G1", "target", "train", 3, 0.2, 0.5, "false", "gb"),
         ("hmp:stool", "G2", "target", "train", 3, 0.3, 0.5, "false", "gb"),
         ("hmp:stool", "G3", "target", "train", 3, 0.8, 0.5, "true", "gb"),
         ("salter:KitA", "K1", "kit", "salter_kit", 3, 0.9, 0.5, "true", "gb")],
    )  # fmt: skip
    write(
        inputs / "gihawi.tsv",
        ["genus", "cancer", "poore_reads", "reanalysis_reads", "label"],
        [("G1", "A", 1, 1, "concordant"), ("G2", "A", 1, 1, "deflated"),
         ("G3", "A", 1, 1, "inflated"), ("G3", "B", 1, 1, "concordant"),
         ("K1", "A", 1, 1, "inflated"), ("Absent", "A", 1, 1, "inflated")],
    )  # fmt: skip
    main(["classify", "transfer", "--genus-calls", str(inputs / "calls.tsv"),
          "--gihawi", str(inputs / "gihawi.tsv"),
          "--out", str(inputs / "transfer.tsv")])  # fmt: skip
    rows = read(inputs / "transfer.tsv")
    assert [r["genus"] for r in rows if r["row_type"] == "genus"] == ["G1", "G2", "G3", "G3"]
    summary = rows[-1]
    assert summary["n_inflated"] == "1" and summary["n_other"] == "2"
    assert float(summary["median_inflated"]) == 0.8 and float(summary["median_other"]) == 0.25


def test_malformed_inputs_exit_cleanly(inputs):
    write(inputs / "bad.tsv", ["sample", "source", "site", "center", "kit", "dilution"], [])
    with pytest.raises(SystemExit):
        main(["classify", "features", "--locus-table", str(inputs / "locus.tsv"),
              "--sample-table", str(inputs / "sample.tsv"),
              "--stutter-profile", str(inputs / "stutter.tsv"),
              "--panel", str(inputs / "panel.tsv"), "--samples", str(inputs / "bad.tsv"),
              "--labels", str(inputs / "labels.tsv"), "--out", str(inputs / "x.tsv")])  # fmt: skip


def test_defaults_are_the_preregistered_values():
    assert params.SEED == 1 and params.MIN_ROWS_PER_CLASS == 50 and params.DECONTAM_THRESHOLD == 0.1
