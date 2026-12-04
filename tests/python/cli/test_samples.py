import json

import pytest

from hmp_project.cli import main
from hmp_project.cli.samples import COLUMNS


def write(path, header, rows):
    path.write_text("\n".join(["\t".join(header), *("\t".join(map(str, r)) for r in rows)]) + "\n")


def test_samples_command(tmp_path):
    for site, keys in {
        "tongue-dorsum-discovery": ["SRS1", "SRS2"],
        "stool-confirmation": ["SRS3"],
    }.items():
        lock = {
            "spec": f"hmp/{site}.json",
            "files": [{"key": f"HHS/HMASM/WGS/x/{k}.tar.bz2"} for k in keys],
        }
        (tmp_path / f"{site}.lock.json").write_text(json.dumps(lock))
    (tmp_path / "salter.lock.json").write_text(
        json.dumps(
            {
                "spec": "contaminants/salter-reads.json",
                "files": [{"key": "sra/ERR1/ERR1"}, {"key": "sra/ERR2/ERR2"}],
            }
        )
    )
    cols = ["run", "sample", "study", "center", "platform", "assay_type", "kit", "dilution"]
    write(
        tmp_path / "hmp-runs.tsv",
        cols,
        [
            ["R1", "SRS1", "SRP002163", "BI", "ILLUMINA", "WGS", "", ""],
            ["R2", "SRS1", "SRP002163", "BI", "ILLUMINA", "WGS", "", ""],
            ["R3", "SRS1", "SRP002163", "WUGSC", "ILLUMINA", "WGS", "", ""],
            ["R4", "SRS2", "SRP002163", "WUGSC", "LS454", "WGS", "", ""],
            ["R5", "SRS3", "SRP002163", "WUGSC", "ILLUMINA", "WGS", "", ""],
            ["R6", "SRS3", "SRP002163", "BI", "ILLUMINA", "WGS", "", ""],
        ],
    )
    write(
        tmp_path / "salter-runs.tsv",
        cols,
        [
            ["ERR1", "ERS1", "ERP", "UBP", "ILLUMINA", "WGS", "QIAGEN", "3"],
            ["ERR2", "ERS2", "ERP", "UBP", "ILLUMINA", "WGS", "", ""],
        ],
    )
    (tmp_path / "clones.lock.json").write_text(
        json.dumps(
            {
                "spec": "reference/isolate-clones.json",
                "files": [{"key": "sra/DRR1/DRR1"}, {"key": "sra/SRR2/SRR2"}],
            }
        )
    )
    write(
        tmp_path / "clone-runs.tsv",
        [*cols, "clone"],
        [
            ["DRR1", "DRS1", "DRP", "NCGM", "ILLUMINA", "WGS", "", "", "Spyogenes-SF370"],
            ["SRR2", "SRS2", "SRP", "Broad", "ILLUMINA", "WGS", "", "", "Spneumoniae-TIGR4"],
        ],
    )
    write(
        tmp_path / "subjects.tsv",
        ["sample_id", "subject_id"],
        [["SRS1", "P1"], ["SRS3", "P1"]],
    )
    out = tmp_path / "samples.tsv"
    main(
        [
            "samples",
            "--subjects",
            str(tmp_path / "subjects.tsv"),
            "--hmp-lock",
            str(tmp_path / "tongue-dorsum-discovery.lock.json"),
            str(tmp_path / "stool-confirmation.lock.json"),
            "--hmp-runs",
            str(tmp_path / "hmp-runs.tsv"),
            "--salter-lock",
            str(tmp_path / "salter.lock.json"),
            "--salter-runs",
            str(tmp_path / "salter-runs.tsv"),
            "--clone-lock",
            str(tmp_path / "clones.lock.json"),
            "--clone-runs",
            str(tmp_path / "clone-runs.tsv"),
            "--out",
            str(out),
        ]
    )
    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert rows[0] == list(COLUMNS)
    assert rows[1:] == [
        ["SRS1", "hmp", "tongue-dorsum", "BI", "", "", "P1"],
        ["SRS2", "hmp", "tongue-dorsum", "", "", "", "SRS2"],
        ["SRS3", "hmp", "stool", "BI", "", "", "P1"],
        ["ERR1", "salter", "", "UBP", "QIAGEN", "3", ""],
        ["ERR2", "salter", "", "UBP", "", "", ""],
        ["DRR1", "clone", "Spyogenes-SF370", "NCGM", "", "", ""],
        ["SRR2", "clone", "Spneumoniae-TIGR4", "Broad", "", "", ""],
    ]


def test_samples_command_needs_the_clone_lock_and_runs_together(tmp_path):
    with pytest.raises(SystemExit, match="go together"):
        main(["samples", "--clone-lock", str(tmp_path / "x.lock.json")])
