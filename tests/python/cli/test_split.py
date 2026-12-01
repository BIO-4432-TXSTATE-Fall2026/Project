import json

import numpy as np

from hmp_project.cli import main
from hmp_project.cli.split import split_subjects


def write_lock(path, ids):
    lock = {
        "spec": "hmp/stool.json",
        "files": [{"key": f"HHS/HMASM/WGS/stool/{i}.tar.bz2"} for i in ids],
    }
    path.write_text(json.dumps(lock))


def write_table(path, mapping):
    rows = ["study_name\tsubject_id\tsample_id"]
    rows += [f"HMP_2012\t{subject}\t{sample}" for sample, subject in mapping.items()]
    path.write_text("\n".join(rows) + "\n")


def toy():
    """Stool and tongue: people P0-P9 have one sample each at both sites, Q0-Q4 have two
    stool samples, and four stool samples are absent from the subject table.
    """
    stool, tongue, mapping = [], [], {}
    for n in range(10):
        stool.append(f"SRS1{n:02d}")
        tongue.append(f"SRS2{n:02d}")
        mapping[f"SRS1{n:02d}"] = mapping[f"SRS2{n:02d}"] = f"P{n}"
    for n in range(5):
        stool += [f"SRS3{n:02d}", f"SRS4{n:02d}"]
        mapping[f"SRS3{n:02d}"] = mapping[f"SRS4{n:02d}"] = f"Q{n}"
    stool += [f"SRS9{n:02d}" for n in range(4)]
    return {"stool": sorted(stool), "tongue-dorsum": sorted(tongue)}, mapping


def test_split_follows_the_registered_rule():
    sites, mapping = toy()
    subject_of, drawn, unmapped = split_subjects(sites, mapping)
    assert unmapped == 4
    assert subject_of["SRS900"] == "SRS900"
    stratum_a = [f"Q{n}" for n in range(5)]
    stratum_b = sorted([f"P{n}" for n in range(10)] + [f"SRS9{n:02d}" for n in range(4)])
    generator = np.random.default_rng(1)
    expected = set(generator.choice(stratum_a, size=2, replace=False).tolist())
    expected |= set(generator.choice(stratum_b, size=4, replace=False).tolist())
    assert drawn == expected


def test_a_subject_is_in_one_part_at_every_site(tmp_path, capsys):
    sites, mapping = toy()
    table = tmp_path / "subjects.tsv"
    write_table(table, mapping)
    locks = []
    for site, ids in sites.items():
        lock = tmp_path / f"{site}.lock.json"
        write_lock(lock, ids)
        locks.append(str(lock))
    base = ["split", *locks, "--subjects", str(table)]
    main(base)
    out = capsys.readouterr()
    assert "4 samples absent" in out.err
    parts = {}
    for _, sample, part in (line.split("\t") for line in out.out.splitlines()):
        parts.setdefault(mapping.get(sample, sample), set()).add(part)
    assert all(len(p) == 1 for p in parts.values())
    assert sum(p == {"discovery"} for p in parts.values()) == 6

    main([*base, "--site", "stool", "--part", "discovery"])
    first = capsys.readouterr().out.split()
    main([*base, "--site", "stool", "--part", "discovery"])
    assert capsys.readouterr().out.split() == first
    main([*base, "--subject-map"])
    mapped = [line.split("\t") for line in capsys.readouterr().out.splitlines()]
    assert {s for site, s, _ in mapped if site == "stool"} == set(first)
    assert all(subject == mapping.get(sample, sample) for _, sample, subject in mapped)
