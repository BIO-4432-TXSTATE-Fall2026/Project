import json

import numpy as np

from hmp_project.cli import main
from hmp_project.cli.split import split_samples


def write_lock(path, ids):
    lock = {
        "spec": "hmp/stool.json",
        "files": [{"key": f"HHS/HMASM/WGS/stool/{i}.tar.bz2"} for i in ids],
    }
    path.write_text(json.dumps(lock))


def test_split_follows_the_registered_rule():
    ids = [f"SRS{n:03d}" for n in range(20)]
    discovery, confirmation = split_samples(list(reversed(ids)))
    expected = np.random.default_rng(1).choice(ids, size=6, replace=False).tolist()
    assert discovery == sorted(expected)
    assert sorted(discovery + confirmation) == ids
    assert not set(discovery) & set(confirmation)


def test_split_command(tmp_path, capsys):
    lock = tmp_path / "stool.lock.json"
    write_lock(lock, [f"SRS{n:03d}" for n in range(10)])
    main(["split", str(lock), "--part", "discovery"])
    first = capsys.readouterr().out.split()
    main(["split", str(lock), "--part", "discovery"])
    assert capsys.readouterr().out.split() == first
    assert len(first) == 3
    main(["split", str(lock)])
    rows = [line.split("\t") for line in capsys.readouterr().out.splitlines()]
    assert len(rows) == 10
    assert [r[0] for r in rows if r[1] == "discovery"] == first
