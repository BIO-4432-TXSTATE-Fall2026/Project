from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from hmp_project.datasets import GitHubDataset
from hmp_project.manifest import Spec, open_dataset
from hmp_project.manifest.sync import sync
from hmp_project.providers import RemoteObject

SHA = "9af7b08c4e2cabdae4a30b58961c1f8e3e57dea7"
PREFIX = f"owner/repo/{SHA}"
TABLE = f"{PREFIX}/inst/table.tsv"


@pytest.fixture
def github(make_provider):
    """A fake that, like the HTTP provider, can stat one file by its full key."""

    class Raw(type(make_provider({}))):
        def stat(self, key: str) -> RemoteObject:
            data, when = self.objects[key]
            return RemoteObject(key, len(data), hashlib.md5(data).hexdigest(), when)

    return Raw({TABLE: b"a\tb\n", f"{PREFIX}/inst/other.tsv": b"x"})


def test_each_include_is_one_exact_file(github):
    dataset = GitHubDataset(PREFIX, include=["inst/table.tsv"], provider=github)
    assert [o.key for o in dataset.select()] == [TABLE]
    assert dataset.local_path(TABLE, Path("d")).as_posix() == "d/inst/table.tsv"


@pytest.mark.parametrize(
    "prefix", ["owner/repo", "owner/repo/master", f"owner/{SHA}", f"owner/repo/{SHA[:7]}"]
)
def test_only_a_full_commit_sha_pins(github, prefix):
    with pytest.raises(ValueError, match="commit sha"):
        GitHubDataset(prefix, provider=github)


def test_wildcards_accessions_and_regions_are_refused(github):
    with pytest.raises(ValueError, match="exact file"):
        GitHubDataset(PREFIX, include=["inst/*.tsv"], provider=github)
    with pytest.raises(ValueError, match="prefix"):
        GitHubDataset(PREFIX, accessions=["A"], provider=github)
    with pytest.raises(ValueError, match="region"):
        GitHubDataset(PREFIX, region="east", provider=github)


def test_a_spec_syncs_through_a_github_dataset(tmp_path, github):
    path = tmp_path / "subjects.json"
    path.write_text(
        json.dumps({"dataset": "github", "prefix": PREFIX, "include": ["inst/table.tsv"]})
    )
    spec = Spec.load(path)
    assert isinstance(open_dataset(spec, github), GitHubDataset)
    sync(spec, tmp_path / "data", provider=github, progress=False)
    assert next((tmp_path / "data").rglob("table.tsv")).read_bytes() == b"a\tb\n"
