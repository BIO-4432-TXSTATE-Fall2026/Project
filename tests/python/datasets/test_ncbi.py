from __future__ import annotations

import gzip
import hashlib
import json
from datetime import UTC, datetime

import pytest

from hmp_project.datasets import NCBIDataset
from hmp_project.manifest import Spec, open_dataset
from hmp_project.manifest.sync import sync

GENOMES = {
    "GCF_000009505.1": ("ASM950v1", gzip.compress(b">NZ_A1.1 Genus one chromosome\nACGT\n")),
    "GCA_000000002.3": ("ASM2v3", gzip.compress(b">CP2.3 Genus two chromosome\nGGCC\n")),
}


def _assembly(accession: str, name: str, genomic: bytes) -> dict[str, bytes]:
    a, b, c = accession[4:7], accession[7:10], accession[10:13]
    directory = f"all/{accession[:3]}/{a}/{b}/{c}/{accession}_{name}/"
    stem = f"{directory}{accession}_{name}"
    md5 = hashlib.md5(genomic).hexdigest()
    return {
        f"{stem}_genomic.fna.gz": genomic,
        f"{stem}_cds_from_genomic.fna.gz": b"cds",
        f"{stem}_genomic.gff.gz": b"gff",
        f"{directory}md5checksums.txt": (
            f"{md5}  ./{accession}_{name}_genomic.fna.gz\n"
            f"0000  ./{accession}_{name}_genomic.gff.gz\n"
        ).encode(),
    }


@pytest.fixture
def ncbi(make_provider):
    objects: dict[str, bytes] = {}
    for accession, (name, genomic) in GENOMES.items():
        objects |= _assembly(accession, name, genomic)
    # A different version whose accession starts the same way must not be picked up.
    objects |= _assembly("GCF_000009505.10", "ASM950v10", b"other version")
    return make_provider(objects)


def test_each_accession_is_one_gzipped_fasta_locked_by_ncbis_md5(ncbi):
    dataset = NCBIDataset(accessions=list(GENOMES), provider=ncbi)

    selected = dataset.select()

    assert [obj.key for obj in selected] == [
        "GCA_000000002.3/GCA_000000002.3.fna.gz",
        "GCF_000009505.1/GCF_000009505.1.fna.gz",
    ]
    for obj, accession in zip(selected, ["GCA_000000002.3", "GCF_000009505.1"], strict=True):
        genomic = GENOMES[accession][1]
        assert (obj.size, obj.etag) == (len(genomic), hashlib.md5(genomic).hexdigest())


def test_sync_downloads_the_genomes_and_the_lock_changes_when_ncbi_does(tmp_path, ncbi):
    path = tmp_path / "manifests" / "kit.json"
    path.parent.mkdir()
    path.write_text(json.dumps({"dataset": "ncbi", "accessions": list(GENOMES)}))
    spec = Spec.load(path)

    first = sync(spec, tmp_path / "data", provider=ncbi, progress=False)
    on_disk = tmp_path / "data/kit/GCF_000009505.1/GCF_000009505.1.fna.gz"
    again = sync(spec, tmp_path / "data", provider=ncbi, progress=False)

    assert on_disk.read_bytes() == GENOMES["GCF_000009505.1"][1]
    assert len(first.downloaded) == 2
    assert not (again.added or again.changed or again.downloaded)

    name, _ = GENOMES["GCF_000009505.1"]
    revised = gzip.compress(b">NZ_A1.1 Genus one chromosome\nACGA\n")
    for key, data in _assembly("GCF_000009505.1", name, revised).items():
        ncbi.put(key, data, datetime(2026, 1, 1, tzinfo=UTC))

    changed = sync(spec, tmp_path / "data", provider=ncbi, progress=False)

    assert changed.changed == ["GCF_000009505.1/GCF_000009505.1.fna.gz"]
    assert on_disk.read_bytes() == revised


def test_a_download_that_misses_ncbis_md5_is_removed_and_fails(tmp_path, ncbi):
    dataset = NCBIDataset(accessions=["GCF_000009505.1"], provider=ncbi)
    [obj] = dataset.select()
    [(key, (_, when))] = [
        (k, v) for k, v in ncbi.objects.items() if k.endswith("ASM950v1_genomic.fna.gz")
    ]
    ncbi.put(key, b"corrupt", when)
    dest = tmp_path / "out.fna.gz"

    with pytest.raises(OSError, match="does not match NCBI"):
        dataset.download(obj, dest)
    assert not dest.exists()


def test_an_accession_ncbi_does_not_have_is_an_error(ncbi):
    dataset = NCBIDataset(accessions=["GCF_000000003.1"], provider=ncbi)

    with pytest.raises(ValueError, match=r"GCF_000000003\.1 has no genomic FASTA"):
        dataset.select()


@pytest.mark.parametrize(
    "accession",
    [
        "GCF_000009505",
        "NC_000913.3",
        "GCF_00000950.1",
        "SRR059395",
        "gcf_000009505.1",
        "../x.1",
        "",
    ],
)
def test_accessions_must_name_an_assembly(accession):
    with pytest.raises(ValueError, match="is not an assembly accession"):
        NCBIDataset.accession_prefix(accession)


def test_ncbi_takes_accessions_and_no_prefix_or_region(ncbi):
    with pytest.raises(ValueError, match="by accession, not by prefix"):
        NCBIDataset("all/GCF", provider=ncbi)
    with pytest.raises(ValueError, match="at least one accession"):
        NCBIDataset(provider=ncbi)
    with pytest.raises(ValueError, match="not hosted by region"):
        NCBIDataset.resolve_region("east")


def test_a_spec_opens_as_an_ncbi_dataset(tmp_path, ncbi):
    path = tmp_path / "kit.json"
    path.write_text(json.dumps({"dataset": "ncbi", "accessions": ["GCF_000009505.1"]}))

    dataset = open_dataset(Spec.load(path), ncbi)

    assert isinstance(dataset, NCBIDataset)
    assert dataset.local_path("GCF_000009505.1/GCF_000009505.1.fna.gz", tmp_path) == (
        tmp_path / "GCF_000009505.1/GCF_000009505.1.fna.gz"
    )
