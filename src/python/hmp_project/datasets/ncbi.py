from __future__ import annotations

import hashlib
import re
import tempfile
from collections.abc import Iterable
from pathlib import Path

from hmp_project.datasets.base import Dataset
from hmp_project.providers import HTTPProvider, Provider, RemoteObject

ASSEMBLY_ACCESSION = re.compile(r"(GC[FA])_([0-9]{3})([0-9]{3})([0-9]{3})\.[0-9]+")
BASE_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/"
CHECKSUMS = "md5checksums.txt"


def _directory(accession: str) -> str:
    """The key prefix NCBI files an assembly's directory under, e.g.
    ``all/GCF/000/009/505/`` for ``GCF_000009505.1``.
    """
    match = ASSEMBLY_ACCESSION.fullmatch(accession)
    if match is None:
        raise ValueError(
            f"{accession!r} is not an assembly accession (GCF_ or GCA_, nine digits, and a "
            "version, e.g. GCF_000009505.1)"
        )
    return "all/" + "/".join(match.groups()) + "/"


def _md5(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()


class NCBIDataset(Dataset):
    """Genome assemblies from NCBI's public FTP mirror, fetched over HTTPS.

    Selected by assembly accession (``GCF_...`` or ``GCA_...``, with the version): each
    becomes one file, ``<accession>/<accession>.fna.gz``, the assembly's
    ``*_genomic.fna.gz``, kept compressed as NCBI serves it. The sequences are NCBI's own,
    unmasked, with headers such as ``>NZ_CP000001.1 Genus species strain X chromosome,
    complete genome``. Locks record the MD5 NCBI publishes in the assembly's
    ``md5checksums.txt`` as the ETag, and a download that does not match it fails. No
    account or API key is needed. See https://ftp.ncbi.nlm.nih.gov/genomes/all/.
    """

    def __init__(
        self,
        prefix: str = "",
        *,
        accessions: Iterable[str] = (),
        region: str | None = None,
        include: Iterable[str] = ("*",),
        exclude: Iterable[str] = (),
        provider: Provider | None = None,
    ) -> None:
        if prefix:
            raise ValueError("NCBIDataset selects by accession, not by prefix")
        self.region = self.resolve_region(region)
        self.accessions = tuple(accessions)
        if not self.accessions:
            raise ValueError("NCBIDataset needs at least one accession")
        super().__init__(
            provider or HTTPProvider(BASE_URL),
            [self.accession_prefix(accession) for accession in self.accessions],
            include=include,
            exclude=exclude,
            root_prefix="",
        )
        self._remote: dict[str, RemoteObject] = {}

    @classmethod
    def resolve_region(cls, region: str | None = None) -> None:
        if region is not None:
            raise ValueError("NCBI is not hosted by region")

    @classmethod
    def accession_prefix(cls, accession: str) -> str:
        _directory(accession)
        return f"{accession}/"

    def select(self) -> list[RemoteObject]:
        self._remote.clear()
        selected = []
        for accession in dict.fromkeys(self.accessions):
            key = f"{accession}/{accession}.fna.gz"
            if not self.matches(key):
                continue
            remote, md5 = self._locate(accession)
            self._remote[key] = remote
            selected.append(RemoteObject(key, remote.size, md5, remote.last_modified))
        return sorted(selected, key=lambda obj: obj.key)

    def download(self, obj: RemoteObject, dest: Path) -> None:
        self.provider.download(self._remote[obj.key], dest)
        actual = _md5(dest)
        if actual != obj.etag:
            dest.unlink()
            raise OSError(f"{obj.key}: MD5 {actual} does not match NCBI's {obj.etag}")

    def _locate(self, accession: str) -> tuple[RemoteObject, str]:
        """The assembly's genomic FASTA at NCBI and its published MD5."""
        directory = _directory(accession)
        found = {obj.key: obj for obj in self.provider.list_objects(f"{directory}{accession}_")}
        for genome in found.values():
            parent, _, name = genome.key.rpartition("/")
            # The directory is <accession>_<assembly name>; its other FASTA files, such as
            # *_cds_from_genomic.fna.gz, do not carry exactly that name.
            if name == f"{parent.rpartition('/')[2]}_genomic.fna.gz":
                break
        else:
            raise ValueError(
                f"{accession} has no genomic FASTA under {self.provider.uri(directory)}; "
                "it may be suppressed, replaced by a newer version, or misspelled"
            )
        checksums = found.get(f"{parent}/{CHECKSUMS}")
        if checksums is None:
            raise ValueError(f"{accession}: {CHECKSUMS} is missing beside {name}")
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / CHECKSUMS
            self.provider.download(checksums, path)
            lines = path.read_text().splitlines()
        for line in lines:
            md5, _, listed = line.partition("  ")
            if listed.removeprefix("./") == name:
                return genome, md5
        raise ValueError(f"{accession}: {CHECKSUMS} does not list {name}")
