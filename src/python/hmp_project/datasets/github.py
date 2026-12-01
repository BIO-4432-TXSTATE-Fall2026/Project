from __future__ import annotations

import re
from collections.abc import Iterable

from hmp_project.datasets.base import Dataset
from hmp_project.providers import HTTPProvider, Provider, RemoteObject

BASE_URL = "https://raw.githubusercontent.com/"
PREFIX = re.compile(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+/[0-9a-f]{40}/?")
WILDCARDS = "*?["


class GitHubDataset(Dataset):
    """Named files of a public GitHub repository, pinned to one commit.

    The prefix is ``<owner>/<repo>/<commit sha>`` with the full 40-character SHA, never a
    branch, so the files cannot change under a lock. Each ``include`` is the exact path of a
    file in the repository; wildcards are refused because raw.githubusercontent.com has no
    directory listing. Local paths mirror the repository paths. Locks record the ETag
    GitHub sends; it carries no modification time, so that is recorded as the Unix epoch.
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
        if accessions:
            raise ValueError("GitHubDataset selects by prefix, not by accession")
        self.resolve_region(region)
        if not PREFIX.fullmatch(prefix):
            raise ValueError(
                f"{prefix!r} is not <owner>/<repo>/<40-character commit sha>; "
                "a branch or tag can move, so only a full commit sha is accepted"
            )
        paths = tuple(include)
        if any(c in path for path in paths for c in WILDCARDS):
            raise ValueError("include must name exact file paths; GitHub has no directory listing")
        super().__init__(
            provider or HTTPProvider(BASE_URL),
            [prefix],
            include=paths,
            exclude=exclude,
        )

    @classmethod
    def resolve_region(cls, region: str | None = None) -> None:
        if region is not None:
            raise ValueError("GitHub is not hosted by region")

    def select(self) -> list[RemoteObject]:
        root = self.prefixes[0]
        return sorted(
            (
                self.provider.stat(f"{root}{path}")
                for path in dict.fromkeys(self.include)
                if self.matches(f"{root}{path}")
            ),
            key=lambda obj: obj.key,
        )
