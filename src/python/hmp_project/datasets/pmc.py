from __future__ import annotations

from collections.abc import Container, Iterator
from pathlib import Path
from typing import ClassVar

from hmp_project.datasets import gihawi, salter_concentration
from hmp_project.datasets.base import FileProfile, Profile, S3Dataset


class PMCDataset(S3Dataset):
    """PubMed Central open-access articles, one ``<PMCID>.<version>/`` prefix each.

    Each prefix holds the article as XML, text, and PDF beside its supplementary files
    under the publisher's names, e.g. ``PMC10653788.1/mbio.01607-23-s0004.xlsx``. Only
    the open-access subset is here. See https://registry.opendata.aws/ncbi-pmc/.
    """

    BUCKETS: ClassVar[dict[str, str]] = {"us-east-1": "pmc-oa-opendata"}
    EXTRACT_PROFILES: ClassVar[dict[str, Profile | FileProfile]] = {
        "salter-concentration": salter_concentration.PROFILE,
        "gihawi": gihawi.PROFILE,
    }

    def extract(
        self,
        path: Path,
        accessions: Container[str],
        *,
        profile: Profile | FileProfile | None = None,
    ) -> Iterator[dict[str, str]]:
        """Yield the rows of the table that ``profile`` reads out of the supplementary
        file at ``path``. Articles carry no accessions to select by, so ``accessions`` is
        unused, and a profile is required.
        """
        if not isinstance(profile, FileProfile):
            raise ValueError("PMC files hold tables, not rows; name a profile, e.g. gihawi")
        yield from profile.read(path)
