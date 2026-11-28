"""Genus-level read counts of Gihawi et al. (2023), Tables S1-S7."""

from __future__ import annotations

import re
from collections.abc import Iterator
from pathlib import Path

from hmp_project.datasets.base import FileProfile
from hmp_project.datasets.docx_tables import read_tables

#: The supplementary document holding Tables S1-S7.
SOURCE = "*-s0003.docx"

COLUMNS = ("genus", "cancer", "poore_reads", "reanalysis_reads", "label")

CANCER = re.compile(r"\b(BLCA|HNSC|BRCA)\b")

#: A genus is called ``inflated`` or ``deflated`` when one count is at least this many
#: times the other. A tenfold gap is far outside the noise between two read-count
#: averages, and anything closer is left ``concordant``.
FOLD = 10

#: Two tables may round the same average differently, e.g. 34.5 and 35.
ROUNDING = 0.5

#: Averages below this in both analyses are a fraction of one read per sample, too small
#: to call either way.
FLOOR = 1.0


def label(poore: float, reanalysis: float) -> str:
    """``inflated`` if the Poore et al. count is at least :data:`FOLD` times the
    re-analysis count, ``deflated`` for the reverse, else ``concordant``. A genus with
    reads in only one of the two is therefore inflated or deflated at any fold, unless
    both averages are under :data:`FLOOR`, which is ``concordant``.
    """
    if max(poore, reanalysis) < FLOOR:
        return "concordant"
    if poore > 0 and poore >= FOLD * reanalysis:
        return "inflated"
    if reanalysis > 0 and reanalysis >= FOLD * poore:
        return "deflated"
    return "concordant"


def rows(path: Path) -> Iterator[dict[str, str]]:
    """One row per genus and cancer type across Tables S1-S7, with both read counts.

    Each table is the top 20 genera of one cancer type by some ranking (Poore et al.
    abundance, re-analysis abundance, classifier weight), and lists the average read
    count per sample from both analyses side by side. The cancer type is named in the
    table's caption, and the column order differs between tables, so columns are found by
    their headers. A genus in several tables of one cancer type is one row, with the counts
    of the first table that lists it; they must agree to within rounding.
    """
    seen: dict[tuple[str, str], tuple[str, str]] = {}
    for table in read_tables(path):
        caption = table[0][0] if table and len(table[0]) == 1 else ""
        if not re.match(r"Table S[1-7]\.", caption):
            continue
        cancer = CANCER.search(caption)
        if cancer is None:
            raise ValueError(f"no cancer type in the caption: {caption[:60]!r}")
        header = [cell.lower() for cell in table[1]]
        poore = next(i for i, cell in enumerate(header) if "poore" in cell)
        reanalysis = next(i for i, cell in enumerate(header) if "this study" in cell)
        for cells in table[2:]:
            genus = cells[0]
            # The source writes one count with a decimal comma ("1,8"), and none uses a
            # thousands separator, so a comma is always a decimal point.
            counts = (cells[poore].replace(",", "."), cells[reanalysis].replace(",", "."))
            first = seen.setdefault((genus, cancer[0]), counts)
            if any(abs(float(a) - float(b)) > ROUNDING for a, b in zip(first, counts, strict=True)):
                raise ValueError(f"{genus} in {cancer[0]} has conflicting counts across tables")
    for (genus, cancer), (poore_reads, reanalysis_reads) in seen.items():
        yield {
            "genus": genus,
            "cancer": cancer,
            "poore_reads": poore_reads,
            "reanalysis_reads": reanalysis_reads,
            "label": label(float(poore_reads), float(reanalysis_reads)),
        }


PROFILE = FileProfile(COLUMNS, SOURCE, rows, "gihawi-labels")
