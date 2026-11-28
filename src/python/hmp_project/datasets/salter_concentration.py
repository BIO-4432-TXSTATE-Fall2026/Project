"""Input cells per run of the Salter et al. (2014) shotgun dilution series."""

from __future__ import annotations

import re
from collections.abc import Iterator
from pathlib import Path

from hmp_project.datasets.base import FileProfile
from hmp_project.datasets.docx_tables import read_tables
from hmp_project.datasets.sra_metadata import SALTER_ALIAS

#: The additional file holding Tables S1a and S1b.
SOURCE = "*_MOESM1_ESM.docx"

#: Cells in the undiluted *S. bongori* extraction, "approximately 10^8 cells" in the
#: paper's words. Each ten-fold dilution takes one power of ten off it.
UNDILUTED_CELLS_EXPONENT = 8

COLUMNS = ("run", "sample", "alias", "kit", "dilution_step", "dilution_number", "input_cells")

LEADING_INTEGER = re.compile(r"[0-9]+")


def rows(path: Path) -> Iterator[dict[str, str]]:
    """The shotgun runs of Table S1b with the cells each started from.

    The article reports no DNA concentration for these runs; its only quantity is the
    design, a pure culture of about 10^8 cells diluted ten-fold ``dilution_number``
    times. ``input_cells`` is that design read as a number, so it is a proxy for the
    template amount, exact only to the paper's order of magnitude. ``dilution_step`` is
    the number in the run's alias, which is one more than ``dilution_number``.

    Table S1b is the one with a ``Dilution number`` and no ``Processing Institute``
    column; S1a is the 16S amplicon series, a different experiment. Runs it does not
    list, and the water control, whose dilution is "Negative", have no cell count.
    """
    for table in read_tables(path):
        header = [cell.lower() for cell in table[0]] if table else []
        if "dilution number" in header and "processing institute" not in header:
            break
    else:
        raise ValueError(f"{path.name} has no shotgun dilution table (Table S1b)")
    column = {name: header.index(name) for name in ("sample accession", "run accession")}
    for cells in table[1:]:
        alias = cells[header.index("sample name")]
        match = SALTER_ALIAS.fullmatch(alias)
        number = LEADING_INTEGER.match(cells[header.index("dilution number")])
        yield {
            "run": cells[column["run accession"]],
            "sample": cells[column["sample accession"]],
            "alias": alias,
            "kit": match["kit"] if match else "",
            "dilution_step": match["dilution"] if match else "",
            "dilution_number": number[0] if number else "",
            "input_cells": str(10 ** (UNDILUTED_CELLS_EXPONENT - int(number[0]))) if number else "",
        }


PROFILE = FileProfile(COLUMNS, SOURCE, rows, "salter-concentration")
