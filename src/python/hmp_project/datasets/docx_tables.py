"""The tables of a Word document, read with the standard library alone."""

from __future__ import annotations

import zipfile
from pathlib import Path
from xml.etree import ElementTree

_W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def _text(element: ElementTree.Element) -> str:
    """The text under ``element``, with non-breaking spaces made plain and the ends trimmed."""
    return "".join(t.text or "" for t in element.iter(f"{_W}t")).replace("\xa0", " ").strip()


def read_tables(path: Path) -> list[list[list[str]]]:
    """Every top-level table of the ``.docx`` at ``path``, in document order, as rows of
    cell text. A merged caption row comes back as a row with one cell.
    """
    with zipfile.ZipFile(path) as archive:
        root = ElementTree.fromstring(archive.read("word/document.xml"))
    body = root.find(f"{_W}body")
    if body is None:
        return []
    return [
        [[_text(cell) for cell in row.findall(f"{_W}tc")] for row in table.findall(f"{_W}tr")]
        for table in body.findall(f"{_W}tbl")
    ]
