from __future__ import annotations

import io
import json
import zipfile
from xml.sax.saxutils import escape

import pytest

from hmp_project.datasets.gihawi import label
from hmp_project.manifest import Spec
from hmp_project.manifest.extract import extract
from hmp_project.manifest.sync import sync

NBSP = chr(0xA0)
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"


def docx(*tables: list[list[str]]) -> bytes:
    """A minimal ``.docx`` holding ``tables``, each a list of rows of cell text."""

    def row(cells):
        return (
            "<w:tr>"
            + "".join(f"<w:tc><w:p><w:r><w:t>{escape(c)}</w:t></w:r></w:p></w:tc>" for c in cells)
            + "</w:tr>"
        )

    body = "".join("<w:tbl>" + "".join(row(r) for r in t) + "</w:tbl>" for t in tables)
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr(
            "word/document.xml", f'<w:document xmlns:w="{W}"><w:body>{body}</w:body></w:document>'
        )
    return buffer.getvalue()


def synced(tmp_path, make_provider, name, prefix, files):
    provider = make_provider({f"{prefix}/{file}": data for file, data in files.items()})
    path = tmp_path / "manifests" / f"{name}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"dataset": "pmc", "prefix": prefix, "include": ["*"]}))
    spec = Spec.load(path)
    sync(spec, tmp_path / "data", provider=provider)
    return spec, provider


def read_tsv(path):
    header, *lines = path.read_text().splitlines()
    return [dict(zip(header.split("\t"), line.split("\t"), strict=True)) for line in lines]


SALTER_S1A = [
    [
        "Sample accession",
        "Run accession",
        "Sample name",
        "Dilution number",
        "Processing Institute ",
        "PCR cycles",
        "Post-processing read count",
        "Number of genus-level phylotypes",
    ],
    ["ERS1", "ERR1", "ICL_1", "0", "ICL", "40", "9", "3"],
]
SALTER_S1B = [
    ["Sample accession", "Run accession", "Sample Name", "Dilution number", "Read count"],
    ["ERS534915", "ERR588920", "CAMBIO_1", "0 (original culture)", "224694"],
    ["ERS534918", "ERR588923", "CAMBIO_4", "3", "79"],
    ["ERS534930", "ERR588935", "MP_BIO_6", "5", "7212"],
    ["ERS534949", "ERR588954", "Water", "Negative", "310"],
]


def test_salter_concentration_derives_input_cells_from_the_dilution_design(tmp_path, make_provider):
    spec, provider = synced(
        tmp_path,
        make_provider,
        "contaminants/salter",
        "PMC1.1",
        {"x_MOESM1_ESM.docx": docx(SALTER_S1A, SALTER_S1B), "PMC1.1.txt": b"text"},
    )

    result = extract(
        spec, tmp_path / "data", accessions=set(), profile="salter-concentration", provider=provider
    )

    assert result.output == tmp_path / "data/derived/salter-concentration.tsv"
    rows = read_tsv(result.output)
    assert [
        (r["run"], r["kit"], r["dilution_step"], r["dilution_number"], r["input_cells"])
        for r in rows
    ] == [
        ("ERR588920", "CAMBIO", "1", "0", "100000000"),
        ("ERR588923", "CAMBIO", "4", "3", "100000"),
        ("ERR588935", "MP_BIO", "6", "5", "1000"),
        # No dilution, so no cell count and no kit: the water control stays a row.
        ("ERR588954", "", "", "", ""),
    ]


def test_salter_concentration_needs_the_shotgun_table(tmp_path, make_provider):
    spec, provider = synced(
        tmp_path,
        make_provider,
        "contaminants/salter",
        "PMC1.1",
        {"x_MOESM1_ESM.docx": docx(SALTER_S1A)},
    )

    with pytest.raises(ValueError, match="no shotgun dilution table"):
        extract(
            spec,
            tmp_path / "data",
            accessions=set(),
            profile="salter-concentration",
            provider=provider,
        )


def caption(n, text):
    return [f"Table S{n}. {text}"]


GIHAWI = docx(
    [
        caption(1, "Top 20 genera for TCGA-BLCA as computed in the Poore et al. study."),
        ["Genus", "Average read count per sample, Poore et al.", "Average, this study"],
        ["Streptococcus", "560212", "36"],
        ["Klebsiella", "21069", "1,8"],
        ["Veillonella", "726", "385"],
    ],
    # Columns swapped, a non-breaking space in the header, a rounded repeat of Klebsiella.
    [
        caption(2, "Top 20 genera for TCGA-BLCA as measured in this study."),
        [NBSP + "Genus", "Average read count, this study", "Poore et al." + NBSP],
        ["Veillonella", "385", "726"],
        ["Klebsiella", "2", "21069"],
        ["Cutibacterium", "24", "0"],
    ],
    [
        caption(5, "Top 20 genera for TCGA-HNSC."),
        ["Genus", "Average read count, Poore et al.", "Average read count, this study"],
        ["Streptococcus", "1335308", "2041"],
    ],
    [["A table that is not one of S1-S7"], ["a", "b"]],
)


def test_gihawi_reads_every_genus_once_per_cancer_with_a_label(tmp_path, make_provider):
    spec, provider = synced(
        tmp_path,
        make_provider,
        "contaminants/gihawi",
        "PMC2.1",
        {"m-s0003.docx": GIHAWI, "m-s0004.xlsx": b"not read"},
    )

    result = extract(spec, tmp_path / "data", accessions=set(), profile="gihawi", provider=provider)

    assert result.output == tmp_path / "data/derived/gihawi-labels.tsv"
    assert [tuple(r.values()) for r in read_tsv(result.output)] == [
        ("Cutibacterium", "BLCA", "0", "24", "deflated"),
        ("Klebsiella", "BLCA", "21069", "1.8", "inflated"),  # the decimal comma is a point
        ("Streptococcus", "BLCA", "560212", "36", "inflated"),
        ("Streptococcus", "HNSC", "1335308", "2041", "inflated"),
        ("Veillonella", "BLCA", "726", "385", "concordant"),
    ]


def test_gihawi_rejects_tables_that_disagree(tmp_path, make_provider):
    bad = docx(
        [caption(1, "TCGA-BLCA"), ["Genus", "Poore et al.", "this study"], ["Vibrio", "100", "1"]],
        [caption(2, "TCGA-BLCA"), ["Genus", "this study", "Poore et al."], ["Vibrio", "50", "100"]],
    )
    spec, provider = synced(
        tmp_path, make_provider, "contaminants/gihawi", "PMC2.1", {"m-s0003.docx": bad}
    )

    with pytest.raises(ValueError, match="Vibrio in BLCA has conflicting counts"):
        extract(spec, tmp_path / "data", accessions=set(), profile="gihawi", provider=provider)


def test_a_missing_source_file_is_an_error_not_an_empty_table(tmp_path, make_provider):
    spec, provider = synced(
        tmp_path, make_provider, "contaminants/gihawi", "PMC2.1", {"other.txt": b"x"}
    )

    with pytest.raises(ValueError, match="no synced file matches"):
        extract(spec, tmp_path / "data", accessions=set(), profile="gihawi", provider=provider)


@pytest.mark.parametrize(
    ("poore", "reanalysis", "expected"),
    [
        (100, 10, "inflated"),
        (99, 10, "concordant"),
        (10, 100, "deflated"),
        (0.2, 0, "concordant"),  # under one read per sample in both
        (3, 0, "inflated"),
        (0, 0, "concordant"),
    ],
)
def test_label_thresholds(poore, reanalysis, expected):
    assert label(poore, reanalysis) == expected
