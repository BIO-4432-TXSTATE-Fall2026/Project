from __future__ import annotations

import json

import pytest

from hmp_project.cli import main
from hmp_project.cli.taxa import fasta_organism, genus_and_species, read_taxa
from hmp_project.manifest import Spec
from hmp_project.manifest.sync import sync


@pytest.mark.parametrize(
    ("organism", "genus", "species"),
    [
        ("Streptococcus mitis ATCC 6249", "Streptococcus", "Streptococcus mitis"),
        ("Streptococcus sp. oral taxon 058", "Streptococcus", "Streptococcus sp. oral taxon 058"),
        ("[Eubacterium] rectale DSM 17629", "Eubacterium", "Eubacterium rectale"),
        ("Candidatus Waddlia chondrophila WSU 86-1044", "Waddlia", "Waddlia chondrophila"),
        ("Bradyrhizobium cosmicum, complete sequence", "Bradyrhizobium", "Bradyrhizobium cosmicum"),
        ("Prevotella", "Prevotella", "Prevotella"),
        ("Veillonella sp. 3_1_44", "Veillonella", "Veillonella sp. 3_1_44"),
    ],
)
def test_genus_and_species(organism, genus, species):
    assert genus_and_species(organism) == (genus, species)


def test_the_organism_is_the_bracketed_name_or_the_description(tmp_path):
    hmp = tmp_path / "hmp.fsa"
    hmp.write_text(
        ">AJTA01000002 Streptococcus infantis ctg1, shotgun. [Streptococcus infantis X]\nACGT\n"
    )
    kit = tmp_path / "kit.fna"
    kit.write_text(">kraken:taxid|375|NC_1.1 Bradyrhizobium japonicum USDA 6 chromosome\nACGT\n")
    assert fasta_organism(hmp) == "Streptococcus infantis X"
    assert fasta_organism(kit) == "Bradyrhizobium japonicum USDA 6 chromosome"


@pytest.fixture
def synced(tmp_path, make_provider):
    """Sync the HMP listing, an HMP spec and a slacken spec named ``kit``."""
    listing = [
        {"id": "111", "organism": "Prevotella melaninogenica ATCC 25845"},
        {"id": "222", "organism": "Streptococcus sp. 2_1_36FAA"},
    ]
    provider = make_provider(
        {
            "reference_genomes/list.json": json.dumps(listing).encode(),
            "reference_genomes/111/111.AAAA01000001.nuc.fsa": b">c1 Whatever\nACGT\n",
            "reference_genomes/222/222.BBBB01000001.nuc.fsa": b">c2\nACGT\n",
            # Not in the listing: named by its header.
            "reference_genomes/333/333.CCCC01000001.nuc.fsa": (
                b">c3 x [Veillonella parvula Y]\nACGT\n"
            ),
        }
    )
    kit_provider = make_provider(
        {
            "kit/GCF_1.1.fna": (
                b">kraken:taxid|1|NC_1.1 Methylobacterium extorquens AM1 chromosome\nAC\n"
            )
        }
    )
    manifests = tmp_path / "manifests"
    manifests.mkdir()
    specs = {}
    for name, fields, prov in [
        (
            "hmp-list",
            {"dataset": "hmp", "prefix": "reference_genomes", "include": ["list.json"]},
            provider,
        ),
        (
            "hmp-target",
            {"dataset": "hmp", "prefix": "reference_genomes", "include": ["*/*.nuc.fsa"]},
            provider,
        ),
        ("kit", {"dataset": "hmp", "prefix": "kit"}, kit_provider),
    ]:
        path = manifests / f"{name}.json"
        path.write_text(json.dumps(fields))
        sync(Spec.load(path), tmp_path / "data", provider=prov)
        specs[name] = path
    return tmp_path, specs, provider, kit_provider


def test_taxa_names_every_genome_and_gives_it_its_role(synced, monkeypatch):
    tmp, specs, provider, kit_provider = synced
    # `kit` is a hmp-dataset stand-in here; make it a slacken spec for the role rule.
    kit = json.loads(specs["kit"].read_text())
    kit["dataset"] = "slacken"
    specs["kit"].write_text(json.dumps(kit))
    from hmp_project.manifest import dataset as manifest_dataset

    real = manifest_dataset.open_dataset
    monkeypatch.setattr("hmp_project.cli.taxa.open_dataset", real)
    monkeypatch.setattr(
        "hmp_project.cli.genomes.open_dataset",
        lambda spec, prov=None: real(spec, provider if spec.dataset == "hmp" else kit_provider),
    )
    out = tmp / "genome-taxa.tsv"
    main(
        [
            "taxa",
            str(specs["hmp-target"]),
            str(specs["kit"]),
            f"--hmp-list={specs['hmp-list']}",
            f"--data-dir={tmp / 'data'}",
            f"--out={out}",
        ]
    )

    rows = read_taxa(out)
    assert list(rows) == ["111", "222", "333", "GCF_1.1"]
    assert rows["111"]["species"] == "Prevotella melaninogenica"
    assert rows["222"]["species"] == "Streptococcus sp. 2_1_36FAA"
    assert (rows["333"]["genus"], rows["333"]["role"]) == ("Veillonella", "target")
    assert (rows["GCF_1.1"]["genus"], rows["GCF_1.1"]["role"]) == ("Methylobacterium", "kit")


def test_an_ncbi_genome_is_named_by_its_header_and_its_spec_gives_the_role(tmp_path):
    import gzip

    from hmp_project.cli.taxa import spec_role

    genome = tmp_path / "GCF_1.1.fna.gz"
    with gzip.open(genome, "wt") as f:
        f.write(">NZ_CP000001.1 Burkholderia cenocepacia J2315 chromosome 1, complete genome\nAC\n")
    spec = tmp_path / "manifests" / "kit.json"
    spec.parent.mkdir()
    spec.write_text(json.dumps({"dataset": "ncbi", "accessions": ["GCF_000009505.1"]}))

    organism = fasta_organism(genome)

    assert genus_and_species(organism) == ("Burkholderia", "Burkholderia cenocepacia")
    assert spec_role(Spec.load(spec)) == "kit"


def test_the_heldout_kit_spec_has_the_kit_role():
    from hmp_project.cli.taxa import SLACKEN_ROLES

    assert SLACKEN_ROLES["kit-heldout"] == SLACKEN_ROLES["kit"] == "kit"


def test_the_diverse_control_spec_has_the_control_role():
    from hmp_project.cli.taxa import SLACKEN_ROLES

    assert SLACKEN_ROLES["control-diverse"] == "control"
