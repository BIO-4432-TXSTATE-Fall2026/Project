"""``taxa``: the taxon of every genome in the panel's specs.

The panel names each locus by genome only. Entropy is inferred per genus, so this writes
one row per genome, ``genome, spec, organism, species, genus, role``, which ``panel``
joins onto the loci.

**Organism.** Where the name comes from depends on the spec's dataset:

- ``hmp`` specs: the HMP reference listing (``--hmp-list``), a map from each genome's
  directory id to its organism. A genome the listing lacks, because it was added to the
  spec after the listing was frozen, falls back to its FASTA header.
- ``slacken`` and ``ncbi`` specs: the description in the first FASTA record's header,
  which RefSeq's header carries after the accession. Slacken's accession has a
  ``kraken:taxid|<taxid>|`` prefix, which is part of the first word and so ignored. A
  trailing ``[organism]``, as HMP headers have, wins over the description.

**Genus and species.** The genus is the organism's first word, past ``Candidatus`` and
without brackets. The species is the genus and the epithet, unless the epithet is not a
species name (``sp.``, ``cf.``, a capitalised strain or a digit), when the species is the
whole organism name, so two unidentified strains are never merged into one species.

**Role.** ``target`` for every ``hmp`` spec; for a ``slacken`` or ``ncbi`` spec the role its
name maps to in :data:`SLACKEN_ROLES`: ``kit``, ``misclassified`` and ``bongori`` are their
own role, ``kit-heldout``, the spike-in genomes kept out of the panel, is ``kit``,
``control-diverse``, the premise gate's diverse control, is ``control``, and
``strains``, the extra complete genomes of the target species, is ``target``.

``panel`` collapses a locus group's members into three columns: ``genera`` (sorted,
``;``-joined), ``role`` (the group's roles, sorted and ``;``-joined, so a group of kit and
target genomes reads ``kit;target``) and ``shared`` (``true`` if the group spans more than
one genus). Taxon tests use a group only when ``role`` is a single role and ``shared`` is
``false``.

Genomes are listed as ``genomes --name-from auto`` lists them, so the names agree with the
``genome`` column of ``tr-loci.tsv``. A name two specs share is an error.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
from pathlib import Path

from hmp_project.cli.genomes import list_genomes
from hmp_project.manifest import Spec, open_dataset, read_lock

COLUMNS = ("genome", "spec", "organism", "species", "genus", "role")
#: The ``genome-taxa.tsv`` column ``species`` writes, and the one ``panel`` and the premise
#: gate group genomes by: the genome's species by 95% ANI cluster, not by name.
SPECIES_CLUSTER = "species_cluster"
TARGET_ROLE = "target"
#: Role of a ``slacken`` spec, by the spec's file name.
SLACKEN_ROLES = {
    "kit": "kit",
    "kit-heldout": "kit",
    "misclassified": "misclassified",
    "bongori": "bongori",
    "control-diverse": "control",
    "strains": TARGET_ROLE,
}
EPITHET = re.compile(r"[a-z][a-z-]+")
NOT_A_SPECIES = {"sp", "cf", "aff", "bacterium", "genomosp", "gen"}
BRACKETED_ORGANISM = re.compile(r"\[([^\]]+)\]\s*$")


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "taxa", help="map each genome of the panel's specs to species, genus and role"
    )
    parser.add_argument("specs", type=Path, nargs="+", metavar="SPEC", help="synced genome specs")
    parser.add_argument(
        "--hmp-list", type=Path, required=True, metavar="SPEC", help="the synced HMP listing spec"
    )
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("genome-taxa.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    try:
        rows = build_taxa(args.specs, args.hmp_list, args.data_dir)
    except ValueError as error:
        raise SystemExit(str(error)) from None
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows([row[c] for c in COLUMNS] for row in rows)
    genera = {row["genus"] for row in rows}
    print(f"{len(rows)} genomes, {len(genera)} genera -> {args.out}")


def read_taxa(path: Path) -> dict[str, dict[str, str]]:
    """The rows of a ``genome-taxa.tsv`` by genome name."""
    with path.open(newline="") as f:
        return {row["genome"]: row for row in csv.DictReader(f, delimiter="\t")}


def genus_and_species(organism: str) -> tuple[str, str]:
    """The genus and the species of an organism name, by the rule in the module doc."""
    words = [word.strip("[]") for word in organism.split()]
    if words and words[0] == "Candidatus":
        words = words[1:]
    if not words:
        raise ValueError(f"cannot read a genus from the organism {organism!r}")
    genus = words[0]
    epithet = words[1].rstrip(".,") if len(words) > 1 else ""
    if EPITHET.fullmatch(epithet) and epithet not in NOT_A_SPECIES:
        return genus, f"{genus} {epithet}"
    return genus, " ".join(words)


def fasta_organism(path: Path) -> str:
    """The organism a FASTA file's first header names."""
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt") as f:
        header = f.readline().rstrip("\n")
    if not header.startswith(">"):
        raise ValueError(f"{path}: not a FASTA file")
    description = header[1:].partition(" ")[2].strip()
    bracketed = BRACKETED_ORGANISM.search(description)
    organism = bracketed.group(1) if bracketed else description
    if not organism:
        raise ValueError(f"{path}: the first header names no organism")
    return organism


def read_hmp_list(path: Path) -> dict[str, str]:
    """Map each genome id in the HMP reference listing to its organism."""
    with path.open() as f:
        return {str(entry["id"]): entry["organism"] for entry in json.load(f)}


def spec_role(spec: Spec) -> str:
    if spec.dataset == "hmp":
        return TARGET_ROLE
    stem = spec.path.stem
    if spec.dataset in ("slacken", "ncbi") and stem in SLACKEN_ROLES:
        return SLACKEN_ROLES[stem]
    raise ValueError(
        f"{spec.name}: no role for a {spec.dataset} spec named {stem!r}; "
        f"slacken and ncbi specs are named one of {', '.join(SLACKEN_ROLES)}"
    )


def spec_taxa(
    spec: Spec, genomes: dict[str, Path], hmp_list: dict[str, str]
) -> list[dict[str, str]]:
    """One row per genome of ``spec``, named and given its role."""
    role = spec_role(spec)
    rows = []
    for genome, path in genomes.items():
        organism = hmp_list.get(genome) if spec.dataset == "hmp" else None
        organism = organism or fasta_organism(path)
        genus, species = genus_and_species(organism)
        rows.append(
            {
                "genome": genome,
                "spec": spec.path.stem,
                "organism": organism,
                "species": species,
                "genus": genus,
                "role": role,
            }
        )
    return rows


def hmp_list_path(spec: Spec, data_dir: Path) -> Path:
    """The synced ``list.json`` of the HMP listing spec."""
    lock = read_lock(spec.lock_path)
    if lock is None:
        raise ValueError(f"{spec.lock_path} not found; sync the spec first")
    dataset = open_dataset(spec, None)
    keys = [record["key"] for record in lock["files"] if record["key"].endswith("/list.json")]
    if len(keys) != 1:
        raise ValueError(f"{spec.name}: expected one list.json in the lock, found {len(keys)}")
    return dataset.local_path(keys[0], data_dir / spec.name)


def build_taxa(specs: list[Path], hmp_list: Path, data_dir: Path) -> list[dict[str, str]]:
    """The taxon rows of every genome in ``specs``, which must be synced under
    ``data_dir``, sorted by genome name.
    """
    listing = read_hmp_list(hmp_list_path(Spec.load(hmp_list), data_dir))
    rows: dict[str, dict[str, str]] = {}
    for path in specs:
        spec = Spec.load(path)
        genomes = list_genomes(spec, data_dir, name_from="auto")
        for row in spec_taxa(spec, genomes, listing):
            if row["genome"] in rows:
                raise ValueError(
                    f"genome {row['genome']} is in both {rows[row['genome']]['spec']} "
                    f"and {row['spec']}"
                )
            rows[row["genome"]] = row
    return [rows[genome] for genome in sorted(rows)]
