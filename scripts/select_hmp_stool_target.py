"""Select the HMP reference genomes of the stool target genera.

Builds ``data/derived/hmp-stool-target.tsv``, the genome list behind the spec
``reference/hmp-stool-target``, by the rules that built ``reference/hmp-target``
(``docs/manifests/reference/hmp-target.md``):

- A genome directory is selected when its organism names a chosen genus. The organism comes
  from the bucket's ``list.json``; a directory ``list.json`` lacks is read from the
  ``ORGANISM`` line of its GenBank header. The body site is reported, never selected on.
- One file per genome: the contig ``.nuc.fsa``; the scaffold ``.nuc.fsa`` only when the
  contig FASTA is missing, empty or unreadable (scaffolds bridge gaps with runs of ``N``);
  the ``.nuc.gbk`` when no FASTA is usable.
- Every candidate is checked against the bucket listing (``manifests/hmp/bucket.lock.json``)
  for existence and a non-zero size, then one byte of it is read from the bucket
  anonymously, which catches the files the listing shows but the bucket refuses (access
  denied).

The table's columns are ``genome_dir, organism, genus, species, body_site, file, format,
size_bytes, reason``, sorted by genus then genome directory.

``--print-command`` prints the ``pixi run new`` command that reproduces the selection: one
``--include`` per genome directory (``<id>/*.nuc.fsa`` or ``.nuc.gbk``) and one
``--exclude`` for each other file the glob would match, such as a scaffold FASTA.

Run with ``pixi run python scripts/select_hmp_stool_target.py --list list.json``, where
``list.json`` is a copy of ``s3://human-microbiome-project/reference_genomes/list.json``.
The bucket is only read.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

#: Stool genera by prevalence and abundance in healthy-adult HMP stool, not yet in
#: ``reference/hmp-target`` (``docs/data/derived/hmp-stool-target.md`` ranks the candidates).
GENERA = (
    "Bacteroides",
    "Parabacteroides",
    "Alistipes",
    "Faecalibacterium",
    "Roseburia",
    "Eubacterium",
    "Ruminococcus",
    "Bifidobacterium",
    "Coprococcus",
    "Dorea",
)
BUCKET = "human-microbiome-project"
PREFIX = "reference_genomes/"
COLUMNS = (
    "genome_dir",
    "organism",
    "genus",
    "species",
    "body_site",
    "file",
    "format",
    "size_bytes",
    "reason",
)
DESCRIPTION = (
    "HMP reference genomes for stool target genera ({genera}); nucleotide FASTA, "
    "GenBank where no usable FASTA"
)
#: A WGS contig accession range, ``AFPX01000001-AFPX01000086``; a scaffold range lacks the
#: ``01`` version digits (``GL982464-GL982487``).
CONTIG_RANGE = re.compile(r"\.[A-Z]{4,6}\d{2}\d{6,}-")


def s3_client():
    import boto3
    from botocore import UNSIGNED
    from botocore.config import Config

    return boto3.client("s3", region_name="us-west-2", config=Config(signature_version=UNSIGNED))


def genus_and_species(organism: str) -> tuple[str, str]:
    from hmp_project.cli.taxa import genus_and_species as rule

    return rule(organism)


def genome_files(lock: Path) -> dict[str, dict[str, int]]:
    """``{genome_dir: {file name: size}}`` of the bucket's ``reference_genomes/``."""
    files: dict[str, dict[str, int]] = defaultdict(dict)
    for entry in json.loads(lock.read_text())["files"]:
        key = entry["key"]
        if key.startswith(PREFIX) and key.count("/") == 2:
            _, directory, name = key.split("/")
            if directory.isdigit():  # skips non-genome directories such as science_paper
                files[directory][name] = entry["size"]
    return files


def readable(client, directory: str, name: str) -> bool:
    try:
        client.get_object(Bucket=BUCKET, Key=f"{PREFIX}{directory}/{name}", Range="bytes=0-0")
    except client.exceptions.ClientError:
        return False
    return True


def genbank_organism(client, directory: str, files: dict[str, int]) -> str | None:
    """The ``ORGANISM`` line of a directory's GenBank header, or ``None``."""
    for name in sorted(n for n in files if n.endswith(".nuc.gbk")):
        try:
            body = client.get_object(
                Bucket=BUCKET, Key=f"{PREFIX}{directory}/{name}", Range="bytes=0-8191"
            )["Body"].read()
        except client.exceptions.ClientError:
            continue
        match = re.search(r"^\s+ORGANISM\s+(.+)$", body.decode(errors="replace"), re.M)
        if match:
            return match.group(1).strip()
    return None


def is_contig(name: str, entry: dict | None) -> bool:
    """Whether a file is the contig assembly's, by ``list.json`` or else by its name."""
    if entry is not None:
        paths = (entry.get("contig_nuc_path"), entry.get("contig_gbk_path"))
        return any(p and Path(p).name == name for p in paths)
    return bool(CONTIG_RANGE.search(name))


def candidates(files: dict[str, int], entry: dict | None) -> list[tuple[str, str, str]]:
    """``(name, format, kind)`` in order of preference: FASTA before GenBank, contig first."""
    ranked = []
    for suffix, fmt in ((".nuc.fsa", "fasta"), (".nuc.gbk", "genbank")):
        names = sorted(n for n in files if n.endswith(suffix))
        contigs = [n for n in names if is_contig(n, entry)]
        rest = [n for n in names if n not in contigs]
        # A genome with no contig assembly (a finished genome) has one file, not a scaffold.
        label = "scaffold" if contigs else "only"
        ranked += [(n, fmt, f"contig {fmt}") for n in contigs]
        ranked += [(n, fmt, f"{label} {fmt}") for n in rest]
    return ranked


def choose(client, directory: str, files: dict[str, int], entry: dict | None):
    """The one file of a genome as ``(name, format, reason)``, or ``None``."""
    skipped = []
    if not any(n.endswith(".nuc.fsa") for n in files):
        skipped.append("no fasta")
    for name, fmt, kind in candidates(files, entry):
        if files[name] == 0:
            skipped.append(f"{kind} empty")
        elif not readable(client, directory, name):
            skipped.append(f"{kind} access denied")
        else:
            return name, fmt, "; ".join([kind, *skipped])
    return None


def select(list_path: Path, lock: Path, genera: set[str]) -> list[dict]:
    listing = {str(e["id"]): e for e in json.loads(list_path.read_text())}
    files = genome_files(lock)
    client = s3_client()
    organisms = {d: listing[d]["organism"] for d in files if d in listing}
    unlisted = sorted(set(files) - set(listing))
    with ThreadPoolExecutor(8) as pool:
        for d, organism in zip(
            unlisted,
            pool.map(lambda d: genbank_organism(client, d, files[d]), unlisted),
            strict=True,
        ):
            if organism:
                organisms[d] = organism
    hits = {d: o for d, o in organisms.items() if genus_and_species(o)[0] in genera}
    with ThreadPoolExecutor(8) as pool:
        found = pool.map(lambda d: choose(client, d, files[d], listing.get(d)), hits)
        picks = dict(zip(hits, found, strict=True))
    rows = []
    for d, organism in hits.items():
        if picks[d] is None:
            raise SystemExit(f"{d} ({organism}): no usable file")
        name, fmt, reason = picks[d]
        genus, species = genus_and_species(organism)
        rows.append(
            {
                "genome_dir": d,
                "organism": organism,
                "genus": genus,
                "species": species,
                "body_site": listing[d]["body_site"] if d in listing else "not in list.json",
                "file": f"{d}/{name}",
                "format": fmt,
                "size_bytes": files[d][name],
                "reason": reason + ("" if d in listing else "; absent from list.json"),
            }
        )
    return sorted(rows, key=lambda r: (r["genus"], int(r["genome_dir"])))


def new_command(rows: list[dict], files: dict[str, dict[str, int]], name: str) -> str:
    """The ``pixi run new`` command whose globs select exactly the rows' files."""
    genera = sorted({r["genus"] for r in rows})
    lines = [f"pixi run new {name} --dataset=hmp --prefix=reference_genomes \\"]
    excludes = []
    for r in sorted(rows, key=lambda r: int(r["genome_dir"])):
        d = r["genome_dir"]
        suffix = ".nuc.fsa" if r["format"] == "fasta" else ".nuc.gbk"
        lines.append(f"  --include='{d}/*{suffix}' \\")
        excludes += [
            f"{d}/{n}" for n in sorted(files[d]) if n.endswith(suffix) and f"{d}/{n}" != r["file"]
        ]
    lines += [f"  --exclude='{e}' \\" for e in excludes]
    description = DESCRIPTION.format(genera=", ".join(genera))
    lines.append(f'  --description="{description}"')
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--list", type=Path, required=True, help="a copy of list.json")
    parser.add_argument("--bucket-lock", type=Path, default=Path("manifests/hmp/bucket.lock.json"))
    parser.add_argument("--genera", default=",".join(GENERA), help="comma-separated genera")
    parser.add_argument("--out", type=Path, default=Path("data/derived/hmp-stool-target.tsv"))
    parser.add_argument("--print-command", action="store_true", help="print the new command")
    args = parser.parse_args(argv)
    rows = select(args.list, args.bucket_lock, {g for g in args.genera.split(",") if g})
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    total = sum(r["size_bytes"] for r in rows) / 1e6
    print(f"{len(rows)} genomes, {total:.0f} MB", file=sys.stderr)
    if args.print_command:
        print(new_command(rows, genome_files(args.bucket_lock), "reference/hmp-stool-target"))


if __name__ == "__main__":
    main()
