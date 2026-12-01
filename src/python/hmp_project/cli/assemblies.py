"""``assemblies``: choose complete RefSeq genomes for each species of a panel.

The polymorphism filter in ``panel`` needs many genomes per species. This asks NCBI's
public Datasets v2 REST API (no account or API key) for each species' assemblies and
applies one fixed rule, so the selection does not depend on what the genomes contain:

1. RefSeq assemblies (``GCF_``) at the ``complete_genome`` level.
2. Without assemblies NCBI flags as atypical (``exclude_atypical``).
3. Without metagenome-assembled genomes (``is_metagenome_derived`` excluded).
4. One assembly per distinct strain name, compared case-insensitively: the most recent
   release date wins, then the higher accession. An assembly with no strain name is its
   own strain.
5. Without the accessions of every spec matched by ``--exclude-specs`` (after step 4, so a
   strain whose chosen assembly is excluded is dropped, not replaced by another assembly
   of it).
6. If more than ``--max`` remain, a random sample of ``--max``, drawn with ``--seed``
   from the candidates sorted by accession, so the draw is reproducible.

``--require`` accessions are kept regardless of the draw (and their strain wins step 4);
the sample fills the rest. A species with fewer assemblies than ``--max`` keeps all of
them, and the rules are never relaxed.

A species is a taxon name or id, resolved by NCBI, so a renamed species resolves under
either name and includes the strains below it. Writes a TSV, ``species, accession,
strain, organism``, and prints how many assemblies each species has after each rule.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import random
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable
from pathlib import Path
from typing import Any

BASE_URL = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/"
USER_AGENT = "hmp-project-data-sync"
RETRY_STATUSES = {429, 500, 502, 503, 504}
PAGE_SIZE = 1000
COLUMNS = ("species", "accession", "strain", "organism")
#: The server-side rules, applied cumulatively, with the label printed for each.
RULES = (
    ("refseq", {"filters.assembly_source": "refseq"}),
    ("complete", {"filters.assembly_level": "complete_genome"}),
    ("typical", {"filters.exclude_atypical": "true"}),
    ("not-mag", {"filters.is_metagenome_derived": "metagenome_derived_exclude"}),
)

Fetch = Callable[[str], dict[str, Any]]


def fetch_json(url: str, *, retries: int = 4, timeout: float = 120) -> dict[str, Any]:
    """GET ``url`` and parse the JSON body, retrying transient failures."""
    for attempt in range(retries + 1):
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return json.load(response)
        except urllib.error.HTTPError as error:
            if error.code not in RETRY_STATUSES or attempt == retries:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries:
                raise
        time.sleep(2**attempt)
    raise AssertionError("unreachable")


def report_url(taxon: str, filters: dict[str, str], **extra: str | int) -> str:
    query = urllib.parse.urlencode({**filters, **extra})
    return f"{BASE_URL}{urllib.parse.quote(taxon, safe='')}/dataset_report?{query}"


def count_after_each_rule(taxon: str, fetch: Fetch) -> list[tuple[str, int]]:
    """The number of assemblies of ``taxon`` after each server-side rule in turn."""
    filters: dict[str, str] = {}
    counts = []
    for label, rule in RULES:
        filters.update(rule)
        page = fetch(report_url(taxon, filters, page_size=1))
        counts.append((label, int(page.get("total_count", 0))))
    return counts


def fetch_reports(taxon: str, fetch: Fetch) -> list[dict[str, Any]]:
    """Every assembly report of ``taxon`` that passes all the server-side rules."""
    filters = {key: value for _, rule in RULES for key, value in rule.items()}
    reports: list[dict[str, Any]] = []
    token = None
    while True:
        extra: dict[str, str | int] = {"page_size": PAGE_SIZE}
        if token:
            extra["page_token"] = token
        page = fetch(report_url(taxon, filters, **extra))
        reports.extend(page.get("reports", []))
        token = page.get("next_page_token")
        if not token:
            return reports


def summarize(report: dict[str, Any]) -> dict[str, str]:
    """The fields of a report the selection uses."""
    organism = report.get("organism", {})
    info = report.get("assembly_info", {})
    strain = (
        organism.get("infraspecific_names", {}).get("strain")
        or info.get("biosample", {}).get("strain")
        or ""
    )
    return {
        "accession": report["accession"],
        "strain": strain.strip(),
        "organism": organism.get("organism_name", ""),
        "release_date": info.get("release_date", ""),
    }


def _rank(row: dict[str, str], required: frozenset[str]) -> tuple[bool, str, str]:
    return (row["accession"] in required, row["release_date"], row["accession"])


def one_per_strain(
    assemblies: list[dict[str, str]], required: frozenset[str] = frozenset()
) -> list[dict[str, str]]:
    """The assemblies with one per strain name: a required one, else the most recent."""
    best: dict[str, dict[str, str]] = {}
    for row in assemblies:
        key = row["strain"].casefold() or row["accession"]
        held = best.get(key)
        if held is None or _rank(row, required) > _rank(held, required):
            best[key] = row
    return sorted(best.values(), key=lambda row: row["accession"])


def select(
    assemblies: list[dict[str, str]],
    *,
    limit: int,
    seed: int,
    required: frozenset[str] = frozenset(),
    exclude: frozenset[str] = frozenset(),
) -> list[dict[str, str]]:
    """The required assemblies plus a seeded sample of the rest, up to ``limit``,
    sorted by accession. Accessions in ``exclude`` are dropped after the one-per-strain
    rule, unless required.
    """
    candidates = [
        row
        for row in one_per_strain(assemblies, required)
        if row["accession"] not in exclude or row["accession"] in required
    ]
    kept = [row for row in candidates if row["accession"] in required]
    rest = [row for row in candidates if row["accession"] not in required]
    room = max(limit - len(kept), 0)
    if len(rest) > room:
        rest = random.Random(seed).sample(rest, room)
    return sorted(kept + rest, key=lambda row: row["accession"])


def spec_accessions(patterns: list[str]) -> frozenset[str]:
    """The accessions listed by the specs matching the glob ``patterns``; lockfiles are
    skipped. A pattern that matches no spec is an error.
    """
    accessions: set[str] = set()
    for pattern in patterns:
        paths = [p for p in sorted(glob.glob(pattern)) if not p.endswith(".lock.json")]
        if not paths:
            raise ValueError(f"--exclude-specs {pattern!r} matches no spec")
        for path in paths:
            accessions.update(json.loads(Path(path).read_text()).get("accessions", []))
    return frozenset(accessions)


def select_species(
    taxon: str,
    fetch: Fetch,
    *,
    limit: int,
    seed: int,
    required: frozenset[str] = frozenset(),
    exclude: frozenset[str] = frozenset(),
) -> tuple[list[tuple[str, int]], list[dict[str, str]]]:
    """Rule-by-rule counts for ``taxon`` and its selected assemblies. ``required``
    accessions that are not assemblies of ``taxon`` are ignored.
    """
    counts = count_after_each_rule(taxon, fetch)
    assemblies = [summarize(report) for report in fetch_reports(taxon, fetch)]
    required = required & {row["accession"] for row in assemblies}
    counts.append(("one-per-strain", len(one_per_strain(assemblies, required))))
    if exclude:
        kept = [
            row
            for row in one_per_strain(assemblies, required)
            if row["accession"] not in exclude or row["accession"] in required
        ]
        counts.append(("not-excluded", len(kept)))
    selected = select(assemblies, limit=limit, seed=seed, required=required, exclude=exclude)
    counts.append(("selected", len(selected)))
    return counts, selected


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "assemblies", help="choose complete RefSeq genomes per species from NCBI Datasets"
    )
    parser.add_argument("species", nargs="+", metavar="SPECIES", help="taxon name or id")
    parser.add_argument("--max", type=int, default=20, help="assemblies per species; default 20")
    parser.add_argument("--seed", type=int, default=1, help="sampling seed; default 1")
    parser.add_argument(
        "--require",
        action="append",
        default=[],
        metavar="ACC",
        help="repeatable; an accession always kept when it passes the rules for its species",
    )
    parser.add_argument(
        "--exclude-specs",
        action="append",
        default=[],
        metavar="GLOB",
        help="repeatable; a glob (quote it) of specs whose accessions are never selected",
    )
    parser.add_argument("--out", type=Path, default=Path("assemblies.tsv"))
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    required = frozenset(args.require)
    rows = []
    try:
        exclude = spec_accessions(args.exclude_specs)
        for taxon in args.species:
            counts, selected = select_species(
                taxon,
                fetch_json,
                limit=args.max,
                seed=args.seed,
                required=required,
                exclude=exclude,
            )
            print(f"{taxon}: " + ", ".join(f"{label} {n}" for label, n in counts))
            rows += [{**row, "species": taxon} for row in selected]
        missing = required - {row["accession"] for row in rows}
        if missing:
            raise ValueError(f"required accessions not selected: {sorted(missing)}")
    except (ValueError, urllib.error.URLError) as error:
        raise SystemExit(f"assemblies: {error}") from None
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows([row[c] for c in COLUMNS] for row in rows)
    print(f"{len(rows)} assemblies -> {args.out}")
