"""Propose the per-host *S. pyogenes* strains of the mixing ladder's ``per_host`` arm.

The candidates come from the frozen SRA metadata snapshot named by
``manifests/sra-metadata-freeze.lock.json``: its 60 gzipped JSON Lines shards (2.3 GB) are
streamed from S3 with unsigned boto3 and filtered on the fly, so nothing is stored but the
few thousand *S. pyogenes* rows kept in ``--cache`` (JSON Lines, outside the repository).

A run is a candidate when it is Illumina, ``PAIRED``, ``WGS``, ``GENOMIC``, its organism is
*Streptococcus pyogenes*, it was released before the snapshot, and its ``.sra`` object is on
S3 (``datastore_provider`` lists ``s3``, which is what ``sra-pub-run-odp`` serves).

Read length is not a metadata field. ``avgspotlen`` is the mean bases per spot, so a paired
run's read length is ``avgspotlen / 2``, and its spots are ``mbases * 1e6 / avgspotlen``
(``mbases`` is rounded to whole megabases, so small runs carry a few percent of error).

Selection keeps one run per BioSample and, among those, one run per emm type where the
metadata names one. The emm type is read from the sample's strain, isolate and serotype
attributes (``emm12``, ``emm_type: 89``, ``M12``); a sample without one counts as its own
type, listed after the typed samples. Strains of emm1 or emm3 (the types of SF370 and M3B)
or named SF370 or M3B are dropped.
Candidates are ranked by seeded shuffle within a depth band, so the table is reproducible.

Output columns: ``run, sample, biosample, bioproject, strain, emm_type, platform,
instrument, librarylayout, read_length, spots, mbases, releasedate, reason``. Rows are
sorted by run; ``reason`` begins ``primary`` or ``spare`` and says what to watch.

Run with ``pixi run python scripts/propose_pyogenes_host_strains.py``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import random
import re
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LOCK = Path("manifests/sra-metadata-freeze.lock.json")
BUCKET = "sra-pub-metadata-us-east-1"
OUT = Path("data/derived/pyogenes-host-strains.tsv")
COLUMNS = [
    "run",
    "sample",
    "biosample",
    "bioproject",
    "strain",
    "emm_type",
    "platform",
    "instrument",
    "librarylayout",
    "read_length",
    "spots",
    "mbases",
    "releasedate",
    "reason",
]

MIN_READ_LENGTH = 100
MIN_SPOTS = 500_000
PREFERRED_SPOTS = 1_000_000
# Deeper than this wastes streaming time for no gain: the ladder draws at most ~500k pairs.
MAX_SPOTS = 6_000_000
EXCLUDED_STRAINS = {"SF370", "M3B", "M3-B", "MGAS315"}
# emm1 is SF370's type and emm3 is M3B's: the per-host arm stays clear of both shared strains.
EXCLUDED_EMM = {"emm1", "emm3"}
EMM = re.compile(r"(?<![a-z0-9])emm[-_ ]?(?:type)?[-_ :=]*(\d+(?:\.\d+)?)", re.I)
SEROTYPE = re.compile(r"^\s*(?:emm|m)?[-_ ]?(\d+)(?:\.\d+)?\s*$", re.I)


def scan_shard(key: str) -> list[dict]:
    """The candidate rows of one snapshot shard, streamed from S3."""
    import boto3
    from botocore import UNSIGNED
    from botocore.config import Config

    s3 = boto3.client(
        "s3",
        region_name="us-east-1",
        config=Config(signature_version=UNSIGNED, read_timeout=60, retries={"max_attempts": 5}),
    )
    body = s3.get_object(Bucket=BUCKET, Key=key)["Body"]
    rows = []
    with gzip.GzipFile(fileobj=body) as f:
        for line in f:
            if b"Streptococcus pyogenes" not in line:
                continue
            row = json.loads(line)
            if (row.get("organism") or "").startswith("Streptococcus pyogenes"):
                rows.append(row)
    return rows


def scan(cache: Path, workers: int) -> list[dict]:
    """All *S. pyogenes* rows of the snapshot, read from ``cache`` if it exists."""
    if cache.exists():
        return [json.loads(line) for line in cache.read_text().splitlines()]
    keys = [entry["key"] for entry in json.loads(LOCK.read_text())["files"]]
    with ThreadPoolExecutor(workers) as pool:
        rows = [row for shard in pool.map(scan_shard, keys) for row in shard]
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text("".join(json.dumps(row) + "\n" for row in rows))
    return rows


def attributes(row: dict) -> dict[str, str]:
    """The sample attributes of ``row`` as ``{key: first value}``."""
    out = {}
    for key, value in json.loads(row.get("jattr") or "{}").items():
        if isinstance(value, list):
            value = value[0] if value else ""
        out[key] = str(value)
    return out


def emm_type(row: dict) -> str:
    """The emm type named by the strain, isolate, serotype or organism, as ``emm<N>``."""
    attrs = attributes(row)
    for key, value in attrs.items():
        if re.search(r"emm|serotype|m_?type|genotype", key, re.I):
            found = EMM.search(f"emm{value}" if SEROTYPE.match(value) else value)
            if found:
                return f"emm{found.group(1)}"
    for text in (attrs.get("strain_sam", ""), attrs.get("isolate_sam", ""), row["organism"]):
        found = EMM.search(text)
        if found:
            return f"emm{found.group(1)}"
    return ""


def describe(row: dict) -> dict | None:
    """``row`` as an output record, or None if it is not a usable candidate."""
    avgspotlen = float(row.get("avgspotlen") or 0)
    mbases = float(row.get("mbases") or 0)
    if not avgspotlen or not mbases:
        return None
    if (
        row.get("platform") != "ILLUMINA"
        or row.get("librarylayout") != "PAIRED"
        or row.get("assay_type") != "WGS"
        or row.get("librarysource") != "GENOMIC"
        or "s3" not in (row.get("datastore_provider") or [])
        or not row.get("biosample")
    ):
        return None
    attrs = attributes(row)
    strain = attrs.get("strain_sam") or attrs.get("isolate_sam") or row.get("sample_name", "")
    return {
        "run": row["acc"],
        "sample": row.get("sample_acc", ""),
        "biosample": row["biosample"],
        "bioproject": row.get("bioproject", ""),
        "strain": strain,
        "emm_type": emm_type(row),
        "platform": row["platform"],
        "instrument": row.get("instrument", ""),
        "librarylayout": row["librarylayout"],
        "read_length": round(avgspotlen / 2),
        "spots": round(mbases * 1e6 / avgspotlen),
        "mbases": int(mbases),
        "releasedate": row["releasedate"],
        "organism": row["organism"],
        "library_name": row.get("library_name", ""),
    }


def eligible(record: dict) -> bool:
    """Whether ``record`` meets the contract's depth, length, strain and date rules."""
    strain = re.sub(r"[^A-Za-z0-9]", "", record["strain"]).upper()
    return (
        record["read_length"] >= MIN_READ_LENGTH
        and MIN_SPOTS <= record["spots"] <= MAX_SPOTS
        and record["releasedate"] < "2020-09-01"
        and record["emm_type"] not in EXCLUDED_EMM
        and strain not in {re.sub(r"[^A-Za-z0-9]", "", s).upper() for s in EXCLUDED_STRAINS}
        and "M1" not in record["organism"].split()
    )


def select(records: list[dict], count: int, seed: int) -> list[dict]:
    """``count`` records, one per BioSample, typed emm types first and each type once.

    Within a pass candidates are shuffled by ``seed`` after sorting by run, preferring
    those of at least 1M spots. Pass one takes one per emm type; pass two fills with
    untyped samples; pass three repeats emm types only if still short.
    """
    rng = random.Random(seed)
    by_biosample: dict[str, list[dict]] = defaultdict(list)
    for record in sorted(filter(eligible, records), key=lambda r: r["run"]):
        by_biosample[record["biosample"]].append(record)
    # One run per BioSample: the deepest, since a sample's runs are one strain.
    singles = [max(runs, key=lambda r: r["spots"]) for runs in by_biosample.values()]
    singles.sort(key=lambda r: r["run"])
    rng.shuffle(singles)
    singles.sort(key=lambda r: r["spots"] < PREFERRED_SPOTS)
    chosen, seen = [], set()
    for record in singles:
        if record["emm_type"] and record["emm_type"] not in seen:
            seen.add(record["emm_type"])
            chosen.append(record)
    chosen += [r for r in singles if not r["emm_type"]]
    return chosen[:count]


def reason(record: dict, rank: int, primary: int) -> str:
    """Why ``record`` qualifies, and what to watch."""
    kind = "primary" if rank < primary else "spare"
    notes = [f"{record['spots'] / 1e6:.2f}M pairs of 2x{record['read_length']}"]
    notes.append(f"emm type {record['emm_type']}" if record["emm_type"] else "emm type unknown")
    if record["spots"] < PREFERRED_SPOTS:
        notes.append("under 1M pairs: draws at the top of the multiplier tail are tight")
    if record["mbases"] < 100:
        notes.append("spots estimated from rounded mbases")
    return f"{kind}: " + "; ".join(notes)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--cache", type=Path, required=True, help="JSON Lines cache of scanned rows"
    )
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--count", type=int, default=16, help="rows proposed, spares included")
    parser.add_argument("--primary", type=int, default=12, help="rows before the spares")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--list", action="store_true", help="print eligible candidates and stop")
    args = parser.parse_args()

    records = [r for r in map(describe, scan(args.cache, args.workers)) if r]
    if args.list:
        for record in sorted(filter(eligible, records), key=lambda r: r["run"]):
            print("\t".join(str(record[k]) for k in (*COLUMNS[:-1], "library_name")))
        return
    chosen = select(records, args.count, args.seed)
    rows = [{**r, "reason": reason(r, i, args.primary)} for i, r in enumerate(chosen)]
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        writer = csv.DictWriter(f, COLUMNS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: r["run"]))
    print(f"{len(records)} usable runs; wrote {len(rows)} to {args.out}")


if __name__ == "__main__":
    main()
