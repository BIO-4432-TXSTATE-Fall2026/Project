"""``strain-map``: stream one run or sample's reads onto one reference genome, keeping only
the reads that map, as a coordinate-sorted, indexed BAM for inStrain.

The reads are never written to disk. The stream is ``filter``'s: the remote object goes
through its resumable reader (and, for an HMP sample, the decompressor and the tar
demultiplexer), and the reads arrive on the mapper's stdin in place of the k-mer gate::

    stream -> bowtie2 --no-unal -> samtools view -F 4 -> samtools sort -> BAM -> samtools index

The mapper is the stream's "gate": ``filter.filter_sample`` and ``filter.filter_sra`` feed
any command that reads FASTQ on stdin, so this module adds the command and nothing else.
A ``bash -c`` with ``pipefail`` runs the three tools, so a failure in any of them fails the
task. The BAM appears under ``--out`` only if every stage exited cleanly.

**Layout.** An SRA run is unpacked by ``fasterq-dump --split-spot``, which writes the
reads of a spot one after the other. Whether those are mates is a property of the run, not
of the source: a single-end run (SF370's ``DRR035018``) yields unrelated reads that
bowtie2 would pair at random, and a run deposited with the wrong read boundaries
(the NGAS runs' 151 + 51 bases for a 101 + 101 spot) has a first mate that carries half
of the other. So under ``--layout auto`` the run's first reads are probed before the real
mapping: reads whose names are not ``/1`` ``/2`` of one spot are mapped single-ended, and
named pairs are mapped as interleaved pairs end to end, then in ``--local`` mode, whichever
first aligns concordantly, else single-ended. Only proper pairs (``-f 2``) are kept from a
pair mapping, and a pair mapping that ends with almost no concordant pairs fails the task
instead of leaving a near-empty BAM. An HMP sample is a tarball whose members (``.1``, ``.2``,
``.singleton``) arrive one after the other, so the two mates cannot be fed to the mapper
in step without buffering a member on disk; every mate is mapped single-ended instead and
only mapped reads (``-F 4``) are kept. ``--layout`` overrides the choice by source.

**Reference.** One complete *S. pyogenes* genome that is not an arm strain (not SF370, not
M3B), built with ``--build-index REF.fna``: a bowtie2 index at ``--index`` and the
``--index``.stb scaffold-to-bin file inStrain reads (``scaffold<TAB>bin``, one row per
contig, the bin being the FASTA's file stem). The pilot's reference is NGAS322,
``GCF_001267805.1``, a RefSeq complete genome in ``reference/strains``.

**Competitors.** ``--build-index REF.fna COMPETITOR.fna ...`` adds genomes of other
streptococci to the same index, each its own bin (named by its file stem), so a read from an
oral streptococcus maps to its own genome rather than the reference. bowtie2 picks each
read's best hit across genomes; nothing else about the mapping changes.

``--min-mapq`` defaults to 0: inStrain applies its own read filters later.
"""

from __future__ import annotations

import argparse
import gzip
import itertools
import math
import re
import shlex
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

from hmp_project.cli import filter as filter_cli
from hmp_project.manifest import Spec

LAYOUTS = ("auto", "paired", "single")
FASTA_SUFFIXES = (".gz", ".fna", ".fasta", ".fa")

#: Spots the layout probe reads from the front of a run.
PROBE_SPOTS = 50_000
#: A layout is accepted if at least this share of the pairs with an aligned mate align
#: concordantly. A well-formed run is far above it; the mis-paired runs were near zero.
PROBE_CONCORDANT = 0.3
#: A pair mapping whose concordant share ends below this fails the task.
MIN_CONCORDANT = 0.1
#: Fewer aligned pairs than this are too few to judge the share.
MIN_JUDGED = 50


@dataclass(frozen=True)
class Mapping:
    """How the reads are given to bowtie2: as interleaved pairs or single-ended, end to
    end or locally (soft-clipping the bases that do not align)."""

    paired: bool
    local: bool = False

    @property
    def name(self) -> str:
        return ("paired" if self.paired else "single") + ("-local" if self.local else "")


def add_parser(commands: argparse._SubParsersAction) -> None:
    parser = commands.add_parser(
        "strain-map",
        help="stream one run or sample onto a reference with bowtie2 into a sorted BAM of "
        "the mapped reads, or build that reference's index with --build-index",
    )
    parser.add_argument(
        "spec", type=Path, nargs="?", metavar="SPEC", help="the spec whose lock lists --source"
    )
    parser.add_argument("--source", help="the run's or sample's object key, from the lock")
    parser.add_argument(
        "--index", type=Path, required=True, metavar="PREFIX", help="bowtie2 index prefix"
    )
    parser.add_argument("--out", type=Path, help="the sorted, indexed BAM to write")
    parser.add_argument("--threads", type=int, default=4, help="bowtie2 and samtools threads")
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=0,
        help="drop alignments below this MAPQ (default: keep all)",
    )
    parser.add_argument(
        "--layout",
        choices=LAYOUTS,
        default="auto",
        help="auto: an SRA run is probed (pairs end to end, pairs local, else single-ended); "
        "an HMP sample is single-ended",
    )
    parser.add_argument("--decompressor", choices=("lbzip2", "bzip2"), default="lbzip2")
    parser.add_argument(
        "--build-index",
        type=Path,
        nargs="+",
        metavar="REF.fna",
        help="write the bowtie2 index at --index and its .stb instead of mapping; the first "
        "FASTA is the reference, the others competitor genomes, each its own bin",
    )
    parser.add_argument(
        "--resumes",
        type=int,
        default=filter_cli.RESUMES,
        help="consecutive failed reads from the remote before giving up",
    )
    parser.set_defaults(handler=run)


def run(args: argparse.Namespace) -> None:
    if args.build_index is not None:
        build_index(args.build_index, args.index, threads=args.threads)
        print(f"wrote {args.index}.*.bt2 and {stb_path(args.index)}")
        return
    if args.spec is None or args.source is None or args.out is None:
        raise SystemExit("strain-map needs SPEC, --source and --out, or --build-index")
    spec = Spec.load(args.spec)
    try:
        obj = filter_cli.locked_object(spec, args.source)
    except ValueError as error:
        raise SystemExit(f"{spec.name}: {error}") from None
    sample = filter_cli.sample_name(args.source)
    mapping = Mapping(paired=resolve_layout(args.layout, spec.dataset))
    partial = partial_path(args.out)
    summary = summary_path(args.out)
    gate = map_command(
        args.index,
        args.out,
        threads=args.threads,
        min_mapq=args.min_mapq,
        paired=mapping.paired,
        summary=summary,
    )
    provider = filter_cli.open_dataset(spec).provider
    args.out.parent.mkdir(parents=True, exist_ok=True)
    partial_index = Path(f"{partial}.bai")
    # The mapper's stdout is empty -- the BAM goes to its own file -- so the stream's FASTQ
    # writer receives no reads; its output file is a placeholder that is thrown away. The
    # scratch holds the fetched archive and fasterq-dump's temporary files, so it sits next to
    # the output (the task directory), not in a node's small shared /tmp.
    with tempfile.TemporaryDirectory(prefix="strain-map-", dir=args.out.parent) as scratch:
        placeholder = Path(scratch) / f"{sample}.fastq.gz"
        try:
            if spec.dataset == "sra":
                result, mapping = stream_sra(
                    args, provider, obj, sample, placeholder, gate, mapping
                )
            else:
                result = stream_sample(args, provider, obj, placeholder, gate)
            check_pairing(mapping, summary)
            index_bam(partial, args.threads)
        except (RuntimeError, OSError, subprocess.CalledProcessError) as error:
            partial.unlink(missing_ok=True)
            partial_index.unlink(missing_ok=True)
            raise SystemExit(f"{sample}: {error}") from None
        finally:
            summary.unlink(missing_ok=True)
    partial_index.replace(Path(f"{args.out}.bai"))
    partial.replace(args.out)
    print(f"{sample}: streamed {result.seen} reads ({mapping.name}), mapped reads in {args.out}")


def resolve_layout(layout: str, dataset: str) -> bool:
    """Whether the reads are interleaved pairs."""
    if layout == "auto":
        return dataset == "sra"
    return layout == "paired"


def stb_path(index: Path) -> Path:
    return Path(f"{index}.stb")


def partial_path(out: Path) -> Path:
    return out.with_name(f".{out.name}.part")


def summary_path(out: Path) -> Path:
    return out.with_name(f".{out.name}.bowtie2.log")


def map_command(
    index: Path,
    out: Path,
    *,
    threads: int,
    min_mapq: int,
    paired: bool,
    local: bool = False,
    summary: Path | None = None,
) -> list[str]:
    """The gate: a ``bash -c`` that reads FASTQ on stdin and writes the sorted BAM of mapped
    reads to ``out``'s partial file. ``pipefail`` makes any tool's failure the gate's.
    With ``summary``, bowtie2's alignment summary is kept in that file as well as echoed to
    stderr, for :func:`check_pairing`."""
    partial = str(partial_path(out))
    reads = ["--interleaved", "-"] if paired else ["-U", "-"]
    # -f 2 keeps proper pairs only, which also drops pairs with an unmapped mate; inStrain
    # would discard unpaired alignments of paired reads in any case.
    keep = ["-f", "2", "-F", "4"] if paired else ["-F", "4"]
    mapper = ["bowtie2", "-p", str(threads), "--no-unal", *(["--local"] * local)]
    mapper += ["-x", str(index), *reads]
    view = ["samtools", "view", "-u", "-q", str(min_mapq), *keep, "-"]
    sort = ["samtools", "sort", "-@", str(threads), "-T", partial, "-O", "bam", "-o", partial, "-"]
    mapper_text = shlex.join(mapper)
    if summary is not None:
        mapper_text += f" 2> {shlex.quote(str(summary))}"
    pipeline = " | ".join([mapper_text, shlex.join(view), shlex.join(sort)])
    if summary is None:
        return ["bash", "-c", f"set -o pipefail; {pipeline}"]
    echo = f"cat {shlex.quote(str(summary))} >&2"
    return ["bash", "-c", f"set -o pipefail; {pipeline}; status=$?; {echo}; exit $status"]


def concordant_share(summary: str) -> float | None:
    """Of the pairs that bowtie2 aligned at all (concordantly, discordantly, or with one
    mate), the share that aligned concordantly; ``None`` if too few aligned to say."""

    def count(pattern: str) -> int:
        match = re.search(pattern, summary)
        return int(match.group(1)) if match else 0

    concordant = count(r"(\d+) \([\d.]+%\) aligned concordantly exactly 1 time") + count(
        r"(\d+) \([\d.]+%\) aligned concordantly >1 times"
    )
    discordant = count(r"(\d+) \([\d.]+%\) aligned discordantly 1 time")
    mates = re.search(
        r"mates make up the pairs; of these:\s+\d+ \([\d.]+%\) aligned 0 times\s+"
        r"(\d+) \([\d.]+%\) aligned exactly 1 time\s+(\d+) \([\d.]+%\) aligned >1 times",
        summary,
    )
    lone = math.ceil((int(mates.group(1)) + int(mates.group(2))) / 2) if mates else 0
    aligned = concordant + discordant + lone
    return concordant / aligned if aligned >= MIN_JUDGED else None


def check_pairing(mapping: Mapping, summary: Path) -> None:
    """Fail a pair mapping that left almost no concordant pairs: its BAM would be nearly
    empty, which is the reads being mispaired, not the run having no strain."""
    if not mapping.paired or not summary.is_file():
        return
    share = concordant_share(summary.read_text())
    if share is not None and share < MIN_CONCORDANT:
        raise RuntimeError(
            f"only {share:.1%} of the aligned pairs are concordant under {mapping.name} "
            "mapping, so the reads are not proper mates; rerun with --layout single"
        )


def interleaved_names(fastq: bytes) -> bool:
    """Whether the records come as ``name/1``, ``name/2`` of one spot, over and over."""
    headers = fastq.split(b"\n")[0::4]
    if headers and not headers[-1]:
        headers.pop()
    if len(headers) < 2:
        return False
    for first, second in zip(headers[0::2], headers[1::2], strict=False):
        one, two = first.split(None, 1)[0], second.split(None, 1)[0]
        if not (one.endswith(b"/1") and two.endswith(b"/2") and one[:-2] == two[:-2]):
            return False
    return True


def probe_layout(dump: list[str], archive: Path, index: Path, *, threads: int) -> Mapping:
    """Choose how to map the run in ``archive`` from its first ``PROBE_SPOTS`` spots."""
    unpack = subprocess.Popen(
        [*dump, str(archive)], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
    )
    try:
        lines = list(itertools.islice(unpack.stdout, 8 * PROBE_SPOTS))
    finally:
        unpack.kill()
        unpack.wait()
    # A cut last pair must not shift the interleaving.
    head = b"".join(lines[: len(lines) // 8 * 8])
    if not interleaved_names(head):
        return Mapping(paired=False)
    for mapping in (Mapping(paired=True), Mapping(paired=True, local=True)):
        share = concordant_share(probe_summary(head, mapping, index, threads))
        if share is None or share >= PROBE_CONCORDANT:
            return mapping
    return Mapping(paired=False)


def probe_summary(fastq: bytes, mapping: Mapping, index: Path, threads: int) -> str:
    command = ["bowtie2", "-p", str(threads), "--no-unal", *(["--local"] * mapping.local)]
    command += ["-x", str(index), "--interleaved", "-"]
    done = subprocess.run(
        command, input=fastq, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=False
    )
    if done.returncode != 0:
        raise RuntimeError(f"bowtie2 probe exited with status {done.returncode}")
    return done.stderr.decode(errors="replace")


def index_bam(bam: Path, threads: int) -> None:
    subprocess.run(["samtools", "index", "-@", str(threads), str(bam)], check=True)


def stream_sample(args, provider, obj, placeholder: Path, gate: list[str]):
    # Opened once here, so an object that no longer matches the lock fails at once rather
    # than being retried as if it were a dropped connection (as `filter` does).
    opened = [provider.open_stream(obj)]
    return filter_cli.filter_sample(
        lambda start: opened.pop() if opened else provider.open_stream(obj, start),
        placeholder,
        size=obj.size,
        resumes=args.resumes,
        gate=gate,
        decompressor=filter_cli.decompressor_command(args.decompressor, args.threads),
    )


def stream_sra(
    args, provider, obj, sample: str, placeholder: Path, gate: list[str], mapping: Mapping
) -> tuple[filter_cli.FilterResult, Mapping]:
    """Stream the run through ``gate``. Under ``--layout auto`` the gate is rewritten, in
    place, once the archive is fetched and its first reads have been probed."""
    dump = [*filter_cli.DUMP_COMMAND, "--threads", str(args.threads)]
    chosen = [mapping]

    def fetch(path: Path) -> int:
        written = 0
        body = provider.open_stream(obj)
        try:
            with path.open("wb") as f:
                while chunk := body.read(filter_cli.CHUNK):
                    written += f.write(chunk)
        finally:
            body.close()
        if args.layout == "auto" and written == obj.size:
            chosen[0] = probe_layout(dump, path, args.index, threads=args.threads)
            print(f"{sample}: reads are mapped {chosen[0].name}", file=sys.stderr)
            gate[:] = map_command(
                args.index,
                args.out,
                threads=args.threads,
                min_mapq=args.min_mapq,
                paired=chosen[0].paired,
                local=chosen[0].local,
                summary=summary_path(args.out),
            )
        return written

    result = filter_cli.filter_sra(
        fetch,
        placeholder,
        gate=gate,
        workdir=placeholder.parent,
        name=sample,
        dump=dump,
        size=obj.size,
    )
    return result, chosen[0]


def build_index(references: list[Path], index: Path, *, threads: int = 4) -> None:
    """Write the bowtie2 index of ``references`` at prefix ``index``, and its ``.stb``.

    The first FASTA is the reference and the rest are competitor genomes that only catch
    reads that fit them better; every FASTA is its own bin."""
    for reference in references:
        if not reference.is_file():
            raise SystemExit(f"{reference}: no such file")
    index.parent.mkdir(parents=True, exist_ok=True)
    write_stb(references, stb_path(index))
    try:
        subprocess.run(
            [
                "bowtie2-build",
                "--threads",
                str(threads),
                ",".join(map(str, references)),
                str(index),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
        )
    except (FileNotFoundError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"bowtie2-build failed: {error}") from None


def bin_name(reference: Path) -> str:
    name = reference.name
    for suffix in FASTA_SUFFIXES:
        name = name.removesuffix(suffix)
    return name


def write_stb(references: list[Path], out: Path) -> None:
    """``scaffold<TAB>bin`` for every sequence of ``references``, the bin being each file's
    stem. The scaffold is the header's first word, which is the name bowtie2 gives the BAM."""
    rows = []
    bins = set()
    for reference in references:
        bin_ = bin_name(reference)
        if bin_ in bins:
            raise SystemExit(f"{reference}: bin {bin_} is named by two FASTAs")
        bins.add(bin_)
        opener = gzip.open if reference.suffix == ".gz" else open
        found = 0
        with opener(reference, "rt") as fasta:
            for line in fasta:
                if line.startswith(">"):
                    rows.append(f"{line[1:].split()[0]}\t{bin_}\n")
                    found += 1
        if not found:
            raise SystemExit(f"{reference}: no FASTA records")
    out.write_text("".join(rows))
