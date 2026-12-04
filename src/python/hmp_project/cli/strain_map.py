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

**Layout.** An SRA run is unpacked by ``fasterq-dump --split-spot``, which writes the two
mates of a spot one after the other, so it is mapped as interleaved pairs and only proper
pairs (``-f 2``) are kept. An HMP sample is a tarball whose members (``.1``, ``.2``,
``.singleton``) arrive one after the other, so the two mates cannot be fed to the mapper
in step without buffering a member on disk; every mate is mapped single-ended instead and
only mapped reads (``-F 4``) are kept. ``--layout`` overrides the choice by source.

**Reference.** One complete *S. pyogenes* genome that is not an arm strain (not SF370, not
M3B), built with ``--build-index REF.fna``: a bowtie2 index at ``--index`` and the
``--index``.stb scaffold-to-bin file inStrain reads (``scaffold<TAB>bin``, one row per
contig, the bin being the FASTA's file stem). The pilot's reference is NGAS322,
``GCF_001267805.1``, a RefSeq complete genome in ``reference/strains``.

``--min-mapq`` defaults to 0: inStrain applies its own read filters later.
"""

from __future__ import annotations

import argparse
import gzip
import shlex
import subprocess
import tempfile
from pathlib import Path

from hmp_project.cli import filter as filter_cli
from hmp_project.manifest import Spec

LAYOUTS = ("auto", "paired", "single")
FASTA_SUFFIXES = (".gz", ".fna", ".fasta", ".fa")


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
        help="auto: interleaved pairs for an SRA run, single-ended for an HMP sample",
    )
    parser.add_argument("--decompressor", choices=("lbzip2", "bzip2"), default="lbzip2")
    parser.add_argument(
        "--build-index",
        type=Path,
        metavar="REF.fna",
        help="write the bowtie2 index at --index and its .stb instead of mapping",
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
    paired = resolve_layout(args.layout, spec.dataset)
    gate = map_command(
        args.index, args.out, threads=args.threads, min_mapq=args.min_mapq, paired=paired
    )
    provider = filter_cli.open_dataset(spec).provider
    args.out.parent.mkdir(parents=True, exist_ok=True)
    partial = partial_path(args.out)
    partial_index = Path(f"{partial}.bai")
    # The mapper's stdout is empty -- the BAM goes to its own file -- so the stream's FASTQ
    # writer receives no reads; its output file is a placeholder that is thrown away.
    with tempfile.TemporaryDirectory(prefix="strain-map-") as scratch:
        placeholder = Path(scratch) / f"{sample}.fastq.gz"
        try:
            if spec.dataset == "sra":
                result = stream_sra(args, provider, obj, sample, placeholder, gate)
            else:
                result = stream_sample(args, provider, obj, placeholder, gate)
            index_bam(partial, args.threads)
        except (RuntimeError, OSError, subprocess.CalledProcessError) as error:
            partial.unlink(missing_ok=True)
            partial_index.unlink(missing_ok=True)
            raise SystemExit(f"{sample}: {error}") from None
    partial_index.replace(Path(f"{args.out}.bai"))
    partial.replace(args.out)
    print(f"{sample}: streamed {result.seen} reads, mapped reads in {args.out}")


def resolve_layout(layout: str, dataset: str) -> bool:
    """Whether the reads are interleaved pairs."""
    if layout == "auto":
        return dataset == "sra"
    return layout == "paired"


def stb_path(index: Path) -> Path:
    return Path(f"{index}.stb")


def partial_path(out: Path) -> Path:
    return out.with_name(f".{out.name}.part")


def map_command(index: Path, out: Path, *, threads: int, min_mapq: int, paired: bool) -> list[str]:
    """The gate: a ``bash -c`` that reads FASTQ on stdin and writes the sorted BAM of mapped
    reads to ``out``'s partial file. ``pipefail`` makes any tool's failure the gate's."""
    partial = str(partial_path(out))
    reads = ["--interleaved", "-"] if paired else ["-U", "-"]
    # -f 2 keeps proper pairs only, which also drops pairs with an unmapped mate; inStrain
    # would discard unpaired alignments of paired reads in any case.
    keep = ["-f", "2", "-F", "4"] if paired else ["-F", "4"]
    mapper = ["bowtie2", "-p", str(threads), "--no-unal", "-x", str(index), *reads]
    view = ["samtools", "view", "-u", "-q", str(min_mapq), *keep, "-"]
    sort = ["samtools", "sort", "-@", str(threads), "-T", partial, "-O", "bam", "-o", partial, "-"]
    pipeline = " | ".join(shlex.join(part) for part in (mapper, view, sort))
    return ["bash", "-c", f"set -o pipefail; {pipeline}"]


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


def stream_sra(args, provider, obj, sample: str, placeholder: Path, gate: list[str]):
    def fetch(path: Path) -> int:
        written = 0
        body = provider.open_stream(obj)
        try:
            with path.open("wb") as f:
                while chunk := body.read(filter_cli.CHUNK):
                    written += f.write(chunk)
        finally:
            body.close()
        return written

    return filter_cli.filter_sra(
        fetch,
        placeholder,
        gate=gate,
        workdir=placeholder.parent,
        name=sample,
        dump=[*filter_cli.DUMP_COMMAND, "--threads", str(args.threads)],
        size=obj.size,
    )


def build_index(reference: Path, index: Path, *, threads: int = 4) -> None:
    """Write the bowtie2 index of ``reference`` at prefix ``index``, and its ``.stb``."""
    if not reference.is_file():
        raise SystemExit(f"{reference}: no such file")
    index.parent.mkdir(parents=True, exist_ok=True)
    write_stb(reference, stb_path(index))
    try:
        subprocess.run(
            ["bowtie2-build", "--threads", str(threads), str(reference), str(index)],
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


def write_stb(reference: Path, out: Path) -> None:
    """``scaffold<TAB>bin`` for every sequence of ``reference``, the bin being its file stem.
    The scaffold is the header's first word, which is the name bowtie2 gives the BAM."""
    opener = gzip.open if reference.suffix == ".gz" else open
    bin_ = bin_name(reference)
    rows = []
    with opener(reference, "rt") as fasta:
        for line in fasta:
            if line.startswith(">"):
                rows.append(f"{line[1:].split()[0]}\t{bin_}\n")
    if not rows:
        raise SystemExit(f"{reference}: no FASTA records")
    out.write_text("".join(rows))
