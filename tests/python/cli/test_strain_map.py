from __future__ import annotations

import argparse
import bz2
import gzip
import io
import random
import shutil
import stat
import tarfile
from pathlib import Path

import pytest

from hmp_project.cli import filter as filter_cli
from hmp_project.cli import strain_map
from hmp_project.manifest import open_dataset
from hmp_project.manifest.sync import sync

KEY = "HHS/HMQCP/SRS013950.tar.bz2"


def parse(*argv: str) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    strain_map.add_parser(parser.add_subparsers(dest="command"))
    return parser.parse_args(["strain-map", *argv])


def genome(path: Path, contigs: dict[str, int], seed: int = 1) -> Path:
    rng = random.Random(seed)
    lines = []
    for name, length in contigs.items():
        lines.append(f">{name} some description")
        sequence = "".join(rng.choice("ACGT") for _ in range(length))
        lines.extend(sequence[i : i + 70] for i in range(0, length, 70))
    path.write_text("\n".join(lines) + "\n")
    return path


def test_single_end_command_keeps_mapped_reads():
    gate = strain_map.map_command(
        Path("ref/idx"), Path("o/x.bam"), threads=3, min_mapq=0, paired=False
    )
    assert gate[:2] == ["bash", "-c"]
    script = gate[2]
    assert script.startswith("set -o pipefail; bowtie2 -p 3 --no-unal -x ref/idx -U -")
    assert "samtools view -u -q 0 -F 4 -" in script
    assert "-f 2" not in script
    assert "samtools sort -@ 3" in script
    assert "-o o/.x.bam.part" in script
    assert script.count(" | ") == 2


def test_paired_command_is_interleaved_and_proper_pairs_only():
    gate = strain_map.map_command(Path("idx"), Path("x.bam"), threads=2, min_mapq=20, paired=True)
    script = gate[2]
    assert "--interleaved -" in script
    assert "-q 20 -f 2 -F 4" in script


def test_paths_with_spaces_are_quoted():
    gate = strain_map.map_command(
        Path("my idx"), Path("a b/x.bam"), threads=1, min_mapq=0, paired=False
    )
    assert "-x 'my idx'" in gate[2]
    assert "'a b/.x.bam.part'" in gate[2]


def test_layout_follows_the_source():
    assert strain_map.resolve_layout("auto", "sra") is True
    assert strain_map.resolve_layout("auto", "hmp") is False
    assert strain_map.resolve_layout("single", "sra") is False
    assert strain_map.resolve_layout("paired", "hmp") is True


def test_defaults_and_flags():
    args = parse("--index", "idx", "--out", "x.bam")
    assert args.min_mapq == 0
    assert args.layout == "auto"
    assert args.handler is strain_map.run


def test_mapping_needs_a_source_and_an_output():
    with pytest.raises(SystemExit, match="needs SPEC"):
        strain_map.run(parse("--index", "idx"))


def test_stb_lists_every_contig_under_the_file_stem(tmp_path):
    ref = genome(tmp_path / "GCF_1.fna", {"NC_1.1": 300, "NZ_2.1": 150})
    strain_map.write_stb(ref, tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == "NC_1.1\tGCF_1\nNZ_2.1\tGCF_1\n"


def test_stb_reads_gzip(tmp_path):
    plain = genome(tmp_path / "plain.fna", {"c1": 100})
    gz = tmp_path / "GCF_9.fna.gz"
    gz.write_bytes(gzip.compress(plain.read_bytes()))
    strain_map.write_stb(gz, tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == "c1\tGCF_9\n"


def test_empty_reference_is_rejected(tmp_path):
    ref = tmp_path / "empty.fna"
    ref.write_text("")
    with pytest.raises(SystemExit, match="no FASTA records"):
        strain_map.build_index(ref, tmp_path / "idx")


def test_build_index_runs_bowtie2_build(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(strain_map.subprocess, "run", lambda cmd, **kw: calls.append(cmd))
    ref = genome(tmp_path / "ref.fna", {"c1": 200})
    strain_map.run(parse("--build-index", str(ref), "--index", str(tmp_path / "out/idx")))
    assert calls == [["bowtie2-build", "--threads", "4", str(ref), str(tmp_path / "out/idx")]]
    assert (tmp_path / "out/idx.stb").read_text() == "c1\tref\n"


def test_build_index_with_real_tools(tmp_path):
    if shutil.which("bowtie2-build") is None:
        pytest.skip("bowtie2-build is not installed")
    ref = genome(tmp_path / "ref.fna", {"c1": 2000, "c2": 500})
    strain_map.run(parse("--build-index", str(ref), "--index", str(tmp_path / "idx")))
    assert (tmp_path / "idx.1.bt2").exists()
    assert (tmp_path / "idx.rev.1.bt2").exists()
    assert (tmp_path / "idx.stb").read_text() == "c1\tref\nc2\tref\n"


# A stand-in for the mapping tools, so the stream, the pipe and the output handling run for
# real without bowtie2: the "mapper" passes the reads on, `view` keeps them, `sort` writes
# them to its -o file and `index` touches the .bai.
SHIM = """#!/bin/bash
case "$(basename "$0")" in
  bowtie2) cat ;;
  samtools)
    case "$1" in
      view) cat ;;
      sort) while [ $# -gt 0 ]; do [ "$1" = -o ] && out="$2"; shift; done; cat > "$out" ;;
      index) touch "${@: -1}.bai" ;;
    esac ;;
esac
"""


@pytest.fixture
def shims(tmp_path, monkeypatch):
    bin_dir = tmp_path / "shims"
    bin_dir.mkdir()
    for name in ("bowtie2", "samtools"):
        script = bin_dir / name
        script.write_text(SHIM)
        script.chmod(script.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}:/usr/bin:/bin")


def fastq(mate: str, n: int) -> bytes:
    suffix = "" if mate == "singleton" else f"/{mate}"
    return b"".join(f"@r{i}{suffix}\nACGTACGTAC\n+\nIIIIIIIIII\n".encode() for i in range(n))


def tarball(members: list[tuple[str, bytes]]) -> bytes:
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w") as tar:
        for name, data in members:
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return bz2.compress(buffer.getvalue())


@pytest.fixture
def sample(tmp_path, make_provider, write_spec, monkeypatch):
    members = [
        ("SRS013950/SRS013950.2.fastq", fastq("2", 4)),
        ("SRS013950/SRS013950.1.fastq", fastq("1", 4)),
        ("SRS013950/SRS013950.singleton.fastq", fastq("singleton", 2)),
    ]
    provider = make_provider({KEY: tarball(members)})
    spec = write_spec()
    sync(spec, tmp_path / "data", provider=provider, download=False)
    monkeypatch.setattr(filter_cli, "open_dataset", lambda spec: open_dataset(spec, provider))
    return spec, members


def test_a_sample_streams_through_the_mapper_into_an_indexed_bam(tmp_path, shims, sample, capsys):
    if shutil.which("bzip2") is None:
        pytest.skip("bzip2 is not installed")
    spec, members = sample
    out = tmp_path / "out" / "SRS013950.bam"
    strain_map.run(
        parse(
            str(spec.path),
            "--source",
            KEY,
            "--index",
            "idx",
            "--out",
            str(out),
            "--decompressor",
            "bzip2",
        )
    )
    assert out.read_bytes() == b"".join(data for _, data in members)
    assert Path(f"{out}.bai").exists()
    assert not list(out.parent.glob(".*"))
    assert "streamed 10 reads" in capsys.readouterr().out


def test_a_failing_stage_leaves_no_bam(tmp_path, shims, sample):
    if shutil.which("bzip2") is None:
        pytest.skip("bzip2 is not installed")
    spec, _ = sample
    (tmp_path / "shims" / "bowtie2").write_text("#!/bin/bash\ncat > /dev/null\nexit 3\n")
    out = tmp_path / "out" / "x.bam"
    with pytest.raises(SystemExit):
        strain_map.run(
            parse(
                str(spec.path),
                "--source",
                KEY,
                "--index",
                "idx",
                "--out",
                str(out),
                "--decompressor",
                "bzip2",
            )
        )
    assert not out.exists()
    assert not list(out.parent.glob(".*"))
