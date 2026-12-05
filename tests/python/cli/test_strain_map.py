from __future__ import annotations

import argparse
import bz2
import gzip
import io
import json
import random
import shutil
import stat
import tarfile
from pathlib import Path

import pytest

from hmp_project.cli import filter as filter_cli
from hmp_project.cli import strain_map
from hmp_project.manifest import Spec, open_dataset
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
    strain_map.write_stb([ref], tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == "NC_1.1\tGCF_1\nNZ_2.1\tGCF_1\n"


def test_stb_reads_gzip(tmp_path):
    plain = genome(tmp_path / "plain.fna", {"c1": 100})
    gz = tmp_path / "GCF_9.fna.gz"
    gz.write_bytes(gzip.compress(plain.read_bytes()))
    strain_map.write_stb([gz], tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == "c1\tGCF_9\n"


def test_stb_gives_each_genome_its_own_bin(tmp_path):
    ref = genome(tmp_path / "GCF_1.fna", {"NC_1.1": 300})
    other = genome(tmp_path / "GCF_2.fna", {"NC_2.1": 200, "NZ_3.1": 100})
    strain_map.write_stb([ref, other], tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == ("NC_1.1\tGCF_1\nNC_2.1\tGCF_2\nNZ_3.1\tGCF_2\n")


def test_stb_with_one_genome_is_the_single_bin_file(tmp_path):
    ref = genome(tmp_path / "GCF_1.fna", {"a": 100, "b": 100})
    strain_map.write_stb([ref], tmp_path / "idx.stb")
    assert (tmp_path / "idx.stb").read_text() == "a\tGCF_1\nb\tGCF_1\n"


def test_stb_rejects_two_fastas_with_one_bin_name(tmp_path):
    (tmp_path / "x").mkdir()
    one = genome(tmp_path / "GCF_1.fna", {"a": 100})
    two = genome(tmp_path / "x/GCF_1.fna", {"b": 100})
    with pytest.raises(SystemExit, match="two FASTAs"):
        strain_map.write_stb([one, two], tmp_path / "idx.stb")


def test_build_index_passes_every_genome_to_bowtie2_build(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(strain_map.subprocess, "run", lambda cmd, **kw: calls.append(cmd))
    ref = genome(tmp_path / "ref.fna", {"c1": 200})
    other = genome(tmp_path / "other.fna", {"d1": 200})
    strain_map.run(
        parse("--build-index", str(ref), str(other), "--index", str(tmp_path / "out/idx"))
    )
    assert calls == [
        ["bowtie2-build", "--threads", "4", f"{ref},{other}", str(tmp_path / "out/idx")]
    ]
    assert (tmp_path / "out/idx.stb").read_text() == "c1\tref\nd1\tother\n"


def test_empty_reference_is_rejected(tmp_path):
    ref = tmp_path / "empty.fna"
    ref.write_text("")
    with pytest.raises(SystemExit, match="no FASTA records"):
        strain_map.build_index([ref], tmp_path / "idx")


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


def test_the_scratch_sits_next_to_the_output_not_in_tmp(tmp_path, shims, sample, monkeypatch):
    if shutil.which("bzip2") is None:
        pytest.skip("bzip2 is not installed")
    spec, _ = sample
    out = tmp_path / "out" / "SRS013950.bam"
    made = []
    real = strain_map.tempfile.TemporaryDirectory

    def recording(*args, **kwargs):
        made.append(kwargs.get("dir"))
        return real(*args, **kwargs)

    monkeypatch.setattr(strain_map.tempfile, "TemporaryDirectory", recording)
    strain_map.run(
        parse(str(spec.path), "--source", KEY, "--index", "idx", "--out", str(out),
              "--decompressor", "bzip2")
    )  # fmt: skip
    assert made == [out.parent]
    assert not list(out.parent.glob("strain-map-*"))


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


def summary(pairs: int, concordant: int, discordant: int, lone_mates: int) -> str:
    """The stderr bowtie2 prints for a paired run, from the counts that matter."""
    rest = pairs - concordant
    unaligned = rest - discordant
    return f"""{pairs} reads; of these:
  {pairs} (100.00%) were paired; of these:
    {rest} (0.00%) aligned concordantly 0 times
    {concordant} (0.00%) aligned concordantly exactly 1 time
    0 (0.00%) aligned concordantly >1 times
    ----
    {rest} pairs aligned concordantly 0 times; of these:
      {discordant} (0.00%) aligned discordantly 1 time
    ----
    {unaligned} pairs aligned 0 times concordantly or discordantly; of these:
      {2 * unaligned} mates make up the pairs; of these:
        {2 * unaligned - lone_mates} (0.00%) aligned 0 times
        {lone_mates} (0.00%) aligned exactly 1 time
        0 (0.00%) aligned >1 times
50.00% overall alignment rate
"""


def test_concordant_share_is_of_the_pairs_that_aligned_at_all():
    assert strain_map.concordant_share(summary(1000, 900, 20, 40)) == pytest.approx(900 / 940)
    # SRR1659901's pattern: mates align alone, almost never together.
    assert strain_map.concordant_share(summary(100000, 170, 100, 72000)) < 0.01
    # DRR035018's pattern: single-end reads paired at random align "discordantly".
    assert strain_map.concordant_share(summary(622831, 41, 469972, 100000)) < 0.001
    # A host sample with almost no strain reads is not judged.
    assert strain_map.concordant_share(summary(100000, 2, 1, 4)) is None
    assert strain_map.concordant_share("") is None


def spots(names: list[str]) -> bytes:
    return b"".join(f"@{name} 1 length=10\nACGTACGTAC\n+\nIIIIIIIIII\n".encode() for name in names)


PAIRED = spots([f"RUN.{n}/{mate}" for n in range(1, 4) for mate in (1, 2)])
# fasterq-dump --split-spot on a single-end run: one read per spot, each named /1.
SINGLE_END = spots([f"DRR035018.{n}/1" for n in range(1, 7)])


def test_names_tell_pairs_from_single_end_reads():
    assert strain_map.interleaved_names(PAIRED)
    assert not strain_map.interleaved_names(SINGLE_END)
    assert not strain_map.interleaved_names(b"")
    # Mates shifted by one record are not pairs.
    assert not strain_map.interleaved_names(spots(["R.1/1", "R.2/2", "R.3/1", "R.3/2"]))


def test_a_pair_mapping_without_concordant_pairs_fails_loudly(tmp_path):
    log = tmp_path / "log"
    log.write_text(summary(100000, 170, 100, 72000))
    with pytest.raises(RuntimeError, match="not proper mates"):
        strain_map.check_pairing(strain_map.Mapping(paired=True), log)
    # Single-ended mapping has no pairs to check, and a good pair mapping passes.
    strain_map.check_pairing(strain_map.Mapping(paired=False), log)
    log.write_text(summary(100000, 90000, 100, 2000))
    strain_map.check_pairing(strain_map.Mapping(paired=True), log)


def test_the_gate_keeps_bowtie2_s_summary(tmp_path):
    log = tmp_path / "log"
    gate = strain_map.map_command(
        Path("idx"), Path("x.bam"), threads=1, min_mapq=0, paired=True, local=True, summary=log
    )
    assert "--no-unal --local -x idx --interleaved -" in gate[2]
    assert f"2> {log}" in gate[2]
    assert gate[2].endswith(f"status=$?; cat {log} >&2; exit $status")


def bowtie2_printing(text: str) -> str:
    """A stand-in for bowtie2 that discards the reads and prints ``text`` to stderr."""
    return f"#!/bin/bash\ncat > /dev/null\ncat >&2 <<'OUT'\n{text}OUT\n"


# Over a probe of mispaired reads: end to end, no pair aligns concordantly; with --local,
# they do.
MIS_SPLIT_BOWTIE2 = f"""#!/bin/bash
cat > /dev/null
case " $* " in
  *" --local "*) cat >&2 <<'OUT'
{summary(1000, 700, 50, 100)}OUT
;;
  *) cat >&2 <<'OUT'
{summary(1000, 3, 10, 1500)}OUT
;;
esac
"""

FAKE_DUMP = ["sh", "-c", 'for a; do :; done; cat "$a"', "sh"]


@pytest.fixture
def archive(tmp_path, monkeypatch):
    bin_dir = tmp_path / "shims"
    bin_dir.mkdir()
    script = bin_dir / "bowtie2"
    script.write_text(MIS_SPLIT_BOWTIE2)
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bin_dir}:/usr/bin:/bin")
    path = tmp_path / "run.sra"
    path.write_bytes(PAIRED)
    return path


def probe(archive: Path):
    return strain_map.probe_layout(FAKE_DUMP, archive, Path("idx"), threads=1)


def test_probe_maps_single_end_runs_unpaired(archive):
    archive.write_bytes(SINGLE_END)
    assert probe(archive) == strain_map.Mapping(paired=False)


def test_probe_falls_back_to_local_pairs_for_mis_split_reads(archive):
    # SRR1659901's 151 + 51 base mates: named as pairs, but concordant only when the first
    # mate's foreign 50 bases are soft-clipped.
    assert probe(archive) == strain_map.Mapping(paired=True, local=True)


def test_probe_keeps_end_to_end_pairs_that_align(archive):
    (archive.parent / "shims" / "bowtie2").write_text(bowtie2_printing(summary(1000, 900, 20, 40)))
    assert probe(archive) == strain_map.Mapping(paired=True)


def test_probe_gives_up_on_pairs_that_never_align_concordantly(archive):
    (archive.parent / "shims" / "bowtie2").write_text(bowtie2_printing(summary(1000, 3, 10, 1500)))
    assert probe(archive) == strain_map.Mapping(paired=False)


RUN_KEY = "sra/DRR035018/DRR035018"


@pytest.fixture
def run_spec(tmp_path, make_provider, monkeypatch):
    def make(reads: bytes) -> Spec:
        provider = make_provider({RUN_KEY: reads})
        path = tmp_path / "manifests" / "isolates.json"
        path.parent.mkdir(parents=True)
        path.write_text(json.dumps({"dataset": "sra", "accessions": ["DRR035018"]}))
        spec = Spec.load(path)
        sync(spec, tmp_path / "data", provider=provider, download=False)
        monkeypatch.setattr(filter_cli, "open_dataset", lambda spec: open_dataset(spec, provider))
        monkeypatch.setattr(filter_cli, "DUMP_COMMAND", FAKE_DUMP)
        return spec

    return make


def test_an_sra_run_of_single_end_reads_is_mapped_unpaired(tmp_path, shims, run_spec, capsys):
    spec = run_spec(SINGLE_END)
    # Record how bowtie2 is called, and pass the reads on.
    calls = tmp_path / "calls"
    (tmp_path / "shims" / "bowtie2").write_text(f'#!/bin/bash\necho "$@" >> {calls}\ncat\n')
    out = tmp_path / "out" / "DRR035018.bam"
    strain_map.run(parse(str(spec.path), "--source", RUN_KEY, "--index", "idx", "--out", str(out)))
    assert calls.read_text().splitlines()[-1] == "-p 4 --no-unal -x idx -U -"
    assert out.read_bytes() == SINGLE_END
    assert "(single)" in capsys.readouterr().out
    assert not list(out.parent.glob(".*"))


def test_an_sra_pair_mapping_without_concordant_pairs_leaves_no_bam(tmp_path, shims, run_spec):
    spec = run_spec(PAIRED)
    (tmp_path / "shims" / "bowtie2").write_text(bowtie2_printing(summary(100000, 170, 100, 72000)))
    out = tmp_path / "out" / "DRR035018.bam"
    argv = [str(spec.path), "--source", RUN_KEY, "--index", "idx", "--out", str(out)]
    with pytest.raises(SystemExit, match="not proper mates"):
        strain_map.run(parse(*argv, "--layout", "paired"))
    assert not out.exists()
    assert not list(out.parent.glob(".*"))
