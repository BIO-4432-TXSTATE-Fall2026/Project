# `reference/pyogenes-strains`

16 Illumina whole-genome runs of *Streptococcus pyogenes*, one run per strain, each strain a
different emm type. They are the per-host strains of the real-read mixing ladder's `per_host`
arm ([`../../pipeline/ladder.md`](../../pipeline/ladder.md)): each host gets a different strain of
the species the shared arms spike with SF370 and M3B
([`isolate-clones.md`](isolate-clones.md)). Which run is which strain, and why each was chosen,
is in [`pyogenes-host-strains.md`](../../data/derived/pyogenes-host-strains.md).

```sh
pixi run new reference/pyogenes-strains --dataset=sra \
  --accession=ERR1433971 --accession=ERR1434285 --accession=SRR1659864 --accession=SRR1659868 \
  --accession=SRR1659873 --accession=SRR1659877 --accession=SRR1659878 --accession=SRR1659882 \
  --accession=SRR1659886 --accession=SRR1659900 --accession=SRR1659901 --accession=SRR1659902 \
  --accession=SRR1659907 --accession=SRR1659910 --accession=SRR7184929 --accession=SRR7947955 \
  "--description=One Illumina WGS run each of 16 S. pyogenes strains of distinct emm types \
(per-host strains of the mixing ladder), SRA; streamed through the locus filter, never stored"
pixi run sync manifests/reference/pyogenes-strains.json --no-download
```

16 `.sra` objects, 3.6 GB, recorded on 2026-12-03 with `--no-download`; the reads are streamed
through the locus filter on the cluster and never stored.

## Selection rule

From the frozen SRA metadata snapshot (`manifests/sra-metadata-freeze.json`, 09_01_2020):
Illumina, `PAIRED`, `WGS`, `GENOMIC` runs of *S. pyogenes* in `sra-pub-run-odp`, 0.5M to 6M
read pairs, one run per BioSample (the deepest), one BioSample per emm type, and no emm1 or
emm3 (the types of SF370 and M3B). The 12 primaries and 4 spares are marked in the derived
table. Approved by the user on 2026-12-03.

## Traps

- **One study dominates.** 12 of the 16 runs are NGAS isolates from `PRJNA267770`. Only 16
  emm types other than emm1 and emm3 are named in the snapshot's metadata, so emm diversity,
  not depth, limits the set.
- **Pair counts are estimates** from `mbases` and `avgspotlen`. The ladder's pool size `P` is
  each run's `reads_seen` in `filter-summary.tsv`, so check a run's depth there before using it.
- **Read lengths differ** (2x100 to 2x250); the filter trims to 100 bp, as for the other
  isolate runs.
- `SRR7184929` (emm28) has about 0.64M pairs, below the preferred 1M, so it is a spare.
