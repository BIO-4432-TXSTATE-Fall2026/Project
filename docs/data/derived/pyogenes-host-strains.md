# `pyogenes-host-strains.tsv`

Sixteen *Streptococcus pyogenes* SRA runs proposed as the per-host strains of the mixing
ladder's `per_host` arm ([`../../pipeline/ladder.md`](../../pipeline/ladder.md)): host *i*
takes one strain, a different one from every other host and from the shared-arm strains
SF370 (emm1) and M3B (emm3). Twelve are primary and four are spares, marked in `reason`.
Source and rebuild cost are in [`../README.md`](../README.md).

Rebuild by streaming the frozen SRA snapshot (2.3 GB, about ten minutes), then reading the
cache on every later run:

```sh
pixi run python scripts/propose_pyogenes_host_strains.py --cache <scratch>/pyogenes-rows.jsonl
```

## Shape

16 rows, one per run, sorted by run. Columns:

`run, sample, biosample, bioproject, strain, emm_type, platform, instrument, librarylayout,
read_length, spots, mbases, releasedate, reason`

- `strain` is the sample's `strain_sam`, else `isolate_sam`, else the sample name. Where the
  submitter gave only an accession or an emm type, that is what it holds.
- `emm_type` is `emm<N>`, read from the sample's `serotype_sam`, `emm_sam`, `strain_sam` or
  `isolate_sam`. Every proposed run has one.
- `read_length` is `avgspotlen / 2`: the metadata has no read length, and `avgspotlen` is the
  mean bases per spot, so for a paired run it is the two mates together.
- `spots` is read pairs, `mbases * 1e6 / avgspotlen`; `mbases` is whole megabases, so the
  estimate carries a few percent of error on small runs.
- `reason` starts `primary` or `spare` and notes depth and anything to watch.

## Selection rule

Candidates are rows of the snapshot (released before 2020-09-01) whose organism starts
`Streptococcus pyogenes`, with Illumina, `PAIRED`, `WGS`, `GENOMIC`, `s3` among the
datastore providers (so the `.sra` object is in `sra-pub-run-odp`), `read_length` at least
100 and 500,000 to 6,000,000 pairs. 21,893 runs qualify. emm1, emm3, SF370, M3B and any
organism name containing `M1` are dropped. One run per BioSample (the deepest), then one run
per emm type, preferring runs of at least 1M pairs, in a seeded shuffle (`--seed 1`) of runs
sorted by accession. Only 17 emm types are named in the metadata, 16 once emm1 and emm3 are
gone, so those 16 are the table. The upper depth bound keeps the streamed archives small:
the ladder needs at most about 500,000 pairs.

## Traps

- **Most strains are untyped.** 6,902 of the 7,000 candidates in the depth window name no
  emm type, so emm diversity limits the set, not depth. Most typed runs are one study,
  `PRJNA267770` (12 of 16 here), so the per-host strains share a submitter and a collection.
- **Eleven are 2x100 or 2x101.** That is the shortest read allowed; `alleles_max_read_length`
  trims every source to a common length anyway.
- **`SRR7184929` (emm28) is 0.64M pairs.** Above the 500,000 floor but below the preferred
  1M; it is a spare.
- **Lengths differ.** Runs are 2x100 to 2x250, as the clone runs are.
- **Depth is estimated.** Confirm `spots` against `reads_seen` in `filter-summary.tsv` once
  a run has been filtered; the ladder's `P` is that count.
