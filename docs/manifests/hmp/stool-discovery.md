# `hmp/stool-discovery`

The discovery samples of `hmp/stool`: the only stool samples the premise gate reads
([premise.md](../../pipeline/premise.md)).
Of the 139 samples of [`stool.md`](stool.md), `round(0.3 * n)` are discovery, drawn
with `numpy.random.default_rng(1).choice(sorted_ids, size=k, replace=False)` over the sorted
sample IDs; the rest are confirmation. **Listing only:** reads are streamed, never stored.

```sh
pixi run new hmp/stool-discovery --dataset=hmp --prefix=HHS/HMASM/WGS/stool \
  $(pixi run python -m hmp_project split manifests/hmp/stool.lock.json --part discovery \
    | sed 's/.*/--include=&.tar.bz2/') \
  --description="HMP1 WGS reads, stool, discovery samples of the pre-registered split (seed 1, 30% of sorted sample IDs); listing only, reads are streamed"
pixi run sync manifests/hmp/stool-discovery.json --no-download
```

42 samples, one `SRS*.tar.bz2` each, 313.0 GB; listed 2026-12-01. Each sample has its own
`--include`, so the spec holds exactly the IDs `hmp_project split` prints.

## Used by

- The `filter` part, through `--filter_body_sites`: `samples.tsv` records the site as
  `stool`, the spec name without its `-discovery` suffix.

## Traps

Those of [`stool.md`](stool.md): never sync without `--no-download`, mates by suffix,
60-100 bp reads, several runs per sample.
