# `hmp/stool-confirmation`

The confirmation samples of `hmp/stool`: the stool samples the premise gate does not
read, held back for a later confirmation.
Of the 139 samples of [`stool.md`](stool.md), `round(0.3 * n)` are discovery, drawn
with `numpy.random.default_rng(1).choice(sorted_ids, size=k, replace=False)` over the sorted
sample IDs; the rest are confirmation. **Listing only:** reads are streamed, never stored.

```sh
pixi run new hmp/stool-confirmation --dataset=hmp --prefix=HHS/HMASM/WGS/stool \
  $(pixi run python -m hmp_project split manifests/hmp/stool.lock.json --part confirmation \
    | sed 's/.*/--include=&.tar.bz2/') \
  --description="HMP1 WGS reads, stool, confirmation samples of the pre-registered split (seed 1, 30% of sorted sample IDs); listing only, reads are streamed"
pixi run sync manifests/hmp/stool-confirmation.json --no-download
```

97 samples, one `SRS*.tar.bz2` each, 685.1 GB; listed 2026-12-01. Each sample has its own
`--include`, so the spec holds exactly the IDs `hmp_project split` prints.

## Used by

- The `filter` part, through `--filter_body_sites`: `samples.tsv` records the site as
  `stool`, the spec name without its `-confirmation` suffix.

## Traps

Those of [`stool.md`](stool.md): never sync without `--no-download`, mates by suffix,
60-100 bp reads, several runs per sample.
