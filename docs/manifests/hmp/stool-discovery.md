# `hmp/stool-discovery`

The discovery samples of `hmp/stool`: the only stool samples the premise gate reads
([premise.md](../../pipeline/premise.md)).
Of the 139 samples of [`stool.md`](stool.md), those of 30% of the subjects are discovery, drawn
by subject over both body sites with `numpy.random.default_rng(1)` in two strata (subjects with
2 or more samples at one site, then the rest), as the docstring of `hmp_project split` states
exactly; the other subjects' samples are confirmation. Subjects come from
[`hmp/subjects`](subjects.md). **Listing only:** reads are streamed, never stored.

```sh
pixi run new hmp/stool-discovery --dataset=hmp --prefix=HHS/HMASM/WGS/stool \
  $(pixi run python -m hmp_project split manifests/hmp/stool.lock.json \
      manifests/hmp/tongue-dorsum.lock.json --site stool --part discovery 2>/dev/null \
    | sed 's/.*/--include=&.tar.bz2/') \
  --description="HMP1 WGS reads, stool, discovery samples of the pre-registered subject split (seed 1, 30% of subjects in two strata); listing only, reads are streamed"
pixi run sync manifests/hmp/stool-discovery.json --no-download
```

41 samples, one `SRS*.tar.bz2` each, 299.2 GB; listed 2026-12-01. Each sample has its own
`--include`, so the spec holds exactly the IDs `hmp_project split` prints.

## Used by

- The `filter` part, through `--filter_body_sites`: `samples.tsv` records the site as
  `stool`, the spec name without its `-discovery` suffix.

## Traps

Those of [`stool.md`](stool.md): never sync without `--no-download`, mates by suffix,
60-100 bp reads, several runs per sample.
