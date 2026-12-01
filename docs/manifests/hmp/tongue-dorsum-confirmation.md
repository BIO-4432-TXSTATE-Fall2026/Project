# `hmp/tongue-dorsum-confirmation`

The confirmation samples of `hmp/tongue-dorsum`: the tongue dorsum samples the premise gate does not
read, held back for a later confirmation. The filter part refuses these samples, from this lock or `hmp/tongue-dorsum`, unless
`--filter_confirmation true`.
Of the 128 samples of [`tongue-dorsum.md`](tongue-dorsum.md), those of 30% of the subjects are discovery, drawn
by subject over both body sites with `numpy.random.default_rng(1)` in two strata (subjects with
2 or more samples at one site, then the rest), as the docstring of `hmp_project split` states
exactly; the other subjects' samples are confirmation. Subjects come from
[`hmp/subjects`](subjects.md). **Listing only:** reads are streamed, never stored.

```sh
pixi run new hmp/tongue-dorsum-confirmation --dataset=hmp --prefix=HHS/HMASM/WGS/tongue_dorsum \
  $(pixi run python -m hmp_project split manifests/hmp/stool.lock.json \
      manifests/hmp/tongue-dorsum.lock.json --site tongue-dorsum --part confirmation 2>/dev/null \
    | sed 's/.*/--include=&.tar.bz2/') \
  --description="HMP1 WGS reads, tongue dorsum, confirmation samples of the pre-registered subject split (seed 1, 30% of subjects in two strata); listing only, reads are streamed"
pixi run sync manifests/hmp/tongue-dorsum-confirmation.json --no-download
```

90 samples, one `SRS*.tar.bz2` each, 536.0 GB; listed 2026-12-01. Each sample has its own
`--include`, so the spec holds exactly the IDs `hmp_project split` prints.

## Used by

- The `filter` part, through `--filter_body_sites`: `samples.tsv` records the site as
  `tongue-dorsum`, the spec name without its `-confirmation` suffix.

## Traps

Those of [`stool.md`](stool.md): never sync without `--no-download`, mates by suffix,
60-100 bp reads, several runs per sample.
