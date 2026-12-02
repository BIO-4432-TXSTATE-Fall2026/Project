# `clone-runs.tsv`

Run-level SRA metadata for the 41 runs of [`reference/isolate-clones`](../../manifests/reference/isolate-clones.md):
which strain each run sequenced, and the cohort label the entropy stage groups it by.
Source and rebuild cost are in [`../README.md`](../README.md).

Rebuild with the preprocessing stage, or with the command line:

```sh
pixi run extract manifests/sra-metadata-freeze.json \
  --from-lock manifests/reference/isolate-clones.lock.json --profile clone \
  --out data/derived/clone-runs.tsv
```

## Shape

41 rows, one per run, 16 columns. The first 13 are the columns of
[`hmp-sra-runs.md`](hmp-sra-runs.md); the last three are what this table adds.

| Column | Is |
| ------ | -- |
| `organism` | the SRA organism name, kept beside the strain it was parsed into |
| `strain` | the sample's `strain_sam`, or the words after the binomial in `organism` when it is missing |
| `clone` | `<Genus initial><species epithet>-<strain>`, the strain's letters and digits upper-cased: `Spyogenes-SF370`, `Spyogenes-M3B`, `Spneumoniae-TIGR4`, `Pgingivalis-W50` |

Submitters spell one strain several ways (`M3-b`, `Tigr4`), so `strain` is the raw value and
`clone` is the normalised one; group by `clone`.
