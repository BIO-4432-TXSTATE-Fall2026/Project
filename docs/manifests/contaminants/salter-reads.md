# `contaminants/salter-reads`

The 35 shotgun runs of Salter et al. (2014), `ERP006808`: a pure *Salmonella bongori*
culture diluted in steps and sequenced once per extraction kit, plus a water control. They
are the contaminant side's real reads, the second read source after HMP. Which run is which
kit and dilution step is in [`salter-runs.md`](../../data/derived/salter-runs.md); the paper
is [`salter-article.md`](salter-article.md).

```sh
pixi run new contaminants/salter-reads --dataset=sra \
  --accession=ERR588920 ...  # one --accession per run, ERR588920 to ERR588954, 35 in all
  "--description=Salter et al. (2014) shotgun runs, ERP006808: a diluted S. bongori \
culture in four extraction kits plus a water control; streamed through the locus filter, \
never stored"
pixi run sync manifests/contaminants/salter-reads.json --no-download
```

35 `.sra` objects, 488 MB in all (36 KB to 133 MB each), from the `sra-pub-run-odp` bucket,
dataset `sra`. **Listing only:** the pipeline's filter fetches one run at a time into its
task directory, unpacks it with `fasterq-dump --split-spot --stdout` straight into the
k-mer gate, and deletes the archive. See `docs/workflows/pipeline/README.md`.

## Used by

- `--filter_sra_specs=contaminants/salter-reads` makes one filter sample per run, named by
  the run accession.

## Traps

- **Do not sync without `--no-download`.** The reads are meant to be gated, not kept.
- **Sample is the run accession.** `ERR588920`, not the `ERS` sample or the kit alias; join
  to [`salter-runs.tsv`](../../data/derived/salter-runs.md) on `run`.
- **Mates share a name.** `fasterq-dump --split-spot` writes `@ERR588920.1/1` and
  `@ERR588920.1/2`, so `alleles` collapses a pair into one fragment as it does for HMP.
- ***S. bongori* is the sample, not the contaminant.** Every run is the same culture; the
  reference for it is [`reference/bongori`](../reference/bongori.md).
