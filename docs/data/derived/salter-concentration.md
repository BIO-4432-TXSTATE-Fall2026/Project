# `salter-concentration.tsv`

How much template each run of the Salter et al. (2014) shotgun dilution series started
from, as a number a contaminant-detection model can take as a concentration. It joins to
[`salter-runs.tsv`](salter-runs.md) on `run`. Source and rebuild cost are in
[`../README.md`](../README.md); this page is about what the numbers are and are not.

Rebuild with the CLI, never by hand, after syncing `contaminants/salter-article`:

```sh
pixi run extract manifests/contaminants/salter-article.json --profile salter-concentration
```

## Shape

23 rows, one per run, 7 columns. It is read from Table S1b of the article's additional
file (`12915_2014_87_MOESM1_ESM.docx`), the shotgun series; Table S1a, the 16S amplicon
series under a different accession, is skipped.

| Column | Is |
| ------ | -- |
| `run`, `sample` | `ERR` and `ERS` accessions, as in `salter-runs.tsv` |
| `alias` | the sample name Table S1b gives, `<KIT>_<step>` or `Water` |
| `kit`, `dilution_step` | `alias` split at its last underscore, as in `salter-runs.tsv` |
| `dilution_number` | times the culture was diluted ten-fold; 0 is the original culture |
| `input_cells` | cells entering the extraction, `10^(8 - dilution_number)` |

## `input_cells` is a proxy

The article reports no DNA concentration for the shotgun runs. Its only quantity is the
design: a pure *S. bongori* culture of "approximately 10^8 cells" as extraction input,
diluted ten-fold at each step, so the fourth dilution is "around 10^4 cells". The column
is that design written as a number. It is exact to the paper's order of magnitude and no
better: the 10^8 is itself rounded from an OD600 of 1.62, and the table says nothing about
extraction efficiency, which differs by kit. The only measured quantity in the paper, qPCR
16S copy number, is a plot (Figure 2) for one kit and the 16S series, not a table.

Treat it as an ordinal axis that happens to be on a log scale. Comparing kits on it
compares their dilution designs, not their yields.

## Two traps

**Step is not dilution.** `dilution_step` is the number in the alias and is one more than
`dilution_number`: `CAMBIO_1` is the undiluted culture. Using the step as the exponent
puts every run one decade too low.

**Runs without a dilution have no cells.** Table S1b lists steps 1 to 6 for three kits,
1 to 4 for `PSP_PLUS`, and the water control, which is 23 of the 35 runs in
`salter-runs.tsv`. The other twelve, steps 7 to 10 of the three ten-step kits, are not in
the table, so they are not in this file. The water control is kept as a row with an empty
kit, step, and `input_cells`, not a zero, so that taking a logarithm fails visibly rather
than quietly.
