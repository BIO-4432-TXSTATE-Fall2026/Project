# Exploratory TR comparison

`hmp_project entropy explore` compares tandem-repeat features and entropy between
contaminant-like and genuine loci. It is exploratory. It never feeds a claim, and no
protocol criterion reads it. The headline test is the ladder in [ladder.md](ladder.md).

## Why the comparison is unsound

- **The contaminant labels are not independent evidence.** They come from two sources.
  Simulated spike-ins are contaminants by construction: the label is how the data were made.
  The real Salter runs have 4 points in all (2 genera), too few to estimate anything.
- **Depth, genus and source are confounded with the label.** Contaminant rows come from
  kit genera at spike-in or Salter depths; genuine rows come from 17 HMP target genera at
  HMP depths. A feature that separates them may only separate the genera or the depths.
- **The panel comparison is genus composition.** The `panel` source compares the loci of the
  kit genera (5 genera, 11,003 loci calls) with those of the target genera (17 genera,
  9,274). It contains no reads, so any difference is a property of those genomes.
- **The isolate clones are not contaminants.** `isolate` rows (538, 5 genera) are real runs of
  single strains, a clonal source. They stand in for a contaminant label in the same tables
  and carry the same confounds.

Read every number below as a description of how the cohorts differ, not as a feature of
contamination. Each figure carries the subtitle "Exploratory; confounded by depth, genus
and source".

## Tables

Columns are listed in [ladder.md](ladder.md#contracts) and below.

- `explore-panel.tsv`: `locus_id, genus, role, class, rep_length, motif_length, purity,
  rep_over_motif, motif_gc, n_calls`. One row per panel locus and genus; 20,277 rows.
- `explore-points.tsv`: `source, class, by_construction, cohort, genus, locus_id, sample,
  depth, reads, modal_allele, rep_length, motif_length, purity, rep_over_motif, motif_gc,
  chao_shen_units, within_null, within_excess`, capped per cohort with a seed.
  `by_construction` is 1 for simulated spike-in rows.
- `explore-contrasts.tsv`: `source, feature, stratum, n_contaminant, n_genuine, n_genera_c,
  n_genera_g, auc, auc_lo, auc_hi`. `auc` is P(contaminant > genuine) for one feature.
  `stratum` is `all` or a tract-length bin; the bootstrap resamples genera, not loci.
- `explore-mi.tsv`: `source, class, feature_a, feature_b, nmi, n`, the normalised mutual
  information between two features, plus conditional rows for I(entropy; class | length
  bin). `NA` where a feature is constant.

Sources: `panel` (loci of the panel genomes), `hmp` (genuine HMP calls), `isolate` (real
single-strain runs), `salter` (real shallow reagent runs) and `spike` (simulated).

## Reading the figures

All five are built by `hmp_project figures` from these tables; the plotted values are in the
`.tsv` beside each figure.

### `explore-panel`

Empirical distributions of five features, kit loci against target loci. Repeat length, motif
length and repeat length over motif length overlap closely. Purity is 1 for every locus, so
it is a single line and cannot separate anything (its AUC is 0.5 in every source).

Motif GC is the one feature that separates them. In `explore-panel.tsv`, 63% of the kit loci
(6,960 of 11,003) have an all-GC motif, against 7% of the target loci (612 of 9,274). The contrast is AUC 0.88 (bootstrap 0.74
to 0.93; 5 and 17 genera) and it holds in each tract-length bin (0.87 to 0.88). That is the
GC content of the kit genera against the target genera. It reflects genus composition, not
contamination.

### `explore-auc`

`auc` from `explore-contrasts.tsv` by feature, one panel per source, one row per
tract-length bin. A value of 0.5 means no separation.

| Feature | `panel` | `spike` | `isolate` | `salter` (4 points) |
|---|---|---|---|---|
| `motif_gc` | 0.88 | 0.89 | 0.35 | 0.98 |
| `motif_length` | 0.40 | 0.39 | 0.56 | 0.23 |
| `rep_length` | 0.48 | 0.50 | 0.77 | 0.55 |
| `rep_over_motif` | 0.60 | 0.61 | 0.58 | 0.80 |
| `chao_shen_units` | NA | 0.49 | 0.51 | 0.49 |
| `within_excess` | NA | 0.52 | 0.48 | NA |
| `purity` | 0.50 | 0.50 | 0.50 | 0.50 |

(`all` stratum.) What to take from it:

- `motif_gc` separates in `panel`, `spike` and `salter` in the same direction, and the
  `spike` value (0.89) matches the panel value. The simulated spike-ins and the Salter runs
  carry kit-genus loci, so the same composition effect is the likely reason, not a second
  finding.
- `isolate` points the other way (0.35), but its interval (0.24 to 0.62) includes 0.5.
- The intervals of `isolate` `rep_length` (0.77, 0.40 to 0.79) are wide and cross 0.5 at the
  lower end. The `salter` rows rest on 4 points and have no meaning.
- Entropy (`chao_shen_units`) and `within_excess` sit at 0.5 (0.48 to 0.52) in every source
  that has them. They do not separate the classes.

### `explore-nmi`

Normalised mutual information between feature pairs, one heat map per source and class.

- Motif length and repeat length over motif length are the strongest pair: 0.66 in `panel`
  (all) and in `hmp`, 0.77 in `spike`. They are close to the same quantity.
- Repeat length against motif length is 0.32 in `panel` (0.52 for the genuine loci) and 0.37
  in `hmp`.
- Entropy against the class, given the length bin (the conditional rows in the table):
  `chao_shen_units` 0 in `isolate`, `salter` and `spike`; `within_excess` 0.004 in `isolate`
  and 0.053 in `spike`. Entropy carries no class information beyond tract length.
- Purity is constant, so its cells are `NA` (blank). So are the `chao_shen_units` cells. Empty
  panels are a class a source does not have. The `salter` panels show 1.00
  where 4 points make any pair look perfectly dependent.

### `explore-entropy-length` and `explore-entropy-allele`

Chao-Shen entropy in repeat units against repeat length (`-length`) or modal allele length
(`-allele`), one panel per source. Hexagons are point counts; the line is the stutter null.

- `hmp` (13,588 points, genuine): most points sit at zero entropy on the null, with a spread up
  to about 2.5 units at 12 to 60 bp.
- `isolate` (538 points): most points sit on the null; a smaller group reaches about 1.1
  units at 15 to 20 bp.
- `salter` (4 points): all at zero entropy.
- `spike` is drawn hatched, marking it as simulated and as a contaminant by construction.

The panels differ in depth, genus and sample size, so comparing their shapes says nothing
about contamination.

## What this is not

It is not a test of the method and gives no detection limit. The only labels that are true by
construction without being circular are the ladder's arms (see [ladder.md](ladder.md)), and
the within- against between-subject comparison.
