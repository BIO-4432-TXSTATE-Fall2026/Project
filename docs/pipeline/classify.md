# Contaminant classifier

The classify stage scores each cohort and locus for how contaminant-like its allele
distribution is, from the entropy stage's tables, and compares the result with the `decontam`
frequency baseline and with Gihawi's labels. The library is `src/python/hmp_project/classify/`;
its settings are in `params.py` and are repeated as `classify_*` params in `nextflow.config`,
which a test keeps equal. The decontam baseline is `src/R/decontam/frequency.R`.

## Pre-registration

The settings, rules and comparisons below were fixed in the code before any classifier output
from a run with the final spike depths was seen. The values are those of `params.py`; the
rules are those of the library and CLI as committed at the SHA recorded at the end.

| Param | Nextflow param | Value | Meaning |
|---|---|---|---|
| `SEED` | `classify_seed` | 1 | seed of the boosting subsample, isolation forest, bootstrap and stutter null |
| `MIN_ROWS_PER_CLASS` | `classify_min_rows_per_class` | 50 | training rows each class needs for boosting to be the headline |
| `MIN_GENERA_PER_CLASS` | `classify_min_genera_per_class` | 3 | genera each class needs for boosting to be the headline |
| `N_BOOT` | `classify_n_boot` | 1000 | bootstrap resamples of genera for the AUROC and AUPRC intervals |
| `N_SIM` | `classify_n_sim` | 200 | clones per stutter-null cell for `within_excess` |
| `DECONTAM_THRESHOLD` | `classify_decontam_threshold` | 0.1 | `decontam::isContaminant` threshold (its default) |

`GB_PARAMS` are the LightGBM settings: shallow trees and few rounds because there are few
genera, with no tuning. They are in `params.py` only, not in `nextflow.config`.

| `GB_PARAMS` key | Value |
|---|---|
| `n_estimators` | 100 |
| `max_depth` | 3 |
| `num_leaves` | 7 |
| `learning_rate` | 0.05 |
| `min_child_samples` | 5 |
| `subsample` | 0.8 |
| `subsample_freq` | 1 |
| `colsample_bytree` | 0.8 |
| `class_weight` | `balanced` |
| `deterministic`, `force_row_wise` | true |
| `n_jobs` | 1 |

### Labels

The classes are those of `entropy.hypotheses.classify`, so the H1 tests and the classifier
agree. Shared loci are excluded.

| Label | Cohort | Locus role |
|---|---|---|
| 1 | `spike:<batch>@<depth>` | `kit` |
| 0 | `hmp:*` | `target` |

Every other row is not trained on. Each feature row has a `split`: `train` (the labelled rows
above), `salter_kit` (a `salter:<kit>` cohort at a `kit` locus, the real contaminants),
`salter_bongori` (a `salter:<kit>` cohort at a `bongori` locus, the clonal culture) and
`hmp_other` (an HMP cohort at any other non-shared role, scored for the transfer test).
`salter:all` and `water` are skipped.

### Measurability

Only (cohort, locus) rows with `n_samples` of at least the entropy `MIN_SAMPLES` (5) enter the
feature table. This is the condition under which `locus-entropy.tsv` has between-sample metrics
and under which the H1 headline uses a row. Rows below it are neither trained on nor scored.

### Features

| Set | Features | Used in |
|---|---|---|
| TR diversity | `within_median`, `within_excess`, `jsd_excess`, `p_perm`, `modal_entropy`, `log_median_depth`, `n_samples`, `motif_length` | headline |
| Batch | `batch_top_share`, `batch_eta2` | headline |
| Intrinsic | `purity`, `rep_over_motif`, `motif_gc` | ablation only |

`batch_top_share` and `batch_eta2` are computed over every sample of one source (HMP, Salter,
or spike at one depth); the batch is the HMP `center`, the Salter `kit` or the spike `batch`.
The intrinsic features come from the panel and stay out of the headline model because the kit
and target genera are disjoint, so a locus's motif and purity identify its genus and with it
the label. The ablation adds them to the same boosting cross-validation to show how much the
score is inflated by genus identity.

### Validation

- **Held-out sets.** `salter_kit` (real kit contaminants), `salter_bongori` (the cultured
  control) and `hmp_other` are never trained on. Each is scored by the model fitted on every
  training row.
- **Cross-validation.** Leave one genus out, so no genus is in both the training and the test
  fold. Kit and target genera are disjoint, so a held-out genus has a single class; the
  per-genus rows report its mean out-of-fold score. AUROC and AUPRC are pooled over all
  out-of-fold scores, with 95% percentile intervals from `N_BOOT` bootstrap resamples of
  genera, drawn within class.
- **Models.** The gradient-boosting model uses the headline features. The isolation forest is
  fitted on the label-0 rows only, with missing values filled by their medians, and is also
  cross-validated by genus. SHAP values come from the boosting model fitted on all training
  rows.

### Headline and fallback

Gradient boosting is the headline model when each class has at least `MIN_ROWS_PER_CLASS`
training rows and at least `MIN_GENERA_PER_CLASS` genera. Otherwise the isolation forest is
the headline, and the reason is in the `note` of the pooled `cv.tsv` rows. Boosting is not
cross-validated, fitted or explained when either class has fewer than 2 genera, the least
leave-one-genus-out needs: its scores are `NA`, its SHAP and ablation tables are empty and the
isolation forest is the headline. Only a missing label-0 class is an error.

### Threshold and genus calls

The threshold is the Youden's J point of the headline model's out-of-fold scores
(`NA`, and no genus is flagged, when the out-of-fold labels have one class). A genus call
takes the median score of a cohort's loci in one genus and flags it when that median is above
the threshold. Training rows are scored out of fold; every other row by the model fitted on
all training rows.

### Decontam baseline

`decontam::isContaminant(method = "frequency")` runs twice on the Salter genus abundance
matrix (fragments per run and genus, non-shared loci): `pooled` over every run, and `batch`
with the kit as the batch. Both use `DECONTAM_THRESHOLD`. The concentration is `input_cells`,
the number of cells that entered the extraction under the dilution design. It is an ordinal
design proxy on a log scale, not a measured DNA concentration, so the p-values are a baseline
and not calibrated evidence. Only runs with `input_cells` enter; the water blank and the
dilution steps without one are dropped and named in a comment row of the matrix.

Truth for the comparison, by panel role:

| Genus | Truth |
|---|---|
| *Salmonella* (`bongori`) | cultured control, not a contaminant |
| `kit` genera | contaminants |
| any other genus | unlabelled, reported only |

Each method's sensitivity and specificity are over the labelled genera only, with
`n_contaminant` and `n_control` in every row; there are only a handful. The classifier's call
on a genus is flagged if any `salter:<kit>` cohort flags it; a genus a method did not test
counts as not called.

### Transfer test

The Gihawi labels (`inflated`, `concordant`, `deflated`) mark misclassification and
normalization artifacts, not reagent clones. Scoring HMP genera against them is a transfer
test, not validation. A genus is `inflated` if any of its labels is, and `other` otherwise.
The summary compares the median across HMP cohorts of each genus's median locus score between
the two groups with a two-sided Mann-Whitney test. Only genera with plaque reads and panel loci
overlap, so the genus count is small and the test has little power; `n_inflated` and `n_other`
are reported with it.

### What was seen

The first small-dataset run (job 1643805) produced entropy outputs that were seen when the
features were designed. They include the Salter rows of `h1.tsv` and the observation that
spikes at 1e3 to 1e5 read pairs were unmeasurable, which led to the 1e6 and 3e6 spike depths
described in `docs/pipeline/entropy.md`.

`classify features` and `classify train` were run once on that run's outputs as a smoke test,
to check that they execute. Only the row counts per split were looked at. No cross-validation
metric, score, SHAP value or genus call was inspected.

No classifier output from the run with the new spike depths existed when this was written.

Changing any value above after the classify run's outputs are seen is a deviation and has to be
reported as one.

Commit: `56a4b42676bea9a6b247d9246fdc356c268051c7`

### Fix after freezing

The first classify run stopped in `DECONTAM`: five Salter runs (CAMBIO 4 to 6, QIAGEN 5 and
6) have no panel fragments of any genus, and `frequency.R` treated a run with no fragments as
an error. Such a run has no relative frequency, so the script now drops it and names it on
stderr. This was fixed before any classify output was seen, and no value above changed.
