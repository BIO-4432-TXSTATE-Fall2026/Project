# Contaminant classifier

The classify stage scores each cohort and locus for how contaminant-like its allele
distribution is, from the entropy stage's tables, and compares the result with the `decontam`
frequency baseline and with Gihawi's labels. The library is `src/python/hmp_project/classify/`;
its settings are in `params.py` and are repeated as `classify_*` params in `nextflow.config`,
which a test keeps equal. The decontam baseline is `src/R/decontam/frequency.R`.

**Status: exploratory.** Under [protocol v2](../protocol-v2.md) the classifier is not the
headline, which is the between-sample shared-source test (`jsd_excess` with `p_perm`). It is
never trained on simulated spike-ins; see the 2026-12-03 deviation below. The Labels section
describes the classes as they are now. The pilot run record further down used the earlier
spike-in class and is superseded.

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
| `LOCI` | `classify_loci` | `polymorphic` | locus set the model trains, cross-validates and calls on: `polymorphic` or `all` (see [Locus set](#locus-set)) |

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

| Label | Source | Cohort | Locus role | Used when |
|---|---|---|---|---|
| 1 | `isolate` | `clone:<site>` | `target` | always |
| 1 | `salter_bongori` | `salter:all` | `bongori` | `LOCI = polymorphic` only |
| 0 | | `hmp:*` | `target` | always |

`spike:` cohorts (simulated spike-ins) and `ladder:` cohorts (the real-read mixing ladder, a
control whose class is the experiment's answer) have no split: they are not trained on or
scored. The Salter kit cohorts are real contaminants but are held out, never trained on, so
label 1 is real clones only (`isolate`, and `salter_bongori` under `LOCI = polymorphic`) and
label 0 is HMP target rows. `build_features` raises if either class has no rows.

The `isolate` rows are real clones of panel species (deep runs of one strain, depth-matched to
HMP by the entropy stage, see `docs/pipeline/entropy.md`), at the `target` loci of genera that
also have genuine HMP rows. `salter_bongori` is a real clone too. Every other row is not
trained on. Each feature row has a `split`: `train` (the labelled rows above, except
`salter_bongori`), `salter_kit` (a `salter:<kit>` cohort at a `kit` locus, the real contaminants; the
`salter:all` cohort is not one), `salter_bongori` (the `salter:all` cohort at a `bongori`
locus: *S. bongori* across all Salter runs, a real clone; trained on as label 1 with
`LOCI = polymorphic`, otherwise only scored) and
`hmp_other` (an HMP cohort at any other non-shared role, scored for the transfer test).
`water` is skipped, and no (cohort, locus) row appears twice.

### Locus set

<a id="locus-set"></a>`features.tsv` carries each locus's panel `poly_status`. `LOCI`
(`classify train --loci`) restricts every row `train` sees to one locus set before anything is
trained: `polymorphic` keeps the rows whose `poly_status` is `polymorphic`, `all` keeps every
row. The restriction covers the training rows, the cross-validation, the threshold and the
genus calls, and the held-out splits are scored on the same locus set. With `polymorphic` the
`salter_bongori` rows are trained on as label 1, so the clone class can reach 3 genera;
leave-one-genus-out still scores *Salmonella* out of fold. With `all` they are only scored.
`log_fragments` stays out of the model.

### Measurability

Only (cohort, locus) rows with `n_samples` of at least the entropy `MIN_SAMPLES` (5) enter the
feature table. This is the condition under which `locus-entropy.tsv` has between-sample metrics
and under which the H1 headline uses a row. Rows below it are neither trained on nor scored.

### Features

| Set | Features | Used in |
|---|---|---|
| Allele diversity | `within_excess`, `jsd_excess`, `p_perm`, `modal_entropy` | headline |
| Intrinsic | `purity`, `rep_over_motif`, `motif_gc`, `motif_length` | ablation only |
| Reported | `log_fragments` | not modelled |

The headline features are allele-diversity measures taken the same way for every class.
`log_fragments` is the log of the mean fragments per eligible sample (`reads` over
`n_samples`); it is in `features.tsv` for reporting only, because a cohort's depth is set by
how it was built. The intrinsic features come from the panel and stay out of the headline
model because the kit and target genera are disjoint, so a locus's motif and purity identify
its genus and with it the label. The ablation adds them to the same boosting cross-validation
to show how much the score is inflated by genus identity.

### Validation

- **Held-out sets.** `salter_kit` (real kit contaminants) and `hmp_other` are never trained
  on, and `salter_bongori` is not under `LOCI = all`. Each is scored by the model fitted on
  every training row. Per-kit Salter rows are largely unmeasurable, so the real clones
  (`isolate` and `salter_bongori`) are the out-of-sample check through their per-source AUROC
  rows: a model that learned the clone signature should score them contaminant-like. Their
  rows are in `scores.tsv` and `genus-calls.tsv`.
- **Cross-validation.** Leave one genus out, so no genus is in both the training and the test
  fold. Kit and target genera are disjoint, so a held-out genus has a single class; the
  per-genus rows report its mean out-of-fold score. AUROC and AUPRC are pooled over all
  out-of-fold scores, with 95% percentile intervals from `N_BOOT` bootstrap resamples of
  genera, drawn within class.
- **Models.** The gradient-boosting model uses the headline features. The isolation forest is
  fitted on the label-0 rows only, with missing values filled by their medians, and is also
  cross-validated by genus. SHAP values come from the boosting model fitted on all training
  rows.

- **Per-source AUROC.** The out-of-fold AUROC and AUPRC of the label-0 rows against each
  label-1 source on its own (`isolate`, `salter_bongori`, those present), with the
  same bootstrap intervals over genera. They are the `source` rows of `cv.tsv` and show
  whether the model separates real clones and not only simulated ones.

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
| *Salmonella* (`bongori`) | cultured control, not a contaminant for decontam; `clone` for `classify` |
| `kit` genera | contaminants |
| any other genus | unlabelled, reported only |

*Salmonella* is a pure culture, so a clonality-based classifier is expected to flag it. For
`classify` its genus row is kept with truth `clone` and is left out of that method's `tp`,
`fp`, `tn` and `fn`; the decontam rows are unchanged. Each method's sensitivity and
specificity are over the labelled genera only, with `n_contaminant` and `n_control` in every
row; there are only a handful. The classifier's call on a genus is flagged if any `salter:`
cohort flags it, `salter:all` included; a genus a method did not test counts as not called.

### Transfer test

The Gihawi labels (`inflated`, `concordant`, `deflated`) mark taxa that were misclassified
human reads in tumour sequencing data, not reagent contaminants, and those genera are
genuinely present in HMP oral samples. The transfer test is therefore a should-not-flag sanity
check: the correct outcome is that no HMP genus is flagged, whatever its label. It is not
validation. A genus is `inflated` if any of its labels is, and `other` otherwise. The summary
compares the median across HMP cohorts of each genus's median locus score between the two
groups with a two-sided Mann-Whitney test. Only genera with plaque reads and panel loci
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

### Deviations after the small-dataset outputs were seen

2026-12-01. The small-dataset classify outputs (see the run record below) had been seen when
these changes were made, so they are deviations from the registered rules, not part of them:

- The headline model uses only `within_excess`, `jsd_excess`, `p_perm` and `modal_entropy`.
  `log_median_depth`, `n_samples`, `within_median`, `batch_top_share`, `batch_eta2` and
  `motif_length` are removed, because they encode how the cohorts were built (see Design
  leak). `motif_length` joins the ablation-only intrinsic set; `log_fragments` is reported.
- The `salter:all` cohort is no longer skipped: its `bongori` rows are the `salter_bongori`
  split, the real-clone check. Per-kit `salter:<kit>` rows are the `salter_kit` split.
- In `baseline.tsv` the `classify` method treats *Salmonella* as a `clone` and leaves it out of
  its counts; its Salter genus calls include `salter:all`.
- The transfer test is read as a should-not-flag check.

### Deviation 2026-12-03: spike-ins removed from the training labels

Protocol v2 removes the `spike:` cohorts from label 1. A simulated spike-in is one genome
shared by every host, so its between-sample diversity is zero by construction, and the pilot's
perfect AUROC measured how the cohorts were built, not contamination (see Design leak below).
The classes now contain:

- label 1: `clone:<site>` rows at `target` loci (real isolate clones) and, under
  `LOCI = polymorphic`, the `salter_bongori` rows;
- label 0: `hmp:*` rows at `target` loci;
- held out and scored: `salter_kit` and `hmp_other` (and `salter_bongori` under `LOCI = all`).

`spike:` and `ladder:` cohorts are in no split. The `spike` source is gone from the per-source
AUROC rows of `cv.tsv`. The classifier is exploratory, and the pilot's cross-validation
numbers below are superseded.

### Amendment after the pilot's all-loci result

`LOCI = polymorphic` and the clone labels (`isolate` and, under `polymorphic`,
`salter_bongori`) were set after the pilot's all-loci result had been seen. In that result the
all-loci headline was flat. At loci with `poly_status` `polymorphic`, HMP genuine rows had a
median `jsd_excess` of 0.24 (76% above 0, 146 rows) against 0 for the *S. bongori* clone (0%
above 0, 102 rows); at `ineligible` loci, which belong to species with too few genomes to test
polymorphism, genuine rows had a median of 0 (15% above 0, 1,510 rows). TR loci untested for
polymorphism cannot show host-to-host diversity in either class, so keeping them dilutes the
genuine class with rows that look clonal for lack of a test, not of diversity. The restriction
and the added real-clone labels are therefore an amendment to the registered rules and are
reported as one; `LOCI = all` reproduces the registered behaviour.

### Fix after freezing

The first classify run stopped in `DECONTAM`: five Salter runs (CAMBIO 4 to 6, QIAGEN 5 and
6) have no panel fragments of any genus, and `frequency.R` treated a run with no fragments as
an error. Such a run has no relative frequency, so the script now drops it and names it on
stderr. This was fixed before any classify output was seen, and no value above changed.

## Commands

`hmp_project classify` wraps the library. It reads the entropy stage's tables, and every
subcommand takes `--seed`; `abundance`, `compare` and `transfer` are deterministic and ignore
it.

| Subcommand | Writes | Does |
|---|---|---|
| `features` | `features.tsv` | One row per measurable cohort and locus: the features, the label and the `split` |
| `train` | `cv.tsv`, `scores.tsv`, `shap.tsv`, `shap-summary.tsv`, `genus-calls.tsv`, `ablation.tsv` | Cross-validation, scores, SHAP, the ablation and the genus calls |
| `abundance` | `salter-abundance.tsv`, `salter-concentration-used.tsv` | Fragments per Salter run and genus, and the concentrations of the runs that have them |
| `compare` | `baseline.tsv` | `decontam` and the classifier against the Salter truth |
| `transfer` | `transfer.tsv` | The HMP genus calls against Gihawi's labels |

`features` reads `--locus-table` (`locus-entropy.tsv`), `--sample-table`
(`sample-locus-entropy.tsv`), `--stutter-profile`, `--panel`, `--samples` and `--labels`
(`spike-labels.tsv`). `train` reads `--features`. `abundance` reads `--alleles`, `--panel`,
`--samples` and `--concentration` (`data/derived/salter-concentration.tsv`). `compare` reads
`--decontam` (`decontam.tsv`), `--genus-calls` and `--panel`. `transfer` reads `--genus-calls`
and `--gihawi` (`data/derived/gihawi-labels.tsv`). The `decontam` table is written by
`src/R/decontam/frequency.R`, run in the `decontam` image.

The pipeline's `--pipeline classify` runs `CLASSIFY_FEATURES`, `CLASSIFY_TRAIN` (which also
runs `transfer`), `SALTER_ABUNDANCE`, `DECONTAM` and `BASELINE_COMPARE`, and writes the tables
above, `features.tsv`, `transfer.tsv` and `decontam.tsv` to `results/classify/`. On its own it
reads the entropy, spike, alleles and catalog tables published by earlier runs:

```sh
pixi run pipeline --stage pipeline --pipeline classify -profile slurm,apptainer --slurm_queue shared
```

The same commands run directly in the `classify` environment, for example on the published
results:

```sh
pixi run -e classify python -m hmp_project classify train \
  --features results/classify/features.tsv --out-dir results/classify
```

- **`features.tsv`.** `cohort`, `locus_id`, `genus`, `role`, `poly_status`, `split`, `label`,
  `log_fragments`, the four headline features and the four intrinsic ones. `label` is empty
  outside the `train` split.
- **`cv.tsv`.** Per model, a row per held-out genus (`mean_score`, `n_rows`), a `pooled`
  row with `auroc`, `auprc` and their intervals, and a `source` row per label-1 source
  (`source` is `isolate` or `salter_bongori`; `n_rows` and `n_genera` count the
  label-0 rows and that source's rows, `mean_score` is the source's). `headline` marks the headline model's rows
  and `note` gives the reason when the fallback applied.
- **`scores.tsv`.** Per row, `score_gb`, `score_if` and the headline `score`. `score_kind` is
  `oof` for training rows (the `salter_bongori` rows too under `LOCI = polymorphic`) and `final` for every other row.
- **`shap.tsv`, `shap-summary.tsv`.** The SHAP value of each headline feature for each row,
  and the mean absolute value per feature, ranked.
- **`genus-calls.tsv`.** Per cohort and genus: the median score, the threshold and `flagged`.
- **`ablation.tsv`.** The headline model and the model with the intrinsic features added, with
  the AUROC and AUPRC gaps between them.
- **`salter-abundance.tsv`.** One row per Salter run with `input_cells`, one column per genus
  with fragments, and a comment line naming the runs dropped for lacking `input_cells`.
- **`decontam.tsv`.** Per genus and mode (`pooled`, `batch`): mean frequency, prevalence, both
  p-values and the call.
- **`baseline.tsv`.** `genus` rows per method (`decontam_pooled`, `decontam_batch`, `classify`)
  with the truth (`clone` for *Salmonella* under `classify`) and the call, then `method` rows with `tp`, `fp`, `tn`, `fn`, sensitivity and
  specificity.
- **`transfer.tsv`.** `genus` rows per HMP cohort, genus and Gihawi cancer type, then one
  `summary` row with the Mann-Whitney `u` and `p`.

## Parameters

The values are above under Pre-registration; the pipeline passes each `classify_*` param to
the command option of the same meaning.

| Param | Option |
|---|---|
| `classify_seed` | `--seed` on every subcommand |
| `classify_min_rows_per_class`, `classify_min_genera_per_class` | `--min-rows-per-class`, `--min-genera-per-class` (`train`) |
| `classify_n_boot` | `--n-boot` (`train`) |
| `classify_loci` | `--loci` (`train`) |
| `classify_n_sim` | `--n-sim` (`features`) |
| `classify_decontam_threshold` | `--threshold` (`frequency.R`) |
| `gihawi_labels_table` | the file of `data/derived/` given to `transfer --gihawi` |

`--seed` fixes the boosting subsample, the isolation forest, the bootstrap and the stutter
null, so a rerun with the same inputs and seed gives the same tables.

## Small-dataset run record

These results were produced with the features before the deviation above, and predate two
later findings. The spike class is 7 draws from one simulated
pool, so it has zero between-sample diversity by construction, and the kit loci are largely
masked `X` runs. The cross-validation, SHAP, decontam comparison and transfer numbers are
superseded and are not evidence that the classifier detects contamination.

The run of `--pipeline classify` on the entropy outputs of run `big_caravaggio` (see
[alleles.md](alleles.md#small-dataset-run-record)): slurm job 1647148, code `32a17bb`. An
earlier attempt, job 1647137, stopped in `DECONTAM`; see Fix after freezing under
Pre-registration. The tables are in `results/classify/`.

### Rows

`features.tsv` has 25,572 rows. Training rows are 25,555: label 1 is 25,303 spike cohort-locus
rows from 5 kit genera, and label 0 is 252 HMP target rows from 6 genera. The 17 `hmp_other`
rows are scored for the transfer test. There are no measurable `salter_kit` or
`salter_bongori` rows, so the Salter held-out test could not be run and the classifier makes
no Salter genus calls. The `classify` rows of `baseline.tsv` are therefore `NA`.

| Split | Label | Rows | Genera |
|---|---|---|---|
| `train` | 1 | 25,303 | 5 (kit) |
| `train` | 0 | 252 | 6 (HMP target) |
| `hmp_other` | | 17 | |
| `salter_kit`, `salter_bongori` | | 0 | |

### Cross-validation

Gradient boosting is the headline model; the fallback rule did not trigger. Leave-one-genus-out
over 11 genera, pooled over the 25,555 out-of-fold scores:

| Model | AUROC (95% interval) | AUPRC (95% interval) |
|---|---|---|
| Gradient boosting (headline) | 1.0 (1.0 to 1.0) | 1.0 (1.0 to 1.0) |
| Isolation forest | 0.90 (0.79 to 0.95) | 0.997 (0.994 to 1.0) |

The mean out-of-fold boosting score is 0.993 to 0.996 for each kit genus and 0.004 to 0.007
for each HMP genus. The ablation that adds the intrinsic features (`purity`,
`rep_over_motif`, `motif_gc`) is also AUROC 1.0 and AUPRC 1.0, so the gap is 0.

### SHAP

Mean absolute SHAP of the headline features, ranked:

| Rank | Feature | Mean abs SHAP |
|---|---|---|
| 1 | `batch_top_share` | 0.320 |
| 2 | `log_median_depth` | 0.194 |
| 3 | `n_samples` | 0.081 |
| 4 | `motif_length` | 0.072 |
| 5 | `within_excess` | 0.021 |
| 6 | `batch_eta2` | 0.018 |
| 7 | `jsd_excess` | 0.0007 |
| 8 | `p_perm` | 0.00007 |
| 9 | `within_median` | 0.00001 |
| 10 | `modal_entropy` | 0.00000007 |

The four leading features are depth, sample count, batch share and motif length. The
TR-diversity features (`within_excess`, `jsd_excess`, `within_median`, `modal_entropy`,
`p_perm`) carry almost no attribution.

### Design leak

The spike class is 7 draws from one simulated pool, so its between-sample diversity is zero
by construction. Classifier performance on it is not evidence. The features that separate
the classes are properties of how the cohorts were built, not of the allele distributions.
Every spike cohort is at exactly 1e6 or 3e6 read pairs, with 7 samples
and constructed batches; HMP plaque is at about 2.7e7 reads, from a single sequencing center. The medians over training rows therefore differ by construction:

| Feature (median) | Label 1 (spike) | Label 0 (HMP) |
|---|---|---|
| `log_median_depth` | 14.9 | 17.1 |
| `n_samples` | 7 | 5 |
| `batch_top_share` | 0.65 | 1.0 |

The perfect AUROC measures the model telling spike-in cohorts from HMP cohorts. It does not
measure clonal against population TR diversity, and it is not a finding about contamination.
The pre-registered result is reported as it is. A depth- and batch-matched reanalysis would be
exploratory and a deviation from the pre-registration.

### Genus calls

The Youden threshold is 0.982. No HMP genus is flagged, and all 5 spike genera are flagged
(each of their cohort medians is above the threshold).

### decontam baseline

22 of the 35 Salter runs have `input_cells`. 5 of those had no panel fragments (CAMBIO 4 to 6,
QIAGEN 5 and 6) and were dropped, leaving 17. Kit genera have 0 to 4 fragments per run;
*Salmonella* makes up 23,564 of the 23,588 fragments.

| Genus | Truth | Pooled p | Batch p | Called (both modes) |
|---|---|---|---|---|
| *Bradyrhizobium* | contaminant | 0.72 | 0.57 | no |
| *Burkholderia* | contaminant | 0.0061 | 0.0061 | yes |
| *Methylobacterium* | contaminant | 0.25 | NA | no |
| *Sphingomonas* | contaminant | 0.84 | 0.63 | no |
| *Salmonella* | control | 1.0 | 0.94 | no |

Pooled and batch modes both call *Burkholderia* only, so sensitivity is 1/4 and specificity
1/1. *Methylobacterium* has no batch p-value. The classifier made no Salter calls (sensitivity
0 of 4, specificity not tested). n is tiny, so these are counts and not estimates.

### Transfer

Six genera overlap the Gihawi labels and have plaque reads and panel loci: *Campylobacter*,
*Fusobacterium*, *Porphyromonas*, *Prevotella*, *Streptococcus* and *Veillonella*. None is
flagged. Inflated genera (4) have a median genus score of 0.00435 and the other genera (2)
0.00503; the Mann-Whitney U is 0 (p 0.13). This is a transfer test with tiny n, not
validation.

### Reproducibility

Re-running `classify train` with the same seed gave byte-identical `cv.tsv`, `scores.tsv`,
`shap.tsv`, `shap-summary.tsv`, `genus-calls.tsv` and `ablation.tsv`, both locally and
against the cluster outputs.
