# Entropy of allele distributions

The entropy stage turns allele tables into per-locus within-sample entropy and
between-sample Jensen-Shannon divergence, and tests whether genuine taxa and contaminants
differ. The library is `src/python/hmp_project/entropy/`; its thresholds are in
`params.py` and are repeated as `entropy_*` params in `nextflow.config`, which a test keeps
equal.

## What the method needs

The claim is that the method detects taxa whose TR allele distribution is shared across
samples, as expected of a common external source such as a reagent lot, rather than specific
to each host. It does not identify contaminants with certainty: there are no hard contaminant
labels to train or validate on. This section explains how the results are read; it changes no
threshold, class or test below.

Two kinds of diversity are separate:

- **Across species.** A kit's contaminants are a community of many genera. This does not
  matter here: TR loci are species-specific, so each genus is its own test.
- **Within a species.** Whether one reagent lot holds one strain of a contaminant species or
  several is not well known. The method does not assume one strain.

What it needs is that a contaminant is the same in every sample. Samples extracted with one
lot receive roughly the same mix, one strain or several, so their allele distributions agree
across samples even when each sample's own distribution is diverse. A genuine taxon differs
from host to host, because each person carries their own strains. The between-sample metrics
(`jsd_excess`, `p_perm`) test this property. The within-sample metrics (`within_excess`,
`within_median`) do not: a contaminant made of several strains is diverse within each sample
and would read as genuine.

Assumptions:

- **Samples in one batch share a reagent lot.** Different lots carry different mixes, which
  shows as batch structure, the subject of H2.
- **Genuine strains are host-specific.** Hosts that share a strain (family members, an
  outbreak, a widespread lineage) would look like a common source.
- **Depth is enough to tell a shared mix from per-host strains.** A mix of several strains
  drawn at a few reads per locus has noisy allele frequencies, so this takes more reads than
  telling one strain from many.

Not yet tested: the spike-ins and the real clones (the isolates and *S. bongori*) are each one
strain shared by every sample, the easy case of a common source. A shared mix of several
strains has not been tested.

## Pre-registration

The thresholds below were fixed before any tongue, stool or Salter result was seen. They
were chosen on the only data that existed then: the 7-sample subgingival-plaque pilot
(`results/alleles`, `results/filter`) and the first spike-in run (`results/spike`: 30 genomes
at 1,000, 10,000 and 100,000 read pairs, each mixed into the 7 plaque hosts). That spike
run predates the batch design, so each genome at one depth served as a clone cohort of 7
samples whose contaminant loci should show no between-sample divergence.

| Param | Value | Meaning |
|---|---|---|
| `entropy_min_reads` | 3 | fragments a sample needs at a locus |
| `entropy_min_samples` | 5 | eligible samples a locus needs for between-sample metrics |
| `entropy_n_match` | 5 | samples per replicate draw |
| `entropy_n_rep` | 20 | replicate draws averaged |
| `entropy_n_perm` | 200 | shuffles of the permutation null |
| `entropy_thin_fractions` | 1 0.5 0.25 0.1 0.05 0.01 | depth titration |
| `entropy_salter_min_loci` | 20 | loci a kit genus needs to be measurable |
| `entropy_salter_min_fragments` | 3 | fragments per such locus in a run |
| `entropy_salter_min_runs` | 5 | runs of one kit holding them |
| `entropy_sensitivity_min_reads` | 2 3 5 | grid axis |
| `entropy_sensitivity_min_samples` | 3 5 10 | grid axis |

The values were approved at gate G2 with one change, made before any tongue, stool or
Salter data was seen: `entropy_salter_min_runs` was raised from 3 to 5 so that the Salter
criterion matches `entropy_min_samples`.

### Design change: crossed spike batches, cohorts split by depth

`spike-mix` used to deal the 7 hosts round-robin to its 8 batches, so each `spike:<batch>`
cohort held one host at three depths, below `entropy_min_samples`. Now (`--spike_cross`,
default true) every batch is mixed into all 7 hosts at every depth, 168 samples, and a spike
cohort is `spike:<batch>@<depth>` with 7 samples. `spike_by_batch` groups by batch and
permutes within depth. This was done before any Salter, tongue or stool result was seen, and
no threshold changed.

### Design change: spike depths of 1e6 and 3e6 read pairs

At 1,000, 10,000 and 100,000 read pairs a spike leaves a median of one fragment per locus per
sample, so almost no spike locus-sample reaches `entropy_min_reads`: in the first small-dataset
run (job 1643805), 8 of 23,856 spike cohort-locus rows had at least `entropy_min_samples`
eligible samples. `spike_reads` gained 1,000,000 and 3,000,000, and `spike_pool` rose from
2,000,000 to 5,000,000 to hold them. The three low depths stay as the titration. This change
was made after that run's entropy outputs, including the Salter rows of `h1.tsv`, had been
seen. It changes only how much spike material is simulated; no threshold changed.

Changing any value after the first tongue, stool or Salter result is a deviation and has
to be reported as one; the sensitivity grid is the pre-declared way to show how much the
choice matters.

### Deviations of 2026-12-01

Made after the small-dataset outputs (`h1.tsv`, `h2.tsv`, and the spike and plaque results)
had been seen; no threshold in `params.py` changed.

- The class rule counted *S. bongori* loci twice (per-kit cohorts and `salter:all`). It is
  now the one in [Classes](#classes).
- The genus-median Mann-Whitney used a normal approximation that is invalid with ties and
  few genera (6 against 1 reported p 0.041; the exact p cannot go below 2/7). `p` is now a
  permutation p-value and is NA with fewer than two genera on a side.
- `clone_by_genus` was added as the primary H1 test on real data, and the titration also
  runs against the control.
- The mixed model treated every cohort row of a locus as independent. Rows are now collapsed
  to one per class and locus.
- `within_excess` compared a bp-level observed entropy with a null in motif units. It now
  uses `chao_shen_units`.

Commit: `e674e21df4e4041c227628a8312d89d06454ef8c`

### What the pilot data showed

- **`min_reads`.** On the plaque pilot 1,294 loci have a sample with at least 3 fragments
  (1,618 at 2, 954 at 5). Clone loci at 100,000 read pairs have a `JSD_excess` spread of
  0.0090 at `min_reads` 2 (worst -0.31), 0.0103 at 3 (worst -0.18) and 0.0128 at 5 (worst
  -0.10) over 4,707, 1,788 and 244 loci: 2 lets in noisy loci, 5 discards most of them.
- **`min_samples`.** 181 plaque loci reach 5 eligible samples at `min_reads` 3 (482 at 3, none
  at 10, which the 7-sample pilot cannot reach). Of the loci that qualify, 7.7% have
  `p_perm` below 0.05.
- **Clone calibration.** Over 1,788 clone loci at 100,000 read pairs `JSD_excess` has mean
  -0.0008, SD 0.010, 95th percentile 0 and maximum 0, with no `p_perm` below 0.05. Loci at
  10,000 read pairs (11) behave the same; 1,000 read pairs yields none.
- **`n_match`, `n_rep`, `n_perm`.** Over four seeds the per-locus SD of `JSD_excess` on
  plaque is 0.0007 at 20 draws and 200 shuffles, against 0.087 spread between loci, and
  0.0002 at 100 and 1,000 for 7 times the runtime. A permutation p-value resolves to
  1/201. The plaque and spike tables take 0.6 s and 5.3 s.
- **Thinning.** Plaque loci with between-sample metrics fall from 181 at fraction 1 to 90,
  28, 4, 0, 0 at 0.5, 0.25, 0.1, 0.05, 0.01. The smallest fractions are expected to carry
  information only on deeper cohorts; they are kept so that the titration shows where
  the metrics vanish.
- **Salter criterion.** No Salter data was used. Applied at 3 runs to the clone spike with its 7
  hosts as runs, 29 of 30 genomes meet the criterion at 100,000 read pairs and none at
  10,000 or fewer.
- **Sensitivity grid.** All nine cells run on the pilot in 0.5 to 12 s; cells with
  `min_samples` 10 are empty on 7 samples by construction.

## Commands

`hmp_project entropy` wraps the library. Its subcommands share these inputs: `--alleles`
(`alleles.tsv`), optionally `--spiked` and `--labels` together (`alleles-spiked.tsv` and
`spike-labels.tsv`), `--panel` (`tr-panel.tsv`), `--samples` (`samples.tsv`, from
`hmp_project samples`, whose rows have a `source` of `hmp`, `salter` or `clone`) and `--filter-summary` (`filter-summary.tsv`, whose `reads_seen` is
each sample's depth). Each takes `--seed`.

| Subcommand    | Writes                                                  | Does                                                    |
| ------------- | ------------------------------------------------------- | ------------------------------------------------------- |
| `tables`      | `locus-entropy.tsv`, `sample-locus-entropy.tsv`, `depth-match.tsv` | One row per cohort and locus (and again with stutter binning), one per sample and locus, and one per depth-matched clone sample |
| `stutter`     | `stutter-profile.tsv`                                   | The offset-from-mode profile of a clone                 |
| `hypotheses`  | `h1.tsv`, `h2.tsv`, `h2-pcoa.tsv`                       | The H1 and H2 tests, and the H2 sample ordinations      |
| `sensitivity` | `sensitivity.tsv`                                       | The H1 headline across the `min_reads` by `min_samples` grid |

`hypotheses` also takes `--locus-table` and `--stutter-profile`, the outputs of the first two,
and `--concentration` (`salter-concentration.tsv`). The pipeline's `--pipeline entropy` runs
`hmp_project samples` and then these four as `SAMPLE_TABLE`, `ENTROPY`, `STUTTER` and
`HYPOTHESES`, and writes `samples.tsv` and the tables above to `results/entropy/`:

```sh
pixi run pipeline --stage pipeline --pipeline entropy -profile slurm,apptainer --slurm_queue shared
```

The same commands run directly in the `entropy` environment, for example on the published
results:

```sh
pixi run -e entropy python -m hmp_project entropy tables \
  --alleles results/alleles/alleles.tsv --spiked results/spike/alleles-spiked.tsv \
  --labels results/spike/spike-labels.tsv --panel results/catalog/tr-panel.tsv \
  --samples results/entropy/samples.tsv --filter-summary results/filter/filter-summary.tsv
```

- **Cohorts.** `hmp:<site>`, `salter:<kit>`, `salter:all`, `water` (Salter runs with no kit),
  `clone:<site>` (a `source` of `clone` in `samples.tsv`, where `site` is the clone label such
  as `Spyogenes-SF370`; a clone sample is in that cohort only) and `spike:<batch>@<depth>`.
  In a spike cohort only the loci the spike contributed to count.
- <a id="depth-matching"></a>**Depth matching.** Isolate runs are 100 to 300 times covered
  while an HMP sample gives about 5 to 40 fragments per locus, and the diversity metrics
  depend on depth, so every subcommand except `stutter` first thins each `clone` sample, once,
  before any table is built. Each fragment is kept independently (binomial thinning) with a
  per-sample fraction `f = min(1, T / m)`. `m` is the median fragment count over the sample's
  loci with at least `entropy_min_reads` fragments, and `T` is the median fragment count over
  HMP-source sample-locus pairs at non-shared `target` loci with at least
  `entropy_min_reads` fragments, taken from the same allele table. The thinning is seeded from
  `entropy_seed` and the sample name, so it is deterministic and does not depend on sample
  order. Only `clone` samples are thinned; a clone that is already shallower than `T` keeps
  all its fragments. With no HMP fragments at target loci there is nothing to match to, which
  is an error. `depth-match.tsv` has one row per clone sample: `sample`, `cohort`,
  `median_fragments_before`, `target` (`T`), `fraction` and `median_fragments_after`.
- <a id="classes"></a>**Classes.** `hypotheses.classify` gives each locus-table row one class,
  and shared loci are excluded. `genuine` is an `hmp:*` cohort with role `target`.
  `contaminant` is a `spike:*` cohort with role `kit`, or a per-kit `salter:<kit>` cohort with
  role `kit`. `control` is `salter:all` with role `bongori` only. `isolate` is a `clone:*` cohort with role `target`: a real clone of
  a panel species, never `genuine`. Everything else (the `salter:all` kit rows, the per-kit
  *S. bongori* rows) has no class, so no locus is counted twice.
- **`locus-entropy.tsv`.** Per cohort and locus: the panel's genera, role, motif length, the
  `poly_status` (`polymorphic` when any member genome of the locus is, else `ineligible`
  when any is), the median depth, the number of eligible samples, `within_mean` and `within_median` (Chao-Shen
  entropy in nats), and for loci with enough samples the between-sample metrics `jsd_obs`,
  `jsd_null_mean`, `jsd_excess`, `p_perm` and `modal_entropy`. `binned` marks the rows computed
  with alleles within one motif unit of a sample's mode merged into it.
- **`sample-locus-entropy.tsv`.** Per sample and locus: depth, fragments, the number of
  alleles, the modal allele, the plug-in, Miller-Madow and Chao-Shen entropies, and in spike
  samples whether the locus is a contaminant. `chao_shen_units` is the Chao-Shen entropy of the
  sample's alleles mapped to motif-unit offsets from its modal allele, as the stutter null
  represents a clone: offsets -2 to +2 are separate alleles (an allele 1 bp off a unit joins the
  nearest unit) and the reads beyond are lumped into one allele below and one above the mode
  (the null splits them at random). `within_excess` is `chao_shen_units` minus the null;
  `within_median` and `within_mean` stay bp-level descriptive metrics.
- **`stutter-profile.tsv`.** See `src/python/hmp_project/entropy/stutter.py` for the columns.
  `source` is `bongori`, or `spike` with `stutter_unmeasured` true when *S. bongori* in the
  Salter high-template runs gives fewer informative locus-samples than
  `entropy_stutter_min_locus_samples`.
- **`h1.tsv`.** Rows by `analysis`. The `loci` column gives the locus set: `all` (every
  panel locus the stage keeps) or `polymorphic` (only loci whose panel `poly_status` is
  `polymorphic`, where host-to-host diversity can show). Every analysis below is run for both
  sets; `measurable` and `tier_measurable` describe the panel and the spike design, not a
  locus set, and appear once, with `loci` `all`.
  - `clone_by_genus` is the primary H1 test on real data. For each `hmp:<site>` cohort and
    genuine genus, a one-sided locus-level Mann-Whitney (genuine greater than control; normal
    approximation with tie correction) of the genuine loci of that genus against every
    *S. bongori* control locus, for `jsd_excess` (the primary metric), `modal_entropy` and
    `within_median`. `n_genuine` and `n_other` count loci, a side with fewer than two loci
    gives NA, `q` is the Benjamini-Hochberg adjustment across the rows of one metric, and
    `log_fragments_genuine` and `log_fragments_other` are the median `log(reads / n_samples)`
    of each side, so that a depth gap is visible. *S. bongori* is the only real clone with
    measurable data, so a result reads "genuine genus X is more diverse than the *S. bongori*
    clone", not as a general law about clones.
  - `isolate_clone_by_genus` is the same test with real isolate clones in place of the
    control. For each `hmp:<site>` cohort and genus that has genuine rows and `isolate` rows
    (every `clone:*` cohort) in that genus, the genuine loci of the genus are compared with
    the isolate loci of the same genus (`other` is `isolate`), with the one-sided
    Mann-Whitney, `auc`, `q` and `log_fragments_*` of `clone_by_genus`. A `pooled` row per
    HMP cohort (`genus` is `pooled`) compares its genuine loci over those genera with all the
    isolate loci of them. `q` is adjusted across the rows of one metric, pooled rows included.
    The isolate rows are depth-matched (see Depth matching), so the comparison is not a depth
    gap.
  - `headline` is the genus-median comparison of genuine against `contaminant`, against the
    `control` and against `isolate`, per metric (`jsd_excess`, `modal_entropy`, `within_median`, and
    `within_excess`), with the permutation (exact when enumerable) `p`, the `auc` and its
    bootstrap interval over genera; `u`, `p` and the interval are NA with fewer than two
    genera on a side. `within_excess` against the control is reported but not primary: the
    stutter profile is measured on the same *S. bongori* runs, so the null is fitted to the
    control and the comparison is circular.
  - `mixed_model` compares genuine with contaminant only; isolates are not in it. It is
    `metric ~ class + log(fragments) + motif_length + (1 | genus)` over loci
    collapsed to one row per class and locus (median metric and median `log(reads /
    n_samples)` over the locus's cohort rows), since a locus recurs across spike batches and
    depths and across body sites; `n_loci` counts the collapsed rows.
  - `titration` is the headline, against `contaminant` and `control` (the `other` column), as
    samples are thinned to each `entropy_thin_fractions` fraction, with the median depth on the
    x axis.
  - Stutter binning repeats the headline and the model for the locus metrics, with `binned`
    true; it is not applied to `within_excess`, which models the same slippage. `measurable`
    lists, per Salter kit and kit genus, the runs meeting the pre-registered criterion and the
    smallest input in cells among them.
- **`h2.tsv`.** PERMANOVA tests: `salter_kit_by_kit` (kit-genus loci), `spike_by_batch`
  (contaminant loci, permuting within depth) and `hmp_target_by_center` (target-genus loci, permuting within body
  site), each with `pseudo_f`, `r2`, `p` and the within and between distance gap. The
  distance uses only loci seen in at least two groups. The center test carries the limit
  that Salter has a single center and WUGSC and BI make up 91% of HMP runs.
- **`h2-pcoa.tsv`.** The principal coordinates analysis (classical metric MDS) of each H2
  distance matrix: one row per sample tested, with its `test`, `group`, `stratum` (the
  permutation stratum, empty if none), the first two coordinates `pc1` and `pc2`, and the
  share of the positive eigenvalues each axis carries (`pc1_share`, `pc2_share`). The matrix
  need not be Euclidean, so negative eigenvalues are dropped; axes that do not exist are
  NA. Written by `--out-h2-pcoa`.
- **`sensitivity.tsv`.** The `jsd_excess` and `modal_entropy` headlines, against contaminant
  and control, at every pair of `entropy_sensitivity_min_reads` and
  `entropy_sensitivity_min_samples`.

## Parameters

The pre-registered values are above; the pipeline passes each `entropy_*` param to the
command option of the same meaning.

| Param                               | Option                                      |
| ----------------------------------- | ------------------------------------------- |
| `entropy_min_reads`                 | `--min-reads`                               |
| `entropy_min_samples`               | `--min-samples`                             |
| `entropy_n_match`, `entropy_n_rep`  | `--n-match`, `--n-rep`                      |
| `entropy_n_perm`                    | `--n-perm`, also the shuffles of every PERMANOVA |
| `entropy_thin_fractions`            | `--thin-fractions` (`hypotheses`)           |
| `entropy_sensitivity_min_reads`, `entropy_sensitivity_min_samples` | `--grid-min-reads`, `--grid-min-samples` (`sensitivity`) |
| `entropy_stutter_min_locus_samples` | `--min-locus-samples` (`stutter`)           |
| `entropy_salter_min_loci`, `entropy_salter_min_fragments`, `entropy_salter_min_runs` | the measurability criterion in `h1.tsv`, read from `params.py` |
| `entropy_seed`                      | `--seed` on every subcommand; 1             |

The stutter null's clones per cell (`--n-sim`, 200) and the bootstrap sizes are not
pre-registered thresholds. `--seed` fixes every shuffle, draw and thinning, so a rerun with the
same inputs and seed gives the same tables.

## Small-dataset run record

The p-values below that compare genera (0.041 against the control, and the mixed-model
p-values) predate the corrected tests of 2026-12-01 and are superseded by them. These
results predate two later findings. The kit and bongori loci are largely masked `X`
runs, and the spike class is 7 draws from one simulated pool, so its between-sample
diversity is zero by construction. The stutter profile, the spike rows of H1 and H2, and
every spike-based number are superseded. The plaque rows are not affected by the pool
finding.

The run of `--pipeline entropy` on the 7 plaque samples, the 35 Salter runs and the 280
spike samples (8 batches crossed onto the 7 hosts at 1e3, 1e4, 1e5, 1e6 and 3e6 read pairs).
Run names, jobs and wall times are in [alleles.md](alleles.md#small-dataset-run-record); the
tables below are the second run's. The spike design is described in the two design changes
under Pre-registration, and no threshold changed.

### Stutter profile

`source` is `bongori`: *S. bongori* in the Salter runs gave 1,752 informative locus-samples
(22,535 fragments), above the `entropy_stutter_min_locus_samples` of 50, so
`stutter_unmeasured` is false and the spike-ins are not used for the profile. 99.86% of
fragments sit at the sample's modal length; offsets of -1 and +1 are 0.08% and 0.02%. The
loci called mononucleotide supply 907 of the locus-samples and nearly all of the stutter.
These are runs of `X` from the masked library, not real homopolymers, so this row is not a
measure of homopolymer stutter.

### Measurable cohort-locus rows

Rows of `locus-entropy.tsv` (unbinned) with `n_samples` of at least
`entropy_min_samples` = 5, which are the rows that carry between-sample metrics.

| Cohort source | Depth | Cohort-locus rows | Measurable, run 2 |
|---|---|---|---|
| spike | 1e3 | 478 | 0 |
| spike | 1e4 | 4,135 | 0 |
| spike | 1e5 | 19,539 | 6 |
| spike | 1e6 | 34,231 | 7,512 |
| spike | 3e6 | 37,827 | 17,791 |
| HMP plaque | | 3,281 | 272 |
| `salter:all` (bongori) | | 378 | 253 |

In run 1 (spike depths 1e3, 1e4 and 1e5, one batch dealt to each host) 8 of 23,856 spike
rows were measurable; the same three depths in run 2 give 6 of 24,152. The per-kit Salter
cohorts and `water` have no measurable rows. The two deeper spike depths are what make the
spike side testable.

### H1

The headline compares genus medians of the 6 HMP target genera with the 5 kit spike genera
(`contaminant`) and the 1 control genus (*S. bongori*). Parsing `h1.tsv` needs pandas, not
a column position, because `fraction` is empty on the headline rows.

| Metric | Contaminant AUC (95% interval) | Contaminant p | Control AUC | Control p |
|---|---|---|---|---|
| `jsd_excess` | 0.5 (0.5 to 0.5) | NA | 0.5 | NA |
| `modal_entropy` | 0.5 (0.5 to 0.5) | NA | 0.5 | NA |
| `within_median` | 0.5 (0.5 to 0.5) | NA | 0.5 | NA |
| `within_excess` | 0.6 (0.5 to 0.8) | 0.36 | 1.0 (1.0 to 1.0) | 0.041 |

Every genus median of `jsd_excess`, `modal_entropy` and `within_median` is 0 on both sides,
so the AUC is 0.5 and there is no p-value. `within_excess` gives AUC 0.6 against the
contaminants (p 0.36), and 1.0 against the single control genus (p 0.041), which one genus
cannot support. The binned repeat of the headline gives the same 0.5 for the three metrics
it covers. In the mixed model the contaminant coefficient is negative for every metric and
p is 0.081 (`jsd_excess`), 0.096 (`modal_entropy`), 0.043 (`within_median`) and 0.028
(`within_excess`), uncorrected for four metrics.

H1 is not supported on the small dataset. The sample is small: 6 against 5 genera, with
most genus medians at 0.

**Measurable Salter rows.** All 20 kit-genus rows of the `measurable` analysis are false:
no Salter kit genus meets the criterion (20 loci with 3 fragments in 5 runs) in any of the 4
kits, with 0 measurable runs among the 3 (CAMBIO), 8 (MP_BIO), 4 (PSP_PLUS) and 5 (QIAGEN)
runs that hold alleles. The contaminant side therefore rests on the spike-ins, as the
pre-registration anticipated.

**Titration.** `jsd_excess` against contaminants, as the plaque samples are thinned:

| Fraction | 1 | 0.5 | 0.25 | 0.1 | 0.05 | 0.01 |
|---|---|---|---|---|---|---|
| Genuine genera with a value | 6 | 4 | 4 | 1 | 0 | 0 |
| AUC | 0.5 | 0.5 | 0.5 | 1.0 | NA | NA |

At 0.1 the single genuine genus gives AUC 1.0 with p 0.074, which is one genus; below it no
genuine genus keeps a between-sample metric. `within_excess` stays at AUC 0.6 from fraction
1 to 0.1, falls to 0.5 at 0.05 and is 0.75 (p 0.21) at 0.01 from 2 genuine genera.
`sensitivity.tsv` gives AUC 0.5 for `jsd_excess` and `modal_entropy` in every populated
cell of the `min_reads` by `min_samples` grid; cells with `min_samples` 10 are empty or hold
one locus.

### H2

| Test | n | Groups | Loci | Pairs filled | Pseudo-F | R2 | p |
|---|---|---|---|---|---|---|---|
| `salter_kit_by_kit` | 20 | 4 | 0 | 190 | inf | 0 | 1 |
| `spike_by_batch` | 280 | 8 | 6,828 | 29,433 | -13.5 | -0.53 | 0.99 |
| `hmp_target_by_center` | 7 | 1 | 0 | 21 | NA | NA | NA |

- `salter_kit_by_kit` has no kit-genus locus seen in two groups, so there is nothing to test.
- `spike_by_batch` has a negative pseudo-F. That is possible with non-Euclidean distances
  and incompletely filled pairs (29,433 of 39,060), so it is read as no batch structure,
  not interpreted further. The mean within-batch distance is 0.0089 and the between-batch
  distance 0.0105.
- `hmp_target_by_center` is NA because the 7 plaque samples have one center (WUGSC).
