# The real-read mixing ladder and the protocol v2 controls

Stub: interface contracts for the protocol v2 work packages. The design and its reasons are in
[../protocol-v2.md](../protocol-v2.md); this file fixes the names, columns and file shapes that
the code shares, and is filled in once the ladder has run.

## Arms

`shared_single`, `shared_mix`, `per_host`, `no_spike`. One species (*S. pyogenes*) in every arm.

- `shared_single`: strain A (SF370) in every host.
- `shared_mix`: strains A and B (SF370, M3B) in every host, in fixed proportions (default
  0.5/0.5).
- `per_host`: a different strain of the species in each host
  (`data/derived/pyogenes-host-strains.tsv`, then `manifests/reference/pyogenes-strains`).
- `no_spike`: the host alone.

In the shared arms host *i* (in the sorted order of the chosen hosts) takes run *i* of each
strain, so run varies in every arm. At most 12 hosts per arm, because each clone has 12 runs.

## Names

- A ladder sample is `<host>+ladder-<arm>@<D>`, with `D` the nominal depth in read pairs. The
  `no_spike` arm has `D = 0`: `<host>+ladder-no_spike@0`.
- Its cohort is `ladder:<arm>@<D>`.
- In `spike-labels.tsv` (written by `spike-mix --design`) a ladder row has `batch` =
  `ladder-<arm>`, `depth` = `D`, `genome` = the run accession, and `tier` = `isolate`. A locus
  only the host has gets one row with an empty `genome` and `tier`, as now.

## `ladder-design.tsv`

Written by `hmp_project ladder-design`. Columns:

`arm, host, depth, pool, strain, run, multiplier, weight, pairs`

- One row per arm × host × depth × strain drawn.
- `pool` is the pool file's stem, `<run>@<P>` (see below); empty for `no_spike`.
- `multiplier` is the host's load multiplier, lognormal with median 1 and log-sd σ
  (`--sigma`), drawn once per host from the seed, and the **same for a host in every arm and
  depth**.
- `weight` is the strain's proportion in the arm (1 for `shared_single` and `per_host`; the
  mix proportions for `shared_mix`; empty for `no_spike`).
- `pairs = round(D × multiplier × weight)`, the read pairs drawn from the pool. It must not
  exceed the pool's `P`; the design fails rather than truncates.
- `no_spike` has one row per host, `depth` 0, empty `pool`, `strain`, `run`, `weight`, and
  `pairs` 0.

## Pool files

`<run>@<P>.fragments.tsv.gz`, the spanning fragments of one isolate run from `alleles` with
fragment output on, in the shape `spike-mix` already reads (`read_pool`). `P` is the run's
total read pairs, the `reads_seen` of that run in `filter-summary.tsv`. A pool named by run
accession needs no panel genome.

## Ladder loci

`entropy tables` restricts every ladder cohort to the same locus set: the selected panel loci
(`poly_status` in `polymorphic`, `ineligible`) with a member genome of the ladder species,
read from `genome-taxa.tsv` (`species_cluster` where present, else `species`;
`--ladder-species`, default `Streptococcus pyogenes`). The set does not depend on the arm or
on which loci a draw reached, so `no_spike` measures the host background on exactly the loci
the spiked arms are scored on.

## `ladder.tsv`

Written by `hmp_project entropy ladder`. Columns:

`analysis, arm, arm_b, depth, loci, binned, n_loci, n_measurable, median_reads,
median_jsd_excess, frac_p05, p_acat, median_within_median, median_within_excess, auc, auc_lo,
auc_hi, u, p`

- `analysis` is `arm`, `contrast` or `background`.
- `arm` rows: one per arm × depth × `loci` × `binned`. `p_acat` is the ACAT (Cauchy)
  combination of the measurable loci's `p_perm`; `frac_p05` the fraction of them with
  `p_perm < 0.05`. `arm_b`, `auc`, `auc_lo`, `auc_hi`, `u`, `p` are empty.
- `contrast` rows: `per_host` (`arm`) against each other arm (`arm_b`) at one depth, by locus:
  a one-sided Mann–Whitney of per-locus `jsd_excess` (per_host greater), `auc` = P(per_host >
  other) with a seeded bootstrap interval over loci. `no_spike` (depth 0) is contrasted at
  every depth.
- `background` rows: the `no_spike` arm's coverage of the ladder loci: `n_loci`,
  `n_measurable`, `median_reads`, and its `median_jsd_excess` and `p_acat`.
- `loci` is `selected` (polymorphic and ineligible) or `polymorphic`; `binned` is `true` or
  `false`, as in `locus-entropy.tsv`.

Pass and fail criteria are parameters, not code: see "Open before freezing" in
[../protocol-v2.md](../protocol-v2.md).

## HMP within- against between-subject

`samples.tsv` gains a `subject` column (from `hmp/subjects`; empty outside HMP; a sample absent
from the subject table is its own subject, named by its `SRS` id, as in `split`).

`subjects-pairs.tsv`, one row per site × genus × locus × sample pair:

`site, genus, locus_id, poly_status, sample_a, sample_b, subject_a, subject_b, same_subject,
reads_a, reads_b, jsd, jsd_excess`

Each locus appears once; `poly_status` (`polymorphic` or `ineligible`) is its panel status, so
the `selected` locus set is every row and the `polymorphic` set the rows with that status.

`subjects.tsv`, one row per site × genus × metric × `loci` (`genus=all` pools the genera):

`site, genus, metric, loci, n_loci, n_within_pairs, n_between_pairs, median_within,
median_between, auc, p_subject_perm, q`

`metric` is `frac_diff` (primary: per pair, the fraction of the loci both samples measure whose
allele distributions differ, JSD > 0) or `mean_jsd_excess` (per pair, the mean `jsd_excess`
over those loci). `loci` is `selected` (polymorphic and ineligible) or `polymorphic`.
`median_within` / `median_between` are medians over pairs of that per-pair value. `auc` is
P(between > within), so shared alleles show as within below between. `p_subject_perm` shuffles
subject labels across samples, keeping each subject's sample count, because pairs that share a
sample are not independent. `q` is Benjamini-Hochberg across genera (not `all`) within a site ×
metric × `loci`; NA where `p_subject_perm` is NA.

## Stutter profile

`stutter-profile.tsv` gains a `held_out` column: `none` for the fit on every clone, or the
label of the clone left out. `read_profile(path, held_out="none")` returns that fit, so a
caller that passes nothing gets the fit on every clone.

## Exploratory TR comparison

Exploratory and confounded by depth, genus and source; it never feeds a claim. Written by
`hmp_project entropy explore`:

- `explore-panel.tsv`: `locus_id, genus, role, class, rep_length, motif_length, purity,
  rep_over_motif, motif_gc, n_calls`
- `explore-points.tsv`: `source, class, by_construction, cohort, genus, locus_id, sample,
  depth, reads, modal_allele, rep_length, motif_length, purity, rep_over_motif, motif_gc,
  chao_shen_units, within_null, within_excess`, capped per cohort with a seed.
  `by_construction` is 1 for simulated spike-in rows.
- `explore-contrasts.tsv`: `source, feature, stratum, n_contaminant, n_genuine, n_genera_c,
  n_genera_g, auc, auc_lo, auc_hi`. `stratum` is `all` or a tract-length bin; the bootstrap
  resamples genera, not loci.
- `explore-mi.tsv`: `source, class, feature_a, feature_b, nmi, n`, plus conditional rows for
  I(entropy; class | length bin).

## inStrain baseline

`baseline-ladder.tsv`: `arm, depth, n_pairs, n_pairs_compared, median_popANI,
frac_same_strain, median_compared_frac`, from inStrain `profile` and `compare` on BAMs mixed to
the same `pairs` as `ladder-design.tsv`.
