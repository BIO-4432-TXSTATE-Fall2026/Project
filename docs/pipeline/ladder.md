# The real-read mixing ladder, the subjects test and the inStrain baseline

The protocol v2 controls ([../protocol-v2.md](../protocol-v2.md)). This page records the design
as run, the wave 4 results, what they do and do not show, and the file contracts the code
shares. The protocol is not frozen: nothing here is a pass or fail criterion yet.

## Summary

- **The ladder cannot set a detection limit with this species and panel.** Only 25 selected
  *S. pyogenes* panel loci exist, and no depth gives 10 informative loci in `per_host`.
- `per_host` is rejected at 2e5 and 4e5 read pairs (`p_acat` 0.005, the floor at 200
  permutations), but on only 4 and 5 informative loci. `shared_mix` is never rejected.
  `shared_single` at 4e5 has p 0.045 but an excess of 0.005, below the 0.05 minimum, so it is
  not rejected.
- Nothing is measurable at 1e5. The `no_spike` background has 0 measurable loci on the ladder
  species' loci.
- The inStrain baseline separates the arms, but the `no_spike` background (2.0% of the
  reference compared) is above the plan's 1% line. That is an open item.
- HMP subjects: samples of one subject share alleles in stool and tongue dorsum, as expected.
  Subgingival plaque has only 2 within-subject pairs and says nothing.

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

What each arm tests:

| Arm | Expected | A wrong answer means |
|---|---|---|
| `shared_single` | shared | the test misses a single shared strain |
| `shared_mix` | shared | the test misses a shared multi-strain source |
| `per_host` | not shared | the test sees sharing where each host has its own strain |
| `no_spike` | not shared | the host background alone looks shared |

## Loads

Settings of the wave 4 rerun, code at `773c45b`:

| Setting | Value |
|---|---|
| `ladder_depths` | 100000, 200000, 400000 read pairs |
| `ladder_sigma` | 0.3 |
| Hosts | 12, from `tongue-dorsum-discovery` |
| Mix | 0.5 / 0.5 (SF370, M3B) |
| `ladder_seed` | 1 |
| `strain_min_read_ani` | 0.98 |
| `ladder_min_informative` | 10 |
| `ladder_min_excess` | 0.05 |
| α | 0.05 |

The discovery jobs (leap2 1664909 and 1665229, 2026-12-04; depths 1e3 to 1e5, σ 0.7) left all
three controls uninformative. The depths and σ above were adopted for the rerun (leap2 jobs
1665487 and 1665573 for the classify fix, then 1665703 and 1665732 for the inStrain mapping
fixes). They are not frozen.

- `ladder-design.tsv` has 156 rows: 36 `per_host`, 36 `shared_single`, 72 `shared_mix` (two
  strains per host and depth) and 12 `no_spike`.
- The 12 host multipliers run from 0.65 to 1.55 (lognormal, median 1, σ 0.3). A host's
  multiplier is the same in every arm and depth.
- Each shared draw comes from one run's pool. The smallest shared pool is DRR035081 (an M3B
  run), 0.71M pairs. The heaviest row is `shared_single` at 4e5 for host SRS019607: 528,826
  pairs from the 713,196-pair pool of DRR035025, 74% of the pool.
- `per_host` uses 12 *S. pyogenes* strains, one run each: NGAS327, NGAS602, NGAS632, NGAS764,
  NGAS765, NGAS769, NGAS773, NGAS787, NGAS788, NGAS789, SAMEA4020957, SAMEA4021191.

## Informative loci and the combined test

A locus is **informative** when it is measurable and has more than one allele across the
cohort (`jsd_obs > 0`). A single-allele locus ties every shuffle, so `p_perm = 1` by
construction. Before the fix these loci went into `p_acat` and made it 1 in every arm. Now
`p_acat` combines the informative loci only, and `median_informative_excess` is the median
`jsd_excess` over them.

## Detection rule (not frozen)

An arm is rejected when `p_acat < α` and `median_informative_excess > ladder_min_excess`. A
depth can set a candidate detection limit only when `per_host` and `shared_mix` each have at
least `ladder_min_informative` informative loci. The candidate limit is the lowest such depth
at which `per_host` is rejected while `shared_mix` and `shared_single` are not. The values
10, 0.05 and 0.05 are the adopted settings, not frozen.

## Results of the wave 4 rerun

Source: `ladder.tsv`, rows `analysis == arm`, `loci == selected`, `binned == false`. The
`binned == true` and `polymorphic` rows lead to the same decisions.

| Arm | Depth | Measurable | Informative | Median informative excess | `p_acat` | Rejected |
|---|---|---|---|---|---|---|
| `per_host` | 1e5 | 1 | 0 | NA | NA | no |
| `per_host` | 2e5 | 6 | 4 | 0.49 | 0.005 | yes |
| `per_host` | 4e5 | 10 | 5 | 0.38 | 0.005 | yes |
| `shared_mix` | 1e5 | 3 | 0 | NA | NA | no |
| `shared_mix` | 2e5 | 6 | 2 | -0.006 | 0.995 | no |
| `shared_mix` | 4e5 | 13 | 6 | -0.012 | 0.987 | no |
| `shared_single` | 1e5 | 4 | 0 | NA | NA | no |
| `shared_single` | 2e5 | 7 | 1 | -0.010 | 0.995 | no |
| `shared_single` | 4e5 | 9 | 3 | 0.005 | 0.045 | no (excess below 0.05) |

- 25 loci in every row (`n_loci`).
- `p_acat` 0.005 is the floor at 200 permutations, so the two `per_host` rejections cannot
  be stronger than this.
- The `shared_mix` p of about 0.99 is the expected answer: shared alleles do not differ
  between hosts.
- `shared_single` at 4e5 has p 0.045 but an excess of 0.005. Each host takes a different
  sequencing run of SF370, which likely explains the small residual difference.
- No depth reaches 10 informative loci in `per_host` (4 at 2e5, 5 at 4e5). **The ladder
  cannot set a detection limit with this species and panel.**

Contrasts (`per_host` against a shared arm on per-locus `jsd_excess`; `selected`, unbinned;
AUC with the bootstrap 95% interval over loci):

| Depth | vs `shared_mix` | vs `shared_single` |
|---|---|---|
| 1e5 | 0.50 (1 measurable locus) | 0.50 (1 measurable locus) |
| 2e5 | 0.89 (0.72 to 1.00), p 0.011 | 0.86 (0.67 to 1.00), p 0.009 |
| 4e5 | 0.83 (0.68 to 0.94), p 0.002 | 0.72 (0.51 to 0.90), p 0.038 |

The contrast against `no_spike` is NA at every depth, because `no_spike` has no measurable
loci. The intervals are wide because 6 to 10 loci are compared.

Figure `ladder` (`hmp_project figures`; plotted values in `ladder.tsv` beside it):

- Left: median informative excess by depth and arm. `per_host` sits at 0.49 and 0.38; the
  shared arms sit near 0. The grey line is the 0.05 minimum.
- Middle: the fraction of loci with `p_perm < 0.05`. `per_host` 0.67 at 2e5 and 0.50 at 4e5;
  `shared_single` 0.22 at 4e5; `shared_mix` 0.
- Right: the contrast AUC with its interval.
- The figure carries the note "no depth meets the candidate criteria (not frozen)".

## `no_spike` background

The host alone has 0 measurable loci on the ladder species' 25 loci, in every `loci` and
`binned` setting. The hosts' own reads do not cover these loci, so the spiked arms are not
mixed with a host background there. It also leaves the `no_spike` contrast with nothing to
compare.

## The 25-locus limit

The panel has 25 selected *S. pyogenes* loci. An arm measures at most 13 of them and has at
most 6 informative ones, so the combined test has little to work with. More depth helps
slowly: `per_host` measures 1, 6 and 10 loci at 1e5, 2e5 and 4e5, and only some of them
carry more than one allele.

Consequence: the detection limit cannot be read from this ladder. It needs a species with
more panel loci, or pooled runs (see Open items).

## inStrain baseline

`baseline-ladder.tsv` from leap2 job 1674098 (code `dca86e0`): the mapping fixes and the
competitive reference, profiled and compared on the *S. pyogenes* bin only. Each arm has 66
host pairs, all compared in every row. The same-strain threshold is popANI 0.99999.

| Arm | Depth | Median popANI | Same-strain pairs | Median compared fraction |
|---|---|---|---|---|
| `no_spike` | 0 | 0.99992 | 0% | 0.013 |
| `per_host` | 1e5 | 0.9973 | 0% | 0.047 |
| `per_host` | 2e5 | 0.9957 | 0% | 0.30 |
| `per_host` | 4e5 | 0.9948 | 0% | 0.64 |
| `shared_mix` | 1e5 | 0.99939 | 0% | 0.29 |
| `shared_mix` | 2e5 | 0.99983 | 0% | 0.64 |
| `shared_mix` | 4e5 | 0.99995 | 0% | 0.80 |
| `shared_single` | 1e5 | 0.99998 | 1.5% | 0.26 |
| `shared_single` | 2e5 | 0.999995 | 74% | 0.60 |
| `shared_single` | 4e5 | 0.999997 | 85% | 0.77 |

- `per_host` median popANI falls with depth (0.9973 to 0.9948) while the compared fraction
  rises to 64% at 4e5: different strains, increasingly visible.
- `shared_single` reaches 74% and 85% same-strain pairs at 2e5 and 4e5.
- `shared_mix` stays below the same-strain threshold (popANI 0.99995 at 4e5, 0 same-strain
  pairs), as expected for a two-strain mix.
- `no_spike` covers 1.3% of the reference, down from 2.0% with the single-genome reference
  (wave 4 rerun, job 1665732, code `773c45b`). The competitors are one genome of each other
  streptococcal species in `reference/strains` (`strain_competitors`), the plan's fallback for
  a background above about 1%. The background is still above that line. Not checked: it may
  come from streptococci with no genome in `reference/strains` (for example
  *S. parasanguinis*, *S. infantis*, *S. vestibularis*, which are in `hmp-target`), or from
  regions conserved across the genus.
- Against the single-genome reference, every arm's compared fraction fell by 2 to 5 points
  and `shared_single` at 2e5 rose from 64% to 74% same-strain pairs; the arms' order is
  unchanged.

### Mapping fixes found in the rerun

- 4 SF370 runs (DRR035018, DRR035025, DRR035030, DRR035050) are single-end.
- 7 per-host NGAS runs (SRR16598xx) are mis-split by the deposit: 151 and 51 bases, with read
  1 carrying 50 bases of mate 2.
- `strain-map` now probes the layout (single, paired or paired-local) and fails loudly on
  near-zero concordant pairing.

### The same runs on the TR side

A check of the isolate pools at the 25 ladder loci (2026-12-05) found no artefact:

- **Mis-split NGAS runs add no alleles.** `alleles` cuts reads to 100 bases
  (`--max-read-length 100`), which drops read 1's 50 foreign bases before any call. Per run and
  locus, the mis-split runs have 1.07 alleles and a modal share of 0.992, against 1.22 and
  0.991 for the good per-host runs.
- **They cost yield.** Read 2 is 51 bases and rarely spans a locus, so a mis-split host gives
  about 0.55 times the spanning fragments per drawn pair (0.107 against 0.194 per 1,000 pairs)
  and measures fewer ladder loci (10.3 against 13.8 at 4e5). This lowers `per_host`'s
  measurability; it does not add divergence.
- **The `per_host` signal does not rest on them.** The hosts with good runs alone give
  p <= 0.02 at 5 of 12 locus-depth tests. One host, SRS024375 (NGAS769), carries distinct
  modal alleles at L000198, L000953 and L018008, read as a real strain difference.
- **Single-end SF370 runs are not under-yielded.** Their hosts give 0.213 spanning fragments
  per 1,000 drawn pairs against 0.193 for the paired hosts, and reach the same number of loci
  (13.75 against 13.25 at 4e5).

## HMP within- against between-subject results

`subjects.tsv`. Primary metric `frac_diff`, secondary `mean_jsd_excess`; `q` is BH within site,
metric and `loci`. The p floor is 1/1001. `auc` is P(between > within). Rows below are
`loci == selected`, `metric == frac_diff`.

| Site | Genus | Within / between pairs | AUC | `q` |
|---|---|---|---|---|
| stool | all (pooled) | 14 / 806 | 0.96 | NA |
| stool | *Bacteroides* | 14 / 806 | 0.96 | 0.004 |
| stool | *Parabacteroides* | 12 / 524 | 0.87 | 0.004 |
| stool | *Alistipes* | 13 / 646 | 0.74 | 0.004 |
| tongue dorsum | all (pooled) | 12 / 691 | 0.76 | NA |
| tongue dorsum | *Prevotella* | 12 / 690 | 0.78 | 0.003 |
| tongue dorsum | *Streptococcus* | 11 / 664 | 0.76 | 0.003 |
| tongue dorsum | *Fusobacterium* | 11 / 671 | 0.73 | 0.003 |
| subgingival plaque | all (pooled) | 2 / 19 | 0.37 | NA |

- Stool and tongue dorsum show shared alleles within a subject: within-subject pairs differ at
  fewer loci than between-subject pairs, and the genera listed pass at q < 0.05.
- Subgingival plaque has only 2 within-subject pairs. Its rows are uninformative.
- Many genera have too few loci or pairs for a call (AUC 0.5, q near 1).

Figure `subjects`: per site and genus, the per-pair `frac_diff` within subject and between
subjects, with AUC and `q` printed beside each genus.

## Open items for the user

- **Species and panel for a detection limit.** A species with more genomes (so more panel
  loci), or pooled runs, so that 10 informative loci are reached. Not decided.
- **inStrain background.** With the competitive reference `no_spike` covers 1.3% of the
  reference, still above the 1% line. Adding the `hmp-target` streptococci with no genome in
  `reference/strains` as further competitors is the next step if the line is to be met. Not
  decided.
- **Freezing.** Depths, σ, `ladder_min_informative`, `ladder_min_excess` and the detection
  rule are adopted, not frozen.

The exploratory TR comparison has its own page, [explore.md](explore.md).

# Contracts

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

`analysis, arm, arm_b, depth, loci, binned, n_loci, n_measurable, n_informative,
median_reads, median_jsd_excess, median_informative_excess, frac_p05, p_acat,
median_within_median, median_within_excess, auc, auc_lo, auc_hi, u, p`

- `analysis` is `arm`, `contrast` or `background`.
- `arm` rows: one per arm × depth × `loci` × `binned`. `n_informative` counts the measurable
  loci with `jsd_obs > 0`. `p_acat` is the ACAT (Cauchy) combination of the informative
  loci's `p_perm`; `median_informative_excess` is the median `jsd_excess` over them;
  `frac_p05` is the fraction of the measurable loci with `p_perm < 0.05`. `arm_b`, `auc`,
  `auc_lo`, `auc_hi`, `u`, `p` are empty.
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

## inStrain baseline

`baseline-ladder.tsv`: `arm, depth, n_pairs, n_pairs_compared, median_popANI,
frac_same_strain, median_compared_frac`, from inStrain `profile` and `compare` on BAMs mixed to
the same `pairs` as `ladder-design.tsv`.

The index holds the *S. pyogenes* reference `strain_reference` (`GCF_001267805.1`) and
competitor genomes (`strain_competitors`): for each other *Streptococcus* species in
`reference/strains`, its lowest accession. This is the plan's fallback for a `no_spike`
background above 1%. Each genome is its own `.stb` bin (bin = accession), bowtie2 sends each
read to its best hit across genomes, and `profile` covers only the reference bin's scaffolds
(`--genome`, passed to inStrain as `--scaffolds_to_profile`): profiling the competitors too
made a tongue-dorsum host's profiles exceed the 1 h task limit, and their reads only need to
be kept off the reference. A BAM with no mapped reads on the reference gets an empty profile.
`compare` is run with
`--genome <strain_reference>` (inStrain 1.12.2's own flag, in `inStrain compare --help`) and
the summary keeps that bin's rows, so `median_compared_frac` is relative to the *S. pyogenes*
genome. Arms, hosts, strains, loads and thresholds are unchanged. The index changes, so every
`ISOLATE_MAP` and `HOST_MAP` task reruns.

The exploratory TR comparison tables (`explore-*.tsv`) are described in
[explore.md](explore.md).
