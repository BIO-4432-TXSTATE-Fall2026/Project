# Entropy of allele distributions

The entropy stage turns allele tables into per-locus within-sample entropy and
between-sample Jensen-Shannon divergence, and tests whether genuine taxa and contaminants
differ. The library is `src/python/hmp_project/entropy/`; its thresholds are in
`params.py` and are repeated as `entropy_*` params in `nextflow.config`, which a test keeps
equal.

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

Changing any value after the first tongue, stool or Salter result is a deviation and has
to be reported as one; the sensitivity grid is the pre-declared way to show how much the
choice matters.

Commit: `ae6ad5ef947bdddb5c4b7077622de648be0f0ac9`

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
