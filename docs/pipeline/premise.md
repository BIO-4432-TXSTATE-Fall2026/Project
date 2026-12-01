# Premise gate (G2)

The study rests on one premise: at read-resolvable TR loci, genuine taxa carry different
strains in different hosts, so their allele lengths disagree across hosts more than the
alleles of one clone do. The premise gate tests that before any contaminant comparison is
read. If it fails, TR length at these loci does not carry strain identity, and the result is
reported as such. Loci, thresholds and the statistic below are not changed to rescue it.

Everything on this page is fixed before the gate's data are read. A change after that is a
deviation, recorded in the run record with its date and what had been seen.

## Data

- **Loci.** The panel's loci with `poly_status = polymorphic` for the species being tested
  (see [catalog.md](catalog.md)): core in at least half of the species' complete genomes and
  carrying at least two tract lengths among them. Built with `loci_anchor_mismatches = 2`
  and called with `alleles_mismatches = 2`, so the caller tolerates the same anchor
  divergence the grouping does. A locus whose member genomes span more than one species is
  excluded, because its fragments cannot be attributed to one species.
- **Genuine cohorts.** One cohort per species and body site: the HMP samples of the
  discovery split (subgingival plaque, and the seeded 30% discovery draw of stool and
  tongue dorsum). The confirmation remainder is not read.
- **Clonal control.** *S. bongori* NCTC 12419 across the Salter runs
  (`contaminants/salter-reads`), every kit and dilution, at the *S. bongori* polymorphic loci.

## Statistic: aggregated discordance

For each sample `h` of a cohort and each locus `l` of the species:

1. **Consensus.** The leave-one-out consensus `c₋ₕ(l)` is the most common per-sample modal
   allele among the other samples of the cohort that cover `l` (at least one fragment). A
   tie goes to the shorter allele. A locus covered by fewer than two other samples has no
   consensus.
2. **Eligible sample.** A sample is eligible if at least `L = 20` loci have a consensus and
   at least one fragment in it.
3. **Discordance.** In each of `R = 200` draws (seed 1), take `L` of the sample's eligible
   loci without replacement, and one fragment at random from each, weighted by its read
   count. The draw's discordance is the fraction of the `L` fragments whose allele differs
   from `c₋ₕ(l)`. `D(h)` is the mean over the draws.

Each sample contributes exactly `L` loci and one fragment per locus, so `D` does not grow
with depth. Stutter and caller error are not subtracted with a model. The control goes
through the same pipeline, so its `D` is the empirical noise floor.

## Test

- **Evaluable.** A cohort is evaluable with at least 5 eligible samples. The control is
  evaluable with at least 5 eligible Salter runs; if it is not, G2 is *not evaluable* and is
  reported as such, not as a pass.
- **Per cohort.** A one-sided Mann–Whitney test of `D` in the cohort's samples greater than
  `D` in the control runs, p from 10,000 label permutations (seed 1). The effect size is the
  difference of medians with a 95% bootstrap interval (2,000 resamples, seed 1).
- **Correction.** Benjamini–Hochberg over the evaluable cohorts.
- **Pass.** At least 3 evaluable cohorts, and q < 0.05 in at least half of them.
- **Fail.** Fewer than half of at least 3 evaluable cohorts reach q < 0.05.

## Controls that must pass first

The gate is read only if both method controls behave. They use reads simulated from
complete genomes with the spike-in simulator, one genome per pseudo-sample, at 1e5 read
pairs each, scored exactly as above against the real control runs.

- **Diverse control.** 10 complete RefSeq genomes each of *Streptococcus pneumoniae* and
  *Streptococcus agalactiae* that are **not** in `reference/strains`, so the loci were not
  selected on them. Each must give q < 0.05. If not, the statistic cannot detect strain
  diversity and G2 is invalid, whatever the genuine cohorts show.
- **Clonal control.** 10 pseudo-samples simulated from NCTC 12419 alone. They must not
  exceed the real control runs (one-sided p ≥ 0.05). If they do, the simulation inflates
  discordance and the diverse control is not evidence.

## Cross-check

Published strain-level work on HMP (Truong et al. 2017; Lloyd-Price et al. 2017) finds
strains largely host-specific in stool and between-host strain distances above within-host
ones at oral sites. A G2 result is compared with those findings per species where they
exist. Disagreement is reported. It does not change the gate.

## Run

The `premise` pipeline part runs `hmp_project entropy premise` over the published
`alleles/alleles.tsv`, `catalog/tr-panel.tsv`, `catalog/genome-taxa.tsv` and
`entropy/samples.tsv`, and publishes to `results/premise/`:

```sh
pixi run pipeline --stage pipeline --pipeline premise \
    --premise_control_alleles control-alleles.tsv --premise_control_groups control-groups.tsv
```

The thresholds are the `premise_*` params in `nextflow.config` (`premise_l`, `premise_r`,
`premise_min_samples`, `premise_n_perm`, `premise_n_boot`, `premise_seed`, `premise_alpha`,
`premise_min_cohorts`, `premise_pass_share`), equal to the values above; a test keeps them
equal to `src/python/hmp_project/entropy/params.py`. The method controls are optional files:
`control-alleles.tsv` has the allele table's columns for the pseudo-samples, and
`control-groups.tsv` has `sample, control_group`, where the group is `diverse:<species>` or
`clonal`. Each group is a cohort scored like a genuine one, against the real control runs.
Without both files the verdict is `pass_pending_controls` or `fail_pending_controls`.

A locus belongs to a species when a member row of one of its genomes is `polymorphic`; a locus
whose member genomes span more than one species is excluded, and the gate table counts them.
Cohorts are named `<species>@<site>`, the control `control:<species>` and a method control by
its group.

| File | Columns |
|---|---|
| `premise-samples.tsv` | `cohort`, `kind` (`genuine`, `control`, `diverse`, `clonal`), `sample`, `eligible_loci`, `D` (`NA` when not eligible) |
| `premise-cohorts.tsv` | `cohort`, `kind`, `n_samples`, `n_eligible`, `median_D`, `control_median_D`, `diff` with `ci_low` and `ci_high`, `p`, `q`, `evaluable` |
| `premise-gate.tsv` | `verdict`, `genuine_verdict`, `n_evaluable`, `n_significant`, `controls`, `control_evaluable`, `n_control_eligible`, `n_loci_multispecies`, and the parameters used |

`verdict` is `pass`, `fail`, `invalid` (a method control failed), `not_evaluable`, or
`pass_pending_controls` / `fail_pending_controls`. `q` is Benjamini-Hochberg over the evaluable
genuine cohorts, and over the evaluable diverse groups for those; the clonal group reports its
raw one-sided `p`. `p` is `(1 + permuted statistics at least the observed) / (1 + 10,000)`.

### Discovery samples

The split is by subject, because HMP1 includes repeat visits and people sampled at both
sites. `hmp_project split manifests/hmp/stool.lock.json manifests/hmp/tongue-dorsum.lock.json`
prints each sample with its part. A sample's subject is its `subject_id` in `hmp/subjects`
([page](../manifests/hmp/subjects.md)); a sample absent from that table (one stool sample) is
its own subject. The subjects of both sites are drawn together, so a person is discovery at
both sites or confirmation at both. Stratum A is the subjects with at least 2 samples at one
site, stratum B the rest; each stratum's sorted subject IDs are drawn with one
`numpy.random.default_rng(1)`, `round(0.3 * len(A))` from A and then `round(0.3 * len(B))`
from B, and a drawn subject's samples are all discovery. `--subject-map` prints the
discovery samples' subjects, which the one-sample-per-subject cohorts and the within-subject
test use.

The specs `hmp/stool-discovery`, `hmp/stool-confirmation`, `hmp/tongue-dorsum-discovery` and
`hmp/tongue-dorsum-confirmation` list exactly those samples: stool 41 / 98 of 139 samples
(28 discovery subjects, 12 with 2 or more samples), tongue dorsum 38 / 90 of 128 (27 discovery
subjects, 10 with 2 or more); 29 discovery subjects in all, and no subject is in both parts.
Subgingival plaque, 7 samples, is descriptive only and all discovery. The `filter` part takes
body sites as lockfile names and refuses any sample of a `*-confirmation` lock, whichever
lock brings it in (the whole-site locks hold them too), unless `--filter_confirmation true`. The Salter runs are filtered too, because the
control cohort and the stutter profile come from them:

```sh
sbatch -p shared -c 1 --mem=4G -t 2-00:00:00 -J nf-filter -o nf-filter-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline filter,alleles,entropy \
          --filter_body_sites subgingival-plaque,stool-discovery,tongue-dorsum-discovery \
          --filter_sra_specs contaminants/salter-reads \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

`entropy/samples.tsv` records the site without the `-discovery` / `-confirmation` suffix, so
the cohorts are `<species>@stool` and `<species>@tongue-dorsum`. The `premise` part then runs
as above.

### Running the method controls

The `controls` part simulates the controls above and publishes their tables to
`results/controls/`: `control-alleles.tsv` (`sample, locus_id, allele_bp, reads`, the allele
table's format), `control-allele-stats.tsv` and `control-groups.tsv` (`sample, control_group`
with `clonal`, `diverse:Streptococcus pneumoniae` or `diverse:Streptococcus agalactiae`).
The diverse pseudo-samples are the 20 genomes of `reference/control-diverse`
([page](../manifests/reference/control-diverse.md)), named by accession. The clonal ones are
`clonal-01` to `clonal-10`, simulated from `GCF_000252995.1` (NCTC 12419 in
`reference/bongori`) with simulator seeds 1 to 10. Every one is 1e5 read pairs, gated with
`catalog/tr-panel.fa` and called with `catalog/tr-panel.tsv` and `alleles_mismatches`, as a
real sample is. The params are `controls_diverse_spec`, `controls_clonal_spec`,
`controls_clonal_accession`, `controls_reads`, `controls_clonal_replicates` and
`controls_seed` in `nextflow.config`.

In one invocation the premise part takes the controls part's tables, with no flags:

```sh
pixi run pipeline --stage pipeline --pipeline controls,premise
```

Run separately, the controls are published first and the premise part is given the files:

```sh
pixi run pipeline --stage pipeline --pipeline controls
pixi run pipeline --stage pipeline --pipeline premise \
    --premise_control_alleles results/controls/control-alleles.tsv \
    --premise_control_groups results/controls/control-groups.tsv
```

The controls part reads the published panel unless `catalog` runs in the same invocation.
Naming `premise_control_*` while `controls` runs in the same invocation is an error.

## Run record

Dated decisions and deviations. Each entry states what had been seen when it was made.

### 2026-12-01: pre-data audit and user decisions

**Seen so far.** No allele, discordance or premise output of any HMP or Salter sample has
been read since the gate was registered. Before it was registered, these had been seen:

- the Salter *S. bongori* stutter profile (2 of 11,460 reads off-modal), which in effect
  reveals the clonal control's `D`;
- the pilot's alleles for the 7 subgingival-plaque samples (masked panel);
- per-species polymorphic locus counts from reference genomes only;
- HMP1 subject IDs per sample, from public BioSample attributes;
- public MetaPhlAn v1 abundances per sample (HMP `HMSMCP`). These are abundance only, with
  no TR data.

An audit found the gate as registered could pass on noise that falls only on the genuine side
(cross-species recruitment, a control on another platform) and was unlikely to be evaluable.
The user decided these amendments before any gate data. They become binding when the
amendment list, the parameters and the frozen panel checksum are committed to this page.

| ID | Decision |
|---|---|
| C1 | Add a specificity filter (drop a species' locus whose anchor pair occurs, within 2 mismatches on either strand, in a genome of another species: the catalog plus RefSeq congeners), and clonal- and diverse-in-background controls that must pass |
| C2 | Species are 95% ANI clusters (skani) over all catalog and diverse-control genomes, not names |
| C3 | Clonal floor: per-species same-strain SRA re-sequencing sets (at least 5 runs, at least 2 submitters) at each species' own loci; Salter is kept as a secondary control. Every read is truncated to 100 bp before calling |
| C4 | A cohort passes only if q < 0.05 and the lower 95% bootstrap bound of the median difference exceeds δ = 0.05 |
| C6 | Subgingival plaque is reported descriptively and excluded from the verdict count |
| C7 | A within-subject versus between-subject test is a co-primary criterion, on discovery subjects only, if at least 10 subjects qualify |
| C8 | The 1000 Genomes unmapped-read depth pilot (G3) runs in parallel with the HMP stream |
| C9 | A locus with more than one anchor hit in any genome of its species is dropped |
| C10 | Spike redesign, classifier and baseline are deferred until after G2 |

The split is redrawn by subject before any stream, because HMP1 includes repeat visits: 17
stool subjects and 17 tongue-dorsum subjects had samples in both splits of the SRS-level draw.
