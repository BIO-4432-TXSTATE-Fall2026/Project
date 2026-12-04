# Protocol, version 2

Draft, not frozen. Written 2026-12-03. It becomes binding when the items under
[Open before freezing](#open-before-freezing) are settled and the commit is recorded here; a
change after that is a deviation, logged with its date and what had been seen.

## Why a version 2

- **The pilot's contaminant class builds in the answer.** A simulated spike-in is one genome
  shared by every host, so its between-sample diversity is zero by construction. A classifier
  trained on it against HMP learns how the cohorts were built (see Design leak in
  [pipeline/classify.md](pipeline/classify.md)).
- **There are no hard contaminant labels.** The Salter runs are real but far too shallow: kit
  genera give 0 to 4 fragments per run. Unmapped reads from human WGS are not labels either:
  they mix reagent contamination, index hopping from other libraries and misassigned human
  reads, and index hopping from a diverse library would look genuine.
- **The method needs a shared source, not a single strain.** See
  [What the method needs](pipeline/entropy.md#what-the-method-needs).

## Claim

> Between-sample TR divergence detects a source shared across samples, including a
> multi-strain one, down to depth X, and does not flag host-specific populations. That
> reagent contaminants form such a shared source is an assumption.

## Design principle

Every label is true by construction. The positive and negative arms differ only in how strains
are arranged across samples, not in genus, depth, read source or pipeline.

## Primary analysis

- **Headline:** the between-sample shared-source test, `jsd_excess` with its permutation p
  (`p_perm`). Its null comes from shuffling samples, so it needs no contaminant labels.
- **Secondary:** the within-sample metrics (`within_excess`, `within_median`). A shared mix of
  several strains is diverse within each sample, so these would read it as genuine.
- **Classifier:** not the headline. If kept, it is exploratory and is never trained on
  simulated spike-ins.

## Controls

### Real-read mixing ladder

Real reads from isolate runs, mixed into the same HMP hosts. `spike-mix` already mixes in
allele-table space, which equals mixing reads; it takes the isolates' fragments in place of
simulated ones.

| Arm | Construction | Expected |
|---|---|---|
| Shared single strain | Strain A in every host | shared |
| Shared multi-strain mix | A + B (+ C ...) in fixed proportions in every host | shared |
| Per-host strains | a different strain of the same species in each host | not shared |
| No spike | host reads alone | not shared |

- **One species** across all arms, so genus cannot predict the label.
- **A different run per host.** In the shared arms each host takes a different run of the same
  strain, so run varies in every arm and only the per-host arm varies the strain.
- **Load varies by host**, as real contamination does, and every arm runs over the depth
  titration. The shared-mix arm's detection limit is the number to report.
- **The species is absent from the hosts**, or its loci's background in the no-spike arm is
  measured and reported.

In hand: *S. pyogenes* SF370 and M3B, 12 runs each (`reference/isolate-clones`), enough for
the two shared arms. The per-host arm needs one strain per host, which is a new manifest.

Limits: isolate reads come from other platforms and read lengths than HMP (trimmed to 100 bp),
so the comparison that counts is between arms, not against genuine taxa. Mixing after
sequencing leaves out extraction, PCR and index hopping. Cultured strains are few generations
from their founder.

### HMP within-subject against between-subject

Run on tongue dorsum and stool, discovery split. Tongue dorsum alone has about 12
within-subject pairs. Samples of one subject share that person's strains: a real, multi-strain, shared source.
Samples of different subjects should not. This tests detection of a real shared mix without
simulation, and the assumption that genuine strains are host-specific. Strain persistence
within a person is strong but not perfect, so this is a strong expectation, not a hard label.
Strain-sharing studies set their same-strain thresholds the same way (Valles-Colomer et al.
2023).

## Roles of the existing pieces

- **Simulated spike-ins:** caller accuracy (`spike-check`) and depth titration only.
- **Stutter null:** if `within_excess` is kept, the null is fitted leaving one clone out across
  every real clone (the isolates and *S. bongori*), not on *S. bongori* alone.
- **Salter and human-WGS unmapped reads:** observational. They are reported as consistent or
  inconsistent with a shared source, never used as labels.

## Baseline

inStrain `compare` on the same arms and HMP pairs, chosen 2026-12-03 over StrainPhlAn 4 and
over the pilot's earlier recommendation of Squeegee, which flags taxa found across samples from
unrelated environments rather than testing strain sharing. It answers the question a reviewer
will ask first: what TR alleles add over SNP-based strain sharing. Possible advantages, none
established: lower depth, multi-strain mixes, a smaller panel. Lou et al. (2023) already used
strain sharing to find contamination within a study; the reagent-lot case is this project's.

## Splits

Develop on the discovery split. After freezing, run once on the confirmation split
(`hmp/*-confirmation`, held out by subject).

## Open before freezing

- The pass and fail criteria of each arm and of the HMP test: direction, statistic, threshold.
- The per-host species and its strain set.
- The depth grid, the per-host load distribution and the number of hosts per arm.
- Whether the classifier is kept as exploratory (default: kept, retrained without spike-ins).

## References

- Lou et al. 2023, Using strain-resolved analysis to identify contamination in metagenomics
  data, *Microbiome*. <https://pmc.ncbi.nlm.nih.gov/articles/PMC9979413>
- Valles-Colomer et al. 2023, The person-to-person transmission landscape of the gut and oral
  microbiomes, *Nature*. <https://pubmed.ncbi.nlm.nih.gov/36653448/>
- Salter et al. 2014, Reagent and laboratory contamination can critically impact
  sequence-based microbiome analyses, *BMC Biology*. <https://doi.org/10.1186/s12915-014-0087-z>
