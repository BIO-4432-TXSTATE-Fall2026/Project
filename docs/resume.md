# Resume: making the TR-entropy study sound and falsifiable

Handoff for the next agent. Written 2026-12-01. Not committed.

The full original plan was in
`/private/tmp/claude-501/-Users-andrew-orca-Project/e5e13b53-2dd5-4034-b0a4-72cae65befab/scratchpad/science-fix-plan.md`.
Its section 6 is a dated decision and execution log. Scratchpads can be cleared, so the
essentials are repeated here.

## 1. Why this work exists

A review found that the small-dataset pilot could not fail by construction:

- **F1, masked genomes.** Kit, bongori and misclassified genomes came from the
  Kraken2-masked `slacken` library. 62% of kit loci were `X` runs.
- **F2, spike class zero by construction.** The spike "contaminant" class was 7 draws from
  one simulated pool, so its cross-sample diversity was 0 by construction.
- **F4, genuine taxa looked clonal.** Target loci were 3-copy, 12 bp repeats.
- **F5, anchor SNPs split loci.** Grouping needed identical anchors, so a SNP in an anchor
  split a locus.

Scientific rules for all further work:

1. No comparison may have its outcome fixed by how the data were built.
2. Pre-register the direction, statistic, threshold and failure criterion.
3. Use real positive and negative controls.
4. Freeze on a discovery split, then confirm once on a held-out split.
5. Log every deviation with its date and what had been seen at that point.

## 2. User decisions

| ID | Decision |
|---|---|
| D1 | Unmasked genomes per accession from NCBI. Public, free and open (FTP over HTTPS, no key). |
| D2 | Polymorphism-first panel: loci known to vary between strains of a species. |
| D3 | Real contaminant source: 1000 Genomes phase 3 unmapped reads (not started). |
| D4 | Contaminant reference genomes chosen from the data, by abundance in a D3 pilot (not started). |
| D5 | Statistic: aggregated discordance, pre-registered in `docs/pipeline/premise.md`. |
| D6 | Still open: spike redesign. Spikes are for method validation only, never a class. |
| D7 | Still open: classifier. The plan recommends deferring it until the hypotheses are confirmed. |
| D8 | Still open: baseline and external test. The plan recommends Squeegee as the baseline, and Gihawi as discussion only. |

The user also asked that every change be committed and pushed, except this file.

## 3. Done and pushed (origin/main at `70616b7`)

- **Pilot docs superseded.** The pilot docs are marked superseded and the wrong claims are
  corrected (`e32e890`).
- **inTRuder guard.** `trf find` fails on `X` input and drops calls with non-ACGT tracts
  (inTRuder `5b71a09`, pin bump `24d4abd`).
- **Catalog ACGT checks.** `loci.py` stops on an `X` or a non-ACGT tract. A non-ACGT base in
  an anchor or the padding drops the locus and counts it as `gap_drops`. `panel.py`
  asserts the output is pure ACGT (`73b5602`).
- **`ncbi` dataset class and HTTP provider.** The kit, kit-heldout, bongori and
  misclassified specs are recreated from NCBI (`1919403..6bf9bb0`).
- **The user's own work**, committed at their request:
  - spike tiers (held-out batches, S. bongori stutter): `4fe42a9`;
  - the kit-heldout role: `9d068dd`;
  - a flowchart trim: `f86e90a`. The trim may have been unintended, since the flowchart
    lost its title and its "How to read it" section. Ask the user.
- **SNP-tolerant grouping and the polymorphism filter.** `--anchor-mismatches` defaults to 2
  in the workflow. The `panel` polymorphism filter keeps a locus for a species with at
  least 10 genomes when it is in at least half of them with at least 2 tract lengths. The
  rule is identical for every species, S. bongori included (`ef7689c..1ddd7cd`).
- **Strain genome sets.** The `assemblies` command, and `reference/strains`: 334 complete
  RefSeq genomes of 19 species (NCBI resolves S. bovis to S. equinus).
  `reference/bongori` is 12 genomes including NCTC 12419. The strains spec drops J4211,
  which `misclassified` already holds (`d80f1dc..154e86b`, `699f950`).
- **Premise gate pre-registered.** In `docs/pipeline/premise.md` (`c4ac7c6`, amended
  pre-data in `e0fba4f`). `alleles_mismatches` is now 2, to match the grouping.
- **Spike check fix.** `spike-check` now accepts held-out genomes (`75fedbf`). The spike
  tests run in a temporary directory, which stops `spike-recruitment.tsv` landing in the
  repo root (`f18ab16`).
- **Premise analysis.** `hmp_project entropy premise` and the pipeline part `premise`
  (`d5e5a38`, `071ce88`). The worker's readings of ambiguous points are in its docstring.
- **Discovery split.** `hmp_project split`, plus specs `hmp/{stool,tongue-dorsum}-{discovery,confirmation}`:
  - stool: 42 discovery and 97 confirmation;
  - tongue dorsum: 38 discovery and 90 confirmation;
  - plaque: all 7 are discovery.

  The site in `samples.tsv` drops the suffix (`5ea203d..cb1c91f`).
- **Method controls.** The pipeline part `controls`, which feeds `premise`
  (`deb6388..70616b7`):
  - diverse: `reference/control-diverse`, 10 S. pneumoniae and 10 S. agalactiae genomes
    that are in no reference spec;
  - clonal: `clonal-01` to `clonal-10` from NCTC 12419, simulator seeds 1–10;
  - 1e5 read pairs each.

Tests at `70616b7`: 413 unit tests passed, 56 workflow tests passed, lint clean.

## 4. Results so far (reference data and controls only; no gate data read)

- **Catalog on unmasked genomes** (job 1653927):
  - 0 non-ACGT bases in `tr-panel.fa`;
  - single-base rows: kit 35, down from 18,665;
  - every role has a tract median of 12 bp at 3–4 copies.
- **Caller accuracy on the 30 unmasked kit genomes** (job 1656631):
  - mean exact fraction 0.992 at 1e5 read pairs;
  - lowest is Flavobacterium branchiophilum, about 0.91.
- **S. bongori stutter on unmasked loci:** 2 of 11,460 reads off-modal, almost all on loci
  of 24 bp or less.
- **Polymorphic catalog** (job 1658365, results on leap2 in `results/catalog/`): only 0–9
  core polymorphic loci per species, S. bongori 3, and 255 polymorphic member rows in all.
  The premise gate needs 20 loci per sample, so as built nothing is evaluable.
- **Diagnosis: the finder-based filter misses most variation.** A strain whose allele
  contracted below the finder's roughly 3-copy minimum gets no call, so it reads as
  "absent", not as a second allele. A throwaway check genotyped each locus from its
  anchors (exact match, both strands) across the local strain genomes. Script:
  `.../b7d5a335.../scratchpad/g2pre/anchor_poly.py`. The run was stopped after 10 of 19
  species:

  | Species | Core loci (finder) | Core loci (anchors) | Polymorphic (finder) | Polymorphic (anchors) |
  |---|---|---|---|---|
  | C. coli | 68 | 121 | 2 | 27 |
  | P. gingivalis | 47 | 87 | 2 | 19 |
  | P. melaninogenica | 57 | 78 | 0 | 14 |
  | Segatella copri | 86 | 122 | 9 | 42 |
  | S. agalactiae | 70 | 108 | 2 | 24 |
  | S. dysgalactiae | 51 | 83 | 1 | 17 |
  | S. constellatus | 34 | 55 | 0 | 7 |
  | S. anginosus | 23 | 40 | 0 | 2 |
  | F. nucleatum | 46 | 41 | 1 | 8 |

  The other 9 strains species and S. bongori are not yet checked. F. nucleatum genomes now
  split across NCBI's new names (F. vincentii and others). Under the pre-registered rule
  (species = the current NCBI name), some of them fall below 10 genomes and become
  ineligible. This is accepted and is to be reported.

## 5. Fix before the next long run (each of these otherwise forces a re-stream of HMP)

Streaming HMP through the gate takes hours. Anything that changes which reads the gate
keeps forces it to run again. So settle all of the following first:

1. **Gate on the broad locus set, not the polymorphic panel.** This is the most important
   item. `panel` now filters `tr-panel.fa` down to the polymorphic loci, and
   `TR_FILTER` / `TR_GATE` / `CONTROL_GATE` gate on `tr-panel.fa` (`workflows/main.nf`).
   So any later change to locus selection would mean re-streaming every sample.
   - Write two FASTAs. The gate should use the human-screened loci before the polymorphism
     filter.
   - Apply the polymorphism selection downstream. The `premise` analysis already selects by
     `poly_status`.
   - The allele caller then also needs the full table, or `premise` needs one that keeps
     every row with its `poly_status`.
2. **Genotype the polymorphism filter from anchors.** Add a catalog step that genotypes
   every locus in every reference genome from its anchors. Use the same tolerance as the
   caller (`alleles_mismatches = 2`, both strands), and treat a found anchor pair with any
   inter-anchor length, including 0–2 copies, as present. `panel` then counts genomes and
   lengths from that table, not from `rep_length` of finder calls. Apply it identically to
   every species, S. bongori included.

   This corrects how a pre-registered rule is measured, before any data. Log it as a
   pre-data deviation in the decision log and in `docs/pipeline/premise.md`'s run record.
   Re-check the per-species counts. If many species are still under about 20 polymorphic
   core loci, stop and ask the user. Do not lower `L = 20` without the user's explicit
   approval, even pre-data.
3. **Add the contaminant references to the catalog first (D3/D4).** The plan picks
   contaminant genera from a 1000G-unmapped pilot. If those genomes join the catalog after
   HMP is streamed, locus IDs renumber, and new loci could change grouping. Either run the
   D3 pilot first (a taxonomic screen of about 100 1000G phase 3 unmapped BAMs, keeping
   100 bp read groups, and recording center and date), or ask the user to accept a later
   re-call.
4. **Decide on the read-length ceiling.** `loci_max_rep_length = 60`: with 100 bp reads and
   two 20 bp anchors, longer tracts cannot be spanned, and 1,227 groups are dropped as too
   long. Polymorphic loci tend to be longer. Optional: the plan's WP2.3, flanking-read
   lower bounds in `alleles.py`.
5. **Make the clonal control cohort deep enough.** Confirm the Salter S. bongori runs give at
   least 5 runs with at least 20 eligible polymorphic loci once the panel is fixed. With
   only 3 polymorphic bongori loci today, the control is not evaluable.

## 6. Run order after the fixes

1. Rebuild the images (`gh workflow run containers.yml --ref main`), then on leap2:
   `git pull --ff-only`, `git submodule update --init`, and
   `rm -f work/singularity/*project-*-latest*`.
2. `--pipeline catalog -resume` (about 45–90 min). Check `tr-panel-species.tsv`,
   `tolerant_merges` and `gap_drops`, and that there are 0 non-ACGT bases.
3. Run the discovery filter, alleles and entropy, with Salter included:

   ```sh
   sbatch -p shared -c 1 --mem=4G -t 2-00:00:00 -J nf-filter -o nf-filter-%j.log \
     --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline filter,alleles,entropy \
       --filter_body_sites subgingival-plaque,stool-discovery,tongue-dorsum-discovery \
       --filter_sra_specs contaminants/salter-reads \
       -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
   ```

   Check that `entropy` runs only what premise needs (`samples.tsv`, the stutter profile),
   or run `premise` on the published tables.
4. `--pipeline controls,premise`. Then read `results/premise/premise-gate.tsv`. The method
   controls must pass first: diverse reads diverse, clonal reads clonal. The verdict is
   `pass`, `fail`, `invalid` or `not_evaluable` by the pre-registered rules. Report a fail
   as a result. Never change loci or thresholds after seeing it.
5. Only after that: H1 and H2 (plan WP5), the confirmation split once, and then the
   classifier, baseline and external test, per D7 and D8.

## 7. Operational notes

- **Plan workers.** The plan asks for Sonnet workers at medium effort, in worktrees, with the
  orchestrator reviewing diffs and deciding gates. When merging a worker branch:
  - cherry-pick its commits onto `main` (a worktree branch cannot be rebased);
  - never pipe `git merge` / `git cherry-pick` through `tail` inside an `&&` chain, because
    that hides failures;
  - clear a stale sequencer with `git cherry-pick --quit`.
- **Lint scope.** `pixi run lint` also scans `.claude/worktrees/`. Use
  `ruff check --exclude .claude .` to check `main` alone.
- **Workflow tests.** `pixi run test-workflow` takes about 6–10 min. Never run two copies at
  once, because they collide in `.nf-test`.
- **Cluster.** Use detached `sbatch` only. leap2 drops with the VPN, so polls must tolerate
  ssh failure. Any spike or entropy run needs
  `--filter_sra_specs contaminants/salter-reads`.
- **Backups on leap2.** `results-pilot/` holds the masked-pilot outputs. `results-g1/` holds
  the unmasked catalog, spike check and stutter.
- **Manifests.** Files in `manifests/` come only from `pixi run new` / `pixi run sync`.
- **Local scratch.** Genomes synced for checks live in
  `.../b7d5a335.../scratchpad/{wp2b,controls,ncbi-check}/`.
- **Commits.** One-line messages with a type prefix and no attribution. Never force push.
  No PRs or issues unless asked.

## 8. Execution log (plan `~/.claude/plans/i-want-to-critique-fluttering-moore.md`)

- 2026-12-01. User decisions C1(b) C2(a) C3(b) C4(b, δ=0.05) C6(a) C7(a) C8(b) C9(a) C10 defer.
  Deleted docs pages: deletion committed (`36c4577`). Flowchart trim `f86e90a`: intended.
  Logged in premise.md run record (`9a6e435`). Seen: no gate data.
- WP-R1: 274/274 SRS mapped to RANDSID via BioSample `submitted subject id`; cMD
  HMP_2012_sample.tsv agrees 273/273 (missing SRS023176, a singleton subject). Visit known for
  only 129. Subjects with ≥2 samples: stool 43, tongue 37, plaque 2. Scratch:
  `.../c91b3c4f.../scratchpad/wp-r1/`.
- WP-R2: HMP S3 `HHS/HMSMCP/HMP.ab.txt.bz2` (MetaPhlAn v1) covers all 274; no rows for
  S. constellatus, gallolyticus, equinus, C. coli, Salmonella. Read counts from HMSCP metrics
  (median 98.7M). Scratch: `.../wp-r2/`.
- WP1 (baseline at 70616b7): 413 passed/4 skipped, 56 workflow passed, lint clean. Cluster
  catalog matches resume §4 except 20 strain species (1 F. vincentii genome), not 19.
  tr-loci.tsv 63,743 member rows; tr-panel.tsv 25,633 loci.
- Wave 1 launched (worktrees): WP2 broad gate; WP3 ANI species; WP9 subject split + guard;
  WP5+6 caller anchor-index candidates + 100 bp truncation; WP4 genotyper core + transitive
  guard. Research: WP-R3 same-strain SRA sets; D3/G3 scoping. WP-R4 congeners still running.
- Orchestrator design choices (pre-data, to log in premise.md with WP10):
  - gate = all human-screen-passing loci (human screen is fixed, so it never changes gating);
  - split = one global draw over subjects of stool+tongue, stratified by "≥2 samples at a
    site", seed 1, 30%; unmapped SRS = own subject; plaque all discovery (descriptive);
  - one sample per subject per cohort = lowest SRS accession (visit known for only 129/274);
  - within-subject test pooled over (subject, species) pairs across sites, ≥10 pairs.
- WP-R3 (same-strain SRA sets; scratch `.../wp-r3/runs.tsv`): meets ≥5 runs/≥2 BioProjects:
  P. melaninogenica ATCC 25845 (7 runs, 4 BioProjects); F. nucleatum ATCC 25586 (5 runs,
  3 BioProjects, only 3 independent cultures); S. sanguinis SK36 (7 runs, 2 BioProjects,
  marginal); S. anginosus ATCC 33397 (5 runs, 5 BioProjects); P. gingivalis W50 (6 runs, 3
  BioProjects, stock-variation study). Partial: S. salivarius ATCC 7073 (4), S. copri DSM 18205
  (4), C. coli CFSAN032805 (20 runs, all FDA). None: S. mitis, S. oralis, S. agalactiae,
  V. parvula. Matters for the clonal floor of the cohorts that look evaluable: P. melaninogenica
  and F. nucleatum are covered; S. copri, S. salivarius, S. mitis and V. parvula are not.
- D3/G3 scoping (draft `.../scratchpad/d3/g3-draft.md`): s3://1000genomes phase3 low-coverage
  unmapped BAMs, 2,535 samples, 926 GB; 1,251 eligible (≥1M reads in 100/101 bp RGs, ≥80%,
  ≤1 GB). 100 BAMs ≈ 28 GB, stratified center×release date, Random(1). Kraken2 PlusPF-16GB
  from s3://genome-idx, ~20–40 core-h. Draft G3: genus qualifies with ≥10 samples ≥1,000
  reads, ≥2 centers, E_g ≥ 20 expected loci covered in ≥3 samples, not an HMP target genus;
  pass ≥5 genera, 3–4 marginal (second tranche), ≤2 fail. Flag: G2's 20-loci-per-sample rule
  is likely unreachable for contaminants; H1 may need a cross-sample per-locus statistic.
- 2026-12-01 user: C8 changed to **postpone D3** (G3 draft kept in scratch). H1 decided now
  (no contaminant alleles seen): primary = per-locus LOO discordance (m=5 covering samples,
  1 fragment each, R=200; taxon score = mean over ≥10 eligible loci), JSD excess secondary;
  same polymorphic-core rule on both classes (taxon needs ≥10 genomes in its ANI cluster →
  kit/contaminant species need strain sets); <3 evaluable contaminant taxa → H1 not evaluable
  (waits for D3); pass = one-sided MW over taxa + lower CI > δ=0.05, each contaminant taxon
  within δ of clonal floor, in-background controls first. Found: current H1 locus selection is
  asymmetric (kit species ineligible → monomorphic loci kept), so H1 could pass by construction.
- WP-R4: congener set option A 1,700 NCBI reference genomes (6.73 Gbp; HMP oral/gut genera
  alone 763 / 2.13 Gbp); option B 1,737 with a fallback per species. `assemblies` needs a genus →
  species (incl. species-group nodes) mode with reference-only and an any-level fallback.
  Scratch `.../wp-r4/congeners.tsv`.
- WP3 local skani (reference genomes only): 21 control-diverse genomes ≥99.9% ANI to panel
  genomes (several exact duplicates) → ask user. S. copri 4 clusters, F. nucleatum 4, S. mitis
  11, S. oralis 10, P. melaninogenica 4; 7 chained clusters.
