# The pipeline stage

`--stage pipeline` is the analysis. Its first part, `catalog`, builds the panel of tandem
repeat loci the gate looks for. Its second, `filter`, streams the HMP1 shotgun reads from
S3 through a k-mer gate built from that panel and keeps only the reads that touch a locus,
plus per-sample read counts. The third, `alleles`, measures each kept read's repeat between
the locus's two anchors and tabulates the lengths per sample. The fourth, `spike`, scores
that caller against simulated genomes of known lengths and mixes kit-like batches of them
into the real samples as labelled contaminants, each host with its own draw. The fifth,
`entropy`, reads those allele tables and writes the entropy of every locus, the stutter
profile, and the H1 and H2 tests (`docs/pipeline/entropy.md`). The sixth, `classify`, trains a
contaminant classifier on the entropy tables, scores it against Gihawi's labels, and runs
`decontam` on the Salter dilution series as the baseline (`docs/pipeline/classify.md`). A
further part, `controls`, simulates the premise gate's method-control pseudo-samples, and
`premise` runs the premise gate (G2) on the allele tables (`docs/pipeline/premise.md`).
Protocol v2 adds four parts, each named in `--pipeline` and none in `all`: `ladder` mixes
real isolate reads into HMP hosts and scores them, `subjects` tests HMP within- against
between-subject divergence, `explore` is the exploratory tract-feature comparison, and
`strain` maps the isolate runs and the ladder's hosts onto one reference for inStrain
(`docs/protocol-v2.md`, `docs/pipeline/ladder.md`).

```sh
pixi run pipeline --stage pipeline -profile slurm,apptainer --slurm_queue shared
```

## Why the reads are streamed

The 274 samples are 1.77 TB of `.tar.bz2` across
`manifests/hmp/{stool,tongue-dorsum,subgingival-plaque}.lock.json`, and decompress 3.5–4.1×
to ~6.5 TB of FASTQ. Nothing that size can land. So no sample is ever downloaded: each is
read from S3, decompressed, unpacked and gated in one pipe, and only the hits are written.

That pipe belongs to the project CLI (`hmp_project filter`), not to a shell line in a
module:

```
open_stream(key) → lbzip2 -dc → tarfile (mode 'r|') → bbduk → gzip writer
```

The CLI checks every stage's exit status. A shell pipeline's status is its last command's,
so a transfer dying part way through would hand on the reads that had arrived and look like
a shallow sample. For a cross-sample entropy measurement that is the worst error available,
so `filter` writes nothing unless every stage exited cleanly. (`nextflow.config` also sets
`pipefail` for every task, which closes the same hole in the shell pipes elsewhere.)

Two properties of the tarballs shape the pipe:

- **Member order varies.** `.1`, `.2` and `.singleton` arrive in different orders in
  different samples, so members are routed by name, never by position.
- **Pairs cannot be streamed together.** A mate's partner may be gigabytes later in the
  stream. Every read is gated single-ended instead. The names carry `/1` and `/2`, so the
  survivors re-pair by name later, and there are few enough of them for that to cost
  nothing. bbduk runs with `int=f`, because it otherwise sees `/1` then `/2` and treats the
  stream as interleaved pairs.

## Modules

| Process          | Image     | Does                                                         | Publishes                                   |
| ---------------- | --------- | ------------------------------------------------------------ | ------------------------------------------- |
| `TR_CATALOG`     | `catalog` | One task per `--panel_specs` spec: its TR catalog and BED   | `results/catalog/tr-catalog.<spec>.{tsv,bed}` |
| `TR_LOCI`        | `catalog` | Merge the catalogs into loci; anchors; padded FASTA          | `results/catalog/{tr-loci.tsv,tr-loci.fa,tr-loci-stats.tsv}` |
| `GENOME_SPECIES` | `catalog` | Each genome's genus, role and 95% ANI species cluster        | `results/catalog/{genome-taxa.tsv,control-taxa.tsv,species-clusters.tsv,species-overlap.tsv}` |
| `GENOTYPE`       | `catalog` | One task per spec: every locus's anchor pair searched in every genome | `results/catalog/{genotypes,genotype-genomes}.<spec>.tsv` |
| `TR_SCREEN`      | `filter`  | Screen the loci against a genome spec (run as two aliases)   | `results/catalog/<spec>.screen.tsv`         |
| `TR_PANEL`       | `filter`  | Drop human-screened loci; annotate with the mock screen and taxa; label polymorphism, multicopy and nonspecific loci | `results/catalog/{tr-panel.tsv,tr-gate.fa}` |
| `TR_FILTER`      | `filter`  | One sample: stream, gate, write                              | `results/filter/{reads,counts}/`            |
| `FILTER_SUMMARY` | `filter`  | Every sample's counts in one table                           | `results/filter/filter-summary.tsv`         |
| `TR_ALLELES`     | `filter`  | One sample: anchors in the gated reads, repeat lengths       | (per-sample tables feed `ALLELE_TABLE`)     |
| `ALLELE_TABLE`   | `filter`  | Every sample's alleles and read statistics in two tables     | `results/alleles/{alleles.tsv,allele-stats.tsv}` |
| `SIMULATE_READS` | `filter`  | Paired reads from each kit genome at each depth and as a large pool | (feeds `TR_GATE`)                           |
| `TR_GATE`        | `filter`  | A local FASTQ through the gate (`filter --fastq`)            | (feeds `TR_ALLELES`)                        |
| `SPIKE_CHECK`    | `filter`  | Called alleles against the simulated genomes' true lengths   | `results/spike/spike-check.tsv`             |
| `SPIKE_MIX`      | `filter`  | Kit-like batches of genomes drawn into each host, with labels | `results/spike/{alleles-spiked.tsv,spike-labels.tsv,spike-batches.tsv}` |
| `SAMPLE_TABLE`   | `entropy` | Each sample's source, site or kit, dilution and center       | `results/entropy/samples.tsv`               |
| `ENTROPY`        | `entropy` | Per-cohort locus entropy and per-sample-locus entropy        | `results/entropy/{locus-entropy.tsv,sample-locus-entropy.tsv}` |
| `STUTTER`        | `entropy` | The clone's offset-from-mode profile, the null for within-sample entropy | `results/entropy/stutter-profile.tsv` |
| `HYPOTHESES`     | `entropy` | H1, H2 and the sensitivity grid                              | `results/entropy/{h1.tsv,h2.tsv,h2-pcoa.tsv,sensitivity.tsv}` |
| `CONTROL_GROUPS` | `filter`  | Each pseudo-sample's control group (`clonal`, `diverse:<species>`) | `results/controls/control-groups.tsv`       |
| `PREMISE`        | `entropy` | The premise gate: per-sample discordance, per-cohort tests and the G2 verdict | `results/premise/{premise-samples,premise-cohorts,premise-gate}.tsv` |
| `POOL_ALLELES`   | `filter`  | `TR_ALLELES` by alias over the ladder's isolate runs, fragments kept: one pool `<run>@<reads_seen>` each | `results/alleles/pools/<run>@<P>.fragments.tsv.gz` |
| `LADDER_DESIGN`  | `entropy` | The ladder's hosts, runs, loads and read pairs per arm and depth | `results/ladder/ladder-design.tsv`          |
| `LADDER_MIX`     | `entropy` | The pools' fragments drawn into the hosts' alleles by that design | `results/ladder/{ladder-alleles-spiked,ladder-spike-labels}.tsv` |
| `LADDER`         | `entropy` | The ladder's arm, contrast and background table             | `results/ladder/ladder.tsv`                 |
| `SUBJECTS`       | `entropy` | HMP within- against between-subject divergence              | `results/entropy/{subjects-pairs,subjects}.tsv` |
| `EXPLORE`        | `entropy` | The exploratory contaminant-against-genuine tract comparison | `results/entropy/explore-{panel,points,contrasts,mi}.tsv` |
| `STRAIN_INDEX`   | `strain`  | The bowtie2 index and `.stb` of the reference genome        | `results/strain/<strain_index>.*`           |
| `STRAIN_MAP`     | `strain`  | One run or sample streamed onto the reference as a BAM (aliases `ISOLATE_MAP`, `HOST_MAP`) | `results/strain/bam/<sample>.bam{,.bai}`    |
| `STRAIN_MIX`     | `strain`  | One arm × depth cell's isolate draws merged into its hosts' BAMs | — |
| `STRAIN_PROFILE` | `strain`  | `inStrain profile` of one mixed ladder sample               | — |
| `STRAIN_COMPARE` | `strain`  | `inStrain compare` over one cell's hosts, summarised        | — |
| `STRAIN_BASELINE`| `strain`  | The cells' summaries merged                                 | `results/strain/baseline-ladder.tsv`        |
| `CLASSIFY_FEATURES` | `classify` | The per-cohort, per-locus feature table                   | `results/classify/features.tsv`             |
| `CLASSIFY_TRAIN` | `classify` | Cross-validated models, SHAP, ablation, genus calls and the Gihawi transfer test | `results/classify/{cv,scores,shap,shap-summary,genus-calls,ablation,transfer}.tsv` |
| `SALTER_ABUNDANCE` | `classify` | The Salter runs as a genus fragment-count matrix, with their concentrations | `results/classify/{salter-abundance,salter-concentration-used}.tsv` |
| `DECONTAM`       | `decontam` | `decontam`'s frequency-model calls, pooled and with the kit as batch | `results/classify/decontam.tsv`             |
| `BASELINE_COMPARE` | `classify` | `decontam` and the classifier against the Salter truth     | `results/classify/baseline.tsv`             |

```
catalog : TR_CATALOG (one task per panel spec) ─┐
          TR_LOCI (merge + anchors + FASTA) ◄───┘
          GENOTYPE (one task per panel spec, over every locus) ─→ TR_PANEL
          TR_SCREEN ×2 (chm13 = exclude, hmp-mock = annotate) ─┐
          GENOME_SPECIES (genome → ANI species cluster, genus, role) ─┴→ TR_PANEL
filter  : TR_FILTER (one task per HMP sample or SRA run, gate = tr-gate.fa) → FILTER_SUMMARY
alleles : TR_ALLELES (one task per sample) → ALLELE_TABLE
spike   : SIMULATE_READS → TR_GATE → TR_ALLELES (alias SPIKE_ALLELES) → ALLELE_TABLE (alias SPIKE_TABLE)
          → SPIKE_CHECK, SPIKE_MIX (the hosts' alleles.tsv comes from the alleles part,
            genome-taxa.tsv from the catalog part)
entropy : SAMPLE_TABLE → ENTROPY ─┐
          SAMPLE_TABLE → STUTTER ─┴→ HYPOTHESES (which also reads samples.tsv)
controls: SIMULATE_READS ×2 → TR_GATE (CONTROL_GATE) → TR_ALLELES (CONTROL_ALLELES)
          → ALLELE_TABLE (CONTROL_TABLE); GENOME_SPECIES control-taxa.tsv → CONTROL_GROUPS
premise : (controls tables), alleles, panel, genome-taxa, samples.tsv → PREMISE
classify: ENTROPY, STUTTER, SPIKE_MIX labels, panel → CLASSIFY_FEATURES → CLASSIFY_TRAIN ─┐
          alleles, panel, samples → SALTER_ABUNDANCE → DECONTAM ──────────────────────────┴→ BASELINE_COMPARE
ladder  : TR_FILTER counts + reads → POOL_ALLELES (pools) ─┐
          alleles, samples, filter-summary → LADDER_DESIGN → LADDER_MIX → (ENTROPY, with the
          simulated tables and genome-taxa) → LADDER
subjects: alleles, samples (with subject), panel, filter-summary → SUBJECTS
explore : panel, sample-locus-entropy, samples, spike labels, stutter profile → EXPLORE
strain  : STRAIN_INDEX → ISOLATE_MAP (pool-source runs), HOST_MAP (the ladder design's hosts)
          → STRAIN_MIX (per arm × depth) → STRAIN_PROFILE → STRAIN_COMPARE → STRAIN_BASELINE
```

`--pipeline` takes one part or a comma-separated list. A part that runs without the one
before it reads that part's published output under `results/`: `filter` the panel,
`alleles` the panel and `results/filter/reads/`, `spike` the panel and
`results/alleles/alleles.tsv` and `results/catalog/genome-taxa.tsv`, `entropy` the panel,
`results/alleles/alleles.tsv`, `results/spike/{alleles-spiked.tsv,spike-labels.tsv}` and
`results/filter/filter-summary.tsv`, `controls` the panel, `premise` the panel, `results/alleles/alleles.tsv`,
`results/catalog/genome-taxa.tsv` and `results/entropy/samples.tsv`, `classify` the entropy tables, the spike labels, the
alleles, the panel and `samples.tsv`, `ladder` the panel, the alleles, `samples.tsv`, the filter
summary and (without `filter` or `alleles`) the pools under `results/alleles/pools/` and the
locus table `results/entropy/locus-entropy.tsv`, `subjects` the alleles, the panel, `samples.tsv`
and the filter summary, `explore` the panel, `sample-locus-entropy.tsv`, `samples.tsv`,
`spike-labels.tsv` and the stutter profile, `strain` `results/ladder/ladder-design.tsv`.

The filter itself is three processes, which is as far as it divides. The one boundary that
must not exist is between decompressing and gating, because a process emitting
decompressed FASTQ parks ~25 GB per sample in `work/`.

### The entropy part

`SAMPLE_TABLE` joins the body-site lockfiles, Salter's lockfile and the derived run tables
(`data/derived/{hmp-sra-runs,salter-runs}.tsv`) into `samples.tsv`. With
`samples_clone_spec` set it adds the clone runs from that spec's lockfile and
`data/derived/clone-runs.tsv`, one `clone` row per run labelled with its strain. `ENTROPY` and `STUTTER` read
it with the published alleles, spike mixes, panel and `filter-summary.tsv` (whose
`reads_seen` is each sample's depth); `HYPOTHESES` reads their tables and
`data/derived/salter-concentration.tsv`. All four run in the `entropy` image, which is the
project CLI with numpy, scipy and statsmodels, and is separate from `filter` so that
changing the analysis does not change the image the read run uses. The commands and
parameters are in `docs/pipeline/entropy.md`.

### The ladder part

The protocol v2 positive control: real reads of isolate runs of one species mixed into the same
HMP hosts in four arms (`shared_single`, `shared_mix`, `per_host`, `no_spike`), so that only the
arrangement of strains across hosts differs. The names, columns and arms are fixed in
`docs/pipeline/ladder.md`.

- **Pools.** With `ladder` and `filter` or `alleles` in the run, `POOL_ALLELES` (the
  `TR_ALLELES` module by alias, fragments on) calls the gated reads of the two shared strains'
  runs (`ladder_shared_a`, `ladder_shared_b`, from `data/derived/clone-runs.tsv`) and of the
  per-host strains' runs (`ladder_strain_spec`, `reference/pyogenes-strains`, 16 runs). A pool
  is named `<run>@<P>.fragments.tsv.gz`, with `P` the run's `reads_seen` from its filter counts,
  and is published to `results/alleles/pools/`, so `ladder` alone can redraw the mix.
- **Per-host runs are pool sources only.** Add `reference/pyogenes-strains` to
  `filter_sra_specs` as the isolate clones are. `ALLELES` skips those 16 runs, so they are never in
  `alleles.tsv`, and `SAMPLE_TABLE` never lists them (the clone table has only the clone
  spec's runs), so they enter no HMP cohort, no clone cohort and no H1 test. They stay in
  `filter-summary.tsv`, whose `reads_seen` is the pool size.
- **Design and mix.** `LADDER_DESIGN` (`hmp_project ladder-design`) picks `ladder_n_hosts`
  hosts at random from the allele table's samples in `ladder_site` that match
  `spike_host_pattern` (samples.tsv names a site without its `-discovery` suffix, so the
  workflow drops it), a load multiplier per host (lognormal, median 1, log-sd `ladder_sigma`),
  and `pairs = round(depth * multiplier * weight)` per row. `LADDER_MIX` (`spike-mix
  --design`) draws those pairs from each pool into the host's alleles. Both are published to
  `results/ladder/` with the mixed tables, named `ladder-alleles-spiked.tsv` and
  `ladder-spike-labels.tsv` so they cannot be mistaken for the simulated ones.
- **Scoring.** When `entropy` runs in the same invocation, `ENTROPY` concatenates the simulated
  and ladder tables (same headers) before `entropy tables`, and passes `genome-taxa.tsv` and
  `--ladder-species`, so every ladder cohort is scored on the ladder species' loci. `LADDER`
  then reads `locus-entropy.tsv` and writes `results/ladder/ladder.tsv`. `entropy` without
  `ladder` runs the simulated tables alone, as before.
- **Open decisions.** The `ladder_*` parameters are the protocol's open decisions and are not
  hard-coded: change them, never the code.

### The subjects part

`SUBJECTS` runs `entropy subjects` on the allele table and `samples.tsv`, whose `subject`
column `SAMPLE_TABLE` takes from the `hmp/subjects` table (`samples_subjects_table`, synced
by `pixi run sync hmp/subjects`; without it each HMP sample is its own subject and the part
refuses to run). It writes `subjects-pairs.tsv` and `subjects.tsv` to `results/entropy/`;
`--n-subject-perm` is `entropy_subjects_n_perm`.

### The explore part

`EXPLORE` runs `entropy explore` and writes `explore-{panel,points,contrasts,mi}.tsv` to
`results/entropy/`. It is exploratory and confounded by depth, genus and source: it feeds
no claim.

### The strain part

`STRAIN_INDEX` syncs `strain_spec` (`reference/strains`) into its task, indexes the genome
`strain_reference` (*S. pyogenes* NGAS322, `GCF_001267805.1`, not an arm strain) together with
the `strain_competitors` (one genome of each other *Streptococcus* species, each its own `.stb`
bin) with `strain-map --build-index`, and keeps the bowtie2 index, the `.stb` and the FASTA of
all genomes that inStrain reads. `STRAIN_COMPARE` compares the reference's bin only. Then
`STRAIN_MAP` streams each pool-source run (the shared strains' clone runs, `ISOLATE_MAP`) and each
host of the ladder design (`HOST_MAP`, found in the HMP lockfiles of `filter_body_sites`) onto it
as a BAM of mapped reads, under `results/strain/bam/`.

The inStrain baseline then runs on the same arms and loads as the TR ladder. `STRAIN_MIX`
runs once per arm × depth cell of `ladder-design.tsv`: it subsamples each isolate BAM to the
row's `pairs` out of the run's `P` pairs (`samtools view --subsample`, seeded by
`ladder_seed`) and merges the draws into the host's BAM as `<host>+ladder-<arm>@<D>.bam`.
`STRAIN_PROFILE` runs `inStrain profile` on each mixed sample (`strain_min_cov`,
`strain_min_freq`, `strain_fdr`), `STRAIN_COMPARE` runs `inStrain compare` over each cell's
hosts and summarises it (a pair is one strain at popANI ≥ `strain_popani_threshold` over at
least `strain_min_compared_frac` of the genome), and `STRAIN_BASELINE` writes
`results/strain/baseline-ladder.tsv` (`arm, depth, n_pairs, n_pairs_compared, median_popANI,
frac_same_strain, median_compared_frac`).

### The premise part

`PREMISE` reads the allele table, the panel, `genome-taxa.tsv` and `samples.tsv`, and writes
the per-sample discordance, the per-cohort tests against the clonal Salter runs and the one-row
verdict (`hmp_project entropy premise`). It runs in the `entropy` image. The method controls'
pseudo-sample alleles and their group table come from the `controls` part when it runs in
the same invocation, and otherwise are optional files, `--premise_control_alleles` and
`--premise_control_groups`, given together (naming them while `controls` runs is an error);
without either the verdict is `pass_pending_controls` or `fail_pending_controls`. The rule
is fixed in `docs/pipeline/premise.md`, which also lists the outputs.

### The controls part

Two `SIMULATE_READS` tasks make the pseudo-samples of the premise gate's method controls, at
`--controls_reads` read pairs each. One simulates every genome of `--controls_diverse_spec`
(`reference/control-diverse`, [its page](../../manifests/reference/control-diverse.md)), one
pseudo-sample per genome named by its accession. The other simulates the one genome
`--controls_clonal_accession` of `--controls_clonal_spec` (NCTC 12419 in `reference/bongori`)
`--controls_clonal_replicates` times, replicate `i` seeded `--controls_seed + i - 1`, so the
draws are independent, named `clonal-01`, `clonal-02`, .... Each goes through `TR_GATE` and
`TR_ALLELES` (same `alleles_mismatches` as a real sample) and `ALLELE_TABLE`, and
`CONTROL_GROUPS` writes the group of each pseudo-sample, the diverse ones named from the
species cluster `GENOME_SPECIES` gives their genome (`control-taxa.tsv`, published by the
catalog part). The tables are published to `results/controls/` as
`control-alleles.tsv`, `control-allele-stats.tsv` and `control-groups.tsv`. A pseudo-sample
name is an accession or `clonal-<ii>`, never a run accession, so it cannot collide with a real
sample. See `docs/pipeline/premise.md` for the launch.

### The classify part

`CLASSIFY_FEATURES` reads the entropy tables, the stutter profile, the panel, `samples.tsv`
and `spike-labels.tsv` and writes `features.tsv`, one row per measurable cohort and locus.
`CLASSIFY_TRAIN` cross-validates gradient boosting and an isolation forest by leaving one
genus out, writes the scores, SHAP values, ablation and genus calls, and tests the calls
against `data/derived/gihawi-labels.tsv` (`classify transfer`). `SALTER_ABUNDANCE` sums each
Salter run's spanning fragments per genus over the non-shared panel loci and keeps the
concentrations of the runs that have them (`data/derived/salter-concentration.tsv`).
`DECONTAM` runs `src/R/decontam/frequency.R`, staged as an input because the `decontam`
image carries no repository source, and `BASELINE_COMPARE` scores its calls and the
classifier's against the Salter truth. `CLASSIFY_FEATURES`, `CLASSIFY_TRAIN`,
`SALTER_ABUNDANCE` and `BASELINE_COMPARE` run in the `classify` image, which is the project
CLI with scikit-learn, LightGBM and SHAP; `DECONTAM` runs in the R-only `decontam` image. The
commands, outputs and run record are in `docs/pipeline/classify.md`.

### `TR_CATALOG`

The preprocessing stage's process (`docs/workflows/preprocess/`), run here once per spec
in `--panel_specs` with the same `catalog_*` parameters. Each task carries its own output
names, `tr-catalog.<spec>.tsv` and `.bed`, so the specs do not publish over each other.
Genomes are named by `--name-from auto`: a spec of the `hmp` dataset by directory (the
organism is in the directory and the file name is an accession), any other by file (one
genome per file, as ncbi, slacken and CHM13 arrive).

### `TR_LOCI`

Syncs the genomes of every panel spec, lists them with `genomes`, runs `loci` over all the
catalogs at once, and deletes the genomes. The same sync, reduce, delete shape as
`TR_CATALOG`, and the same genome naming, so each catalog row finds its FASTA. Genomes are
read through inTRuder's `read_fasta`, the reader the catalogs were built with, so the
contig names agree by construction.

It is its own process because the merge needs every spec's calls together, and because
`--filter_flank`, `--loci_anchor`, `--loci_anchor_mismatches` and `--loci_max_rep_length` belong to the gate: it is
rebuilt more often than the catalogs, and that should not rerun the finder. What `loci`
does to turn calls into loci:

- **Within a genome**, calls on one contig whose gap is smaller than `--loci_anchor` become
  one locus spanning their union, so each anchor is free of called repeat. The locus
  records `n_calls` and the canonical motifs of its calls; its motif is the canonical motif
  of its longest call.
- **Anchors** are the `--loci_anchor` bases immediately either side of the locus. A locus
  whose anchor runs off its contig is dropped.
- **Across genomes**, loci with the same canonical motif and anchor pair are one group and
  share a `locus_id` (`L000001`, numbered in sorted key order, so a rerun gives the same
  ids). The canonical motif folds rotation and reverse complement. The anchor pair is
  oriented to the lexicographically smaller of `(left, right)` and
  `(rc(right), rc(left))`, so a locus on the other strand lands in the same group.
  With `--loci_anchor_mismatches` H above zero, groups also join when each anchor differs by
  at most H substitutions (on either strand), transitively, so a SNP in an anchor does not
  split a locus. Candidates share an exact block of the left anchor cut into H+1 blocks, so
  grouping is near-linear in the distinct anchor pairs. A chain A~B~C can join pairs
  further apart than H, so a merged group's representative pair is the one with the least
  summed Hamming distance to its members (the other strand counted where closer; a tie goes
  to the lowest genome name), and a member with an anchor more than H from it is dropped.
  Every kept member carries the representative, so two members are at most 2H apart.
  `tr-loci-stats.tsv` counts `tolerant_merges` (groups that merged more than one pair),
  `transitive_drops` (dropped members) and `transitive_groups` (their groups).
- **Too long to span:** a group whose longest member is longer than
  `--loci_max_rep_length` is dropped. A 100 bp read minus two 20 bp anchors spans about 60
  bp (see "A limit worth knowing").
- Records that come out byte-identical within a group are written once, which keeps the
  gate's k-mer table small.

`tr-loci.tsv` has one row per member (`locus_id, spec, genome, contig, start, end, motif,
motif_length, rep_length, purity, n_calls, motifs, left_anchor, right_anchor`), so a group
has exactly one anchor pair. `tr-loci.fa` pads each member by `--filter_flank` bases, with
headers `>{locus_id}|{genome}|{contig}:{left}-{right}`. `tr-loci-stats.tsv` counts calls,
merged regions, edge drops, too-long groups, groups and members, in total and per spec.

### `TR_SCREEN`

Cuts one spec's genomes into `--screen_fragment` bp fragments overlapping by
`--screen_overlap` (`shred.sh`) and runs them through the same BBDuk match that gates the
reads, at `--filter_k` and `--filter_hdist`. So a locus a fragment hits is a locus a read
of that genome would pass the gate through. `bbduk.sh rename=t` appends each matched
reference, with its k-mer hit count, to the fragment's header, tab separated:

```
>chrT desc_100-199<TAB>L000001|g1|c1:0-144=26
>c_0-99<TAB>L000007|a|c:0-1=16<TAB>L000009|b|c:0-1=6
```

`screen` reads those headers from the pipe and writes `locus_id` and `fragments`, counting
each locus once per fragment. One bbduk run takes every genome's fragments, so its k-mer
table is built once, and the fragments themselves are never stored. bbduk credits a k-mer
that several references share to the first one loaded, so a fragment is only credited to
the loci that own the k-mers it hit.

It runs twice, by alias, over `--screen_human_spec` (CHM13) and `--screen_mock_spec` (the
mock community), under the `screen` label (4 CPUs, 32 GB, 12 h). With
`--screen_mask_tract` (the default) the human run reads the output of `TR_MASK` (`hmp_project
mask-tracts`: `tr-loci.fa` with each record's repeat tract replaced by N) instead of
`tr-loci.fa`; the mock screen, `TR_PANEL` and the gate keep the unmasked reference.

### `GENOME_SPECIES`

Names each genome in `--panel_specs` and `--controls_diverse_spec` and clusters them by ANI.
`hmp_project taxa` writes the name-based rows and `skani triangle -E` the pairwise ANI;
`hmp_project species` clusters at 95% ANI with at least 50% of the shorter genome aligned
and writes `genome-taxa.tsv` (the panel's genomes), `control-taxa.tsv` (the diverse control's),
`species-clusters.tsv` and `species-overlap.tsv`. `genome-taxa.tsv` has one row per genome
with `genome, spec, organism, species, genus, role, species_cluster`: `species` is the
name-based species, `species_cluster` the ANI cluster that `TR_PANEL` and `PREMISE` group by.
The clustering rule, cluster names, chaining report and overlap report are in
`docs/pipeline/catalog.md`. `GENOME_TAXA` itself (name-based, no clustering) names the
held-out spike genomes as `HELDOUT_TAXA`.

The names: HMP genomes take their organism from the HMP reference listing (`--taxa_hmp_list_spec`),
falling back to the FASTA header for a genome the listing lacks; ncbi and slacken genomes
take it from the first FASTA header. The genus is the organism's first word and the species adds
the epithet, or is the whole name when the epithet is `sp.` or a strain. The role is
`target` for an HMP spec and the spec's own name (`kit`, `misclassified`, `bongori`) for an
ncbi or slacken one (`control` for the diverse control). Same sync, reduce, delete shape as
`TR_LOCI`, and the same genome names. The process takes four CPUs for skani.

### `TR_PANEL`

Joins `tr-loci.tsv` with both screens and the genome taxa. A group a human fragment hits is excluded: a read
that matches it cannot be told from host. The mock screen **annotates only**. Most target
genera and every kit genus are not in the mock community, so filtering on it would drop
most of the panel; a locus with no mock hit is the usual case, not a failed one.
`tr-panel.tsv` is the `tr-loci.tsv` columns of every member row of a locus that passes the human screen plus `human_fragments`,
`mock_fragments` and, per group, `genera` (sorted, `;`-joined), `role` (the members' roles,
sorted and `;`-joined, so a group of kit and target genomes reads `kit;target`) and
`shared` (`true` when the group spans more than one genus; taxon tests leave those out).
Every member row of a group carries the same three values. `tr-gate.fa` is the records
from `tr-loci.fa` of every locus that passes the human screen: the gate's reference. It
does not depend on the polymorphism labels, so a change to the polymorphism rule or its
thresholds leaves the gate, and the reads it keeps, unchanged.

Each member row is also labelled for whether its locus varies in length within a species,
by the same rule for every species and role. A species is the `species_cluster` of the taxa
table and is *eligible* with at least
`--panel_min_genomes` genomes in the taxa table; a locus is *core* in it when present in at
least `--panel_min_presence` of those genomes, and *polymorphic* when its members carry at
least `--panel_min_alleles` distinct `rep_length` values. The last column of
`tr-panel.tsv`, `poly_status`, is `polymorphic`, `monomorphic` (core, too few alleles),
`rare` (not core) or `ineligible` (species not eligible) for each member row. No row is
dropped for its label: the premise selects `polymorphic` loci, and the entropy, stutter,
hypotheses and classify steps use the loci with a `polymorphic` or `ineligible` member row.
The allele caller, the spike check and mix and the control gate read every row.
A locus is instead `nonspecific` or `multicopy` on every member row when the genotypes
(`GENOTYPE`, one task per panel spec, searching every locus in every genome) show it spans
more than one species cluster or has anchors in a genome of another species
(`nonspecific`), or has a second copy in a genome of its species (`multicopy`); see
[catalog.md](../../pipeline/catalog.md). Neither is selected. Specificity is checked only
against the panel's own genomes. `GENOTYPE` is the `catalog` image with the `genotype`
label (8 GB, 6 h); its genomes never leave the task directory.
`tr-panel-species.tsv` has one row per species: `species, genomes, eligible, loci_seen,
core_loci, polymorphic_core_loci, nonspecific_loci, multicopy_loci, kept`, where `kept`
counts the loci that pass the human screen and are polymorphic (every such locus for an
ineligible species) and neither `nonspecific` nor `multicopy`.

### `TR_FILTER`

One task per sample, which is the unit SLURM arrays (`conf/slurm.config`). The sample is
passed as values (name, key, ETag) with its spec and lock beside it, never as a `path` to
the object: Nextflow would localise an `s3://` path, which downloads exactly what this
avoids. The ETag is part of the task's inputs so that a change upstream invalidates the
`-resume` cache, and `filter` checks the stream against it.

**The stream resumes.** A single GET over a whole sample does not survive: when the gate
falls behind, `filter` stops reading, and S3 times the connection out or cuts it. The first
real run lost every attempt at a 712 MB sample that way, after as little as 63 MB.
`filter` now reopens the object from the last byte received with a ranged GET, backing off,
up to `--resumes` failures in a row (6). The count resets whenever bytes arrive, so a
stream can drop many times as long as it keeps moving. Each reopen carries the lock's
ETag, so a changed object fails the sample rather than being spliced into it.

Six cores: bbduk gets `--filter_threads` (2), lbzip2 the rest. lbzip2 was checked on real
HMP bytes: on the first 100 MB of SRS014107 its output is byte-identical to bzip2's, and it
was ~30× faster on a laptop. When the input is cut off, it reports `bad block header
magic`, so in a log that message means a truncated stream, not a lbzip2 problem. Any failure retries twice,
not just a scheduler kill, because a dropped S3 connection is the likeliest failure and it
is transient.

The gate runs with `rename=t`, so each kept read's header lists the panel loci it matched,
in the form `TR_SCREEN` reads (a FASTQ header: `@name<TAB>L000007|g|c:0-90=16<TAB>...`).
`filter` checks every tab-separated field after the name is `reference=count`, as part of
its FASTQ framing check, so a stray line from the gate still fails the sample. bbduk
credits a k-mer shared by several loci to the first one loaded, so a read lists the loci
that own the k-mers it hit, which `alleles` then confirms against the anchors.

**SRA runs.** `--filter_sra_specs` names `sra`-dataset specs, such as
`contaminants/salter-reads`, whose runs are filtered beside the HMP samples: one task per
lock record, the sample being the run accession. A run is one small `.sra` object, so
`filter` fetches it into the task directory (checked against the lock's ETag and size),
pipes `fasterq-dump --split-spot --stdout` into the same bbduk gate and writer, and deletes
the archive, whether or not the run succeeded. Both mates of a spot arrive as
`@ERR588920.1/1` and `@ERR588920.1/2`, so `alleles` collapses them into one fragment as
it does for HMP. The counts table has the same columns; `--decompressor` and the tarball
routing do not apply, and `--decompressor-threads` is `fasterq-dump`'s thread count.

`filter --fastq PATH --sample NAME` skips the stream, the decompressor and the tar and
feeds a local FASTQ (plain or `.gz`) through the same gate and writer, with the same two
outputs. That is how `TR_GATE` gates the simulated reads.

Each sample writes `<sample>.loci.fastq.gz` and `<sample>.counts.tsv`. Both are published
by copy, not by symlink, so `nextflow clean` cannot take away reads that took hours to
stream.

The reads are FASTQ, not BAM, on purpose. The locus reference is still moving (the
`max_extension` and merge questions in §2), and a BAM aligned to an old reference has to be
realigned; reads do not.

### `FILTER_SUMMARY`

The counts tables merged and sorted, with a `pass_fraction` column. The reads seen per
sample are the depth covariate §4 needs; the pass fraction decides the disk budget.

### `TR_ALLELES`

One task per sample over `<sample>.loci.fastq.gz` and `tr-panel.tsv`. Each read, each mate, is
first cut to its first `--alleles_max_read_length` bases. The candidate loci are those whose
anchors a seed index over the whole panel finds in the read or its reverse complement (the
loci in the header are ignored); for each it looks for the left anchor and the right anchor
downstream of it, each within `--alleles_mismatches` substitutions (Hamming, no gaps). Both anchors make a **spanning**
read, whose allele is the distance between them; one makes a **flanking** read, counted
with no length. A read that shows several loci goes to the one with the fewest mismatches,
spanning before flanking, and a tie is **ambiguous** and counted nowhere else. Mates are
one fragment: reads are grouped by name stem per locus, so a fragment counts once, and a
fragment whose mates span different lengths is counted as discordant. No stutter correction:
the tables hold raw length counts for the entropy stage.

Each sample writes `<sample>.alleles.tsv` (`sample, locus_id, allele_bp, reads`) and
`<sample>.allele-stats.tsv` (`sample, reads_in, spanning, flanking, ambiguous, unassigned,
pairs_collapsed, pairs_discordant`). The first five count reads; `pairs_collapsed` counts
fragments with more than one read and `pairs_discordant` those whose mates disagree.

### `ALLELE_TABLE`

The per-sample tables concatenated under one header and sorted by sample, locus and allele
length, in the shell style of `FILTER_SUMMARY`. Run again by alias for the spike-ins.

### `SIMULATE_READS`

One task over `--spike_spec` (the kit; the `controls` part runs it over its own specs): sync, then for each genome and each depth in
`--spike_reads` and once at `--spike_pool`, `randomreads.sh` draws that many paired 100 bp
reads with sequencing errors into `<genome>@<reads>.fastq.gz`, and the genomes are deleted.
The depths are what `SPIKE_CHECK` scores; the pool is the one large draw per genome that
`SPIKE_MIX` subsamples. The genome name is
`genomes --name-from auto`'s, the `genome` column of `tr-panel.tsv`. It is one task, not
one per genome: sync fetches a spec whole and the kit is 195 MB, so a task per genome
would fetch all of it thirty times. The files then cross as a flat channel, one gate and
one caller task each. A depth is a contamination level: the default is a thousand reads to
a hundred thousand, tumor-like contaminant depth, from a pool of two million. Two further
inputs serve the `controls` part: a genome name restricts the task to that genome, and a
replicate count simulates it that many times, replicate `i` seeded `seed + i - 1` and named
`<genome>-<ii>`; the spike calls pass `''` and `1`, which leave names and seed as they were.

### `TR_GATE`

`filter --fastq` on one simulated file against `tr-gate.fa`, with the same `filter_k` and
`filter_hdist` as the HMP reads. Its outputs are named as `TR_FILTER`'s, so `TR_ALLELES`
takes either.

### `SPIKE_CHECK`

Every kit genome is a member of some panel loci, so its allele lengths are known: the
`rep_length` of its `tr-panel.tsv` rows. For each sample (`<genome>@<reads>`) the locus's
call is its most-supported allele length, and `spike-check.tsv` has one row per sample:
`genome, reads, loci_expected, loci_called, exact_fraction, within_one_unit_fraction,
loci_unexpected`. The fractions are over the called loci, so depth shows in `loci_called`
and not in the accuracy; within one unit means within one motif length. This is the
ground-truth check of the gate and the caller together: simulated reads have no biology in
them, so a call that is not the true length is a bug in one of them.

### `SPIKE_MIX`

`--pipeline spike` calls the simulated files with `TR_ALLELES --fragments`, so each file
also gets a `<genome>@<reads>.fragments.tsv.gz` (`fragment, locus_id, allele_bp`, one row
per spanning fragment and locus). `SPIKE_MIX` reads the pools' (the `--spike_pool` files),
`genome-taxa.tsv` and the hosts' `alleles.tsv`.

- **Batches.** A batch is a kit: one species of each of the five kit genera, dealt without
  replacement, so six batches use all 30 genomes once. `--spike_duplicates` (2) more
  batches reuse another batch's genome set, the same clone in a second kit. A batch's genus
  weights are a seeded Dirichlet draw (`--spike_alpha`), fixed for its hosts. Hosts (sorted;
  `--spike_hosts`, default every sample in `results/alleles/alleles.tsv` that matches
  `--spike_host_pattern`, `^SRS`, so Salter's runs are not spiked) are dealt to the batches
  round-robin, or with `--spike_cross` (default) every host gets every batch.
  `spike-batches.tsv` is the design: `batch, genome, genus, weight`.
- **Draws.** For each host and depth `D`, a genome of weight `w` contributes `D * w` read
  pairs drawn without replacement from its pool, seeded from (`--spike_seed`, host, batch,
  genome, depth). The sample `<host>+<batch>@<D>` is the host's alleles plus those draws, in the
  shape of `alleles.tsv`. Hosts of one batch share the clone and differ by sampling and
  sequencing-error noise. The pool is finite, so two hosts' draws overlap by about
  `k^2 / pool` pairs (5,000 of 100,000 at the default pool).
- **Labels.** `spike-labels.tsv` is `sample, host, batch, depth, locus_id, genome,
  spike_reads, host_reads, panel_member`: for each locus in the mix, one row per genome
  that contributed to it (`spike_reads` fragments), or one row with an empty `genome` and
  `spike_reads` 0 when only the host has it. `panel_member` is whether the locus is a
  member of that genome in the panel. The contaminant label is `spike_reads > 0`.

Mixing after the gate is the same as mixing the reads before it, because the gate and the
caller judge each read on its own.

## Parts and parameters

`--pipeline` picks the parts, like `--preprocess`, one or a comma-separated list:

| `--pipeline` | Runs                                                                         |
| ------------ | ---------------------------------------------------------------------------- |
| `all`        | `catalog`, `filter`, `alleles`, `spike`, `entropy`, `controls`, `premise` and `classify`, each against the ones before; not the protocol v2 parts below |
| `catalog`    | The catalogs, `TR_LOCI`, both screens and `TR_PANEL`                         |
| `filter`     | `TR_FILTER` and the summary, against the published `results/catalog/tr-gate.fa` |
| `alleles`    | `TR_ALLELES` and `ALLELE_TABLE`, over the published `results/filter/reads/`  |
| `spike`      | `SIMULATE_READS` to `SPIKE_MIX`, over the published panel and `results/alleles/alleles.tsv` |
| `entropy`    | `SAMPLE_TABLE`, `ENTROPY`, `STUTTER` and `HYPOTHESES`, over the published alleles, spike mixes, panel and filter summary |
| `ladder`     | `POOL_ALLELES`, `LADDER_DESIGN`, `LADDER_MIX` and `LADDER`, over the published panel, alleles, `samples.tsv`, filter summary and locus table; with `entropy` in the run its cohorts are scored |
| `subjects`   | `SUBJECTS`, over the published alleles, panel, `samples.tsv` and filter summary |
| `explore`    | `EXPLORE`, over the published panel, entropy tables, `samples.tsv`, spike labels and stutter profile |
| `strain`     | `STRAIN_INDEX`, `STRAIN_MAP` and the inStrain baseline, over the published `results/ladder/ladder-design.tsv` |
| `premise`    | `PREMISE`, over the published alleles, panel, genome taxa and `results/entropy/samples.tsv` |
| `classify`   | `CLASSIFY_FEATURES`, `CLASSIFY_TRAIN`, `SALTER_ABUNDANCE`, `DECONTAM` and `BASELINE_COMPARE`, over the published entropy tables, spike labels, alleles and panel |

Parts run together share their channels: `--pipeline filter,alleles` feeds the filter's
reads to the caller directly.

| Parameter              | Default              | Meaning                                         |
| ---------------------- | -------------------- | ----------------------------------------------- |
| `panel_specs`          | `reference/hmp-target,reference/hmp-stool-target,reference/strains,reference/kit,reference/misclassified,reference/bongori` | Comma-separated specs under `manifests/`, one catalog each |
| `loci_anchor`          | 20                   | Anchor length; calls closer than this merge     |
| `loci_max_rep_length`  | 60                   | Groups with a longer member are dropped         |
| `loci_anchor_mismatches` | 2                  | Substitutions allowed in each anchor within one locus |
| `panel_min_genomes`    | 10                   | Genomes a species needs to be filtered for polymorphism |
| `panel_min_presence`   | 0.5                  | Fraction of a species' genomes a locus must be in to be core |
| `panel_min_alleles`    | 2                    | Distinct `rep_length` values that make a core locus polymorphic |
| `filter_flank`         | 50                   | Bases kept either side of each locus in the reference |
| `taxa_hmp_list_spec`   | `reference/hmp-list` | The HMP listing that names HMP genomes' organisms |
| `screen_human_spec`    | `reference/chm13`    | The spec whose hits exclude a locus             |
| `screen_mock_spec`     | `reference/hmp-mock` | The spec whose hits annotate a locus            |
| `screen_fragment`, `screen_overlap` | 100, 50 | Fragment length and overlap                     |
| `screen_mask_tract`    | `true`               | Screen human against the tract-masked reference; `false` screens the unmasked one |
| `filter_body_sites`    | `subgingival-plaque` | Comma-separated lockfiles under `manifests/hmp/`; a sample of a `*-confirmation` lock is refused unless `filter_confirmation` |
| `filter_confirmation`  | `false`              | Allows the samples of `*-confirmation` locks, from any lock in `filter_body_sites` or `filter_sample_locks` |
| `filter_sample_locks`  | null                 | A glob of lockfiles; overrides the body sites   |
| `filter_sra_specs`     | `''`                 | Comma-separated `sra` specs under `manifests/`; each run is a sample. `reference/pyogenes-strains` adds the ladder's per-host runs as pool sources |
| `filter_k`, `filter_hdist` | 25, 1            | bbduk's k-mer length and Hamming distance, for the gate and the screens |
| `filter_threads`       | 2                    | bbduk's threads; the decompressor gets the rest |
| `filter_decompressor`  | `lbzip2`             | `bzip2` is the single-core fallback             |
| `filter_max_reads`     | null                 | Hits written per sample before writing stops    |
| `alleles_anchor`       | null                 | Anchor bases matched next to the repeat; null is `loci_anchor` |
| `alleles_mismatches`   | 2                    | Hamming distance allowed per anchor             |
| `alleles_max_read_length` | 100               | Each read, each mate, is cut to this many bases; a positive integer |
| `spike_spec`           | `reference/kit`      | The genomes the reads are simulated from        |
| `spike_reads`          | `1000 10000 100000 1000000 3000000` | Read pairs simulated per genome, space-separated |
| `spike_pool`           | 5000000              | Read pairs in each genome's pool; must be at least the largest depth |
| `spike_seed`           | 1                    | `randomreads` seed, and the seed of the batches and draws |
| `spike_duplicates`     | 2                    | Duplicate-kit batches, each reusing another batch's genomes |
| `spike_alpha`          | 1.0                  | Dirichlet concentration of a batch's genus weights |
| `spike_cross`          | true                 | Mix every batch into every host; false deals hosts to batches round-robin |
| `spike_hosts`          | null                 | Comma-separated samples to mix into; null is the samples matching `spike_host_pattern` |
| `spike_host_pattern`   | `^SRS`               | Regex choosing the hosts when `spike_hosts` is null: HMP samples only |
| `samples_salter_spec`  | `contaminants/salter-reads` | The spec whose lockfile lists Salter's runs for `SAMPLE_TABLE`; the HMP samples are `hmp_sample_locks` |
| `samples_clone_spec`   | `null` | The spec whose lockfile lists the clone runs for `SAMPLE_TABLE`, e.g. `reference/isolate-clones`; `null` adds none |
| `samples_subjects_table` | `data/hmp/subjects/inst/curated/HMP_2012/HMP_2012_sample.tsv` | The `hmp/subjects` table for `samples.tsv`'s `subject` column; missing means every sample its own subject |
| `entropy_*`            | pre-registered       | The entropy thresholds and seed; each is described in `docs/pipeline/entropy.md` |
| `entropy_subjects_n_perm` | 1000              | Subject-label shuffles of `SUBJECTS`; equals `SUBJECT_N_PERM` in `entropy/params.py` |
| `ladder_site`          | `tongue-dorsum-discovery` | Body site of the ladder hosts; the `-discovery` or `-confirmation` suffix is dropped to match `samples.tsv` |
| `ladder_n_hosts`       | 12                   | Hosts per arm, at most 12 (each shared strain has 12 runs) |
| `ladder_depths`        | `1000,3000,10000,30000,100000` | Nominal read pairs of contamination, comma-separated (spaces are accepted) |
| `ladder_sigma`         | 0.7                  | Log-sd of the hosts' lognormal load multiplier (median 1) |
| `ladder_mix_weights`   | `0.5,0.5`            | Proportions of strains A and B in `shared_mix` |
| `ladder_shared_a`, `ladder_shared_b` | `Spyogenes-SF370`, `Spyogenes-M3B` | The shared strains, as labelled in `clone-runs.tsv` |
| `ladder_strain_spec`   | `reference/pyogenes-strains` | The spec of the per-host strains' runs; `null` leaves them out |
| `ladder_host_strains_table` | `pyogenes-host-strains.tsv` | The file of `data/derived/` giving each host's run and strain for `per_host` |
| `ladder_seed`          | 1                    | Seed of the host choice, the loads and the draws |
| `ladder_species`       | `Streptococcus pyogenes` | The species whose loci every ladder cohort is scored on; equals `LADDER_SPECIES` |
| `ladder_n_boot`        | 2000                 | Bootstrap resamples of the contrasts' AUC and of `EXPLORE`'s; equals `LADDER_N_BOOT` |
| `strain_spec`          | `reference/strains`  | The spec holding the reference genome |
| `strain_reference`     | `GCF_001267805.1`    | The reference genome (*S. pyogenes* NGAS322), not an arm strain |
| `strain_competitors`   | 12 accessions        | Competitor genomes in the index, one per other *Streptococcus* species of `strain_spec` (lowest accession); empty for the reference alone |
| `strain_index`         | `pyogenes-ref`       | Prefix of the bowtie2 index and the `.stb` |
| `strain_min_mapq`, `strain_layout` | 0, `auto` | Alignments below this MAPQ are dropped; `auto`, `paired` or `single` |
| `strain_min_cov`, `strain_min_freq`, `strain_fdr` | 5, 0.05, 1e-6 | `inStrain profile` and `compare` thresholds (inStrain's defaults) |
| `strain_popani_threshold`, `strain_min_compared_frac` | 0.99999, 0.5 | A compared host pair is one strain at this popANI over this fraction of the genome; not frozen |
| `premise_*`            | pre-registered       | The premise gate's thresholds and seed, described in `docs/pipeline/premise.md`; `premise_control_alleles` and `premise_control_groups` (null) name the method controls' files |
| `gihawi_labels_table`  | `gihawi-labels.tsv`  | The file of `data/derived/` holding Gihawi's inflated and other genera, for the transfer test |
| `classify_seed`        | 1                    | Seed of every stochastic step of the classifier |
| `classify_min_rows_per_class`, `classify_min_genera_per_class` | 50, 3 | Training rows and genera each class needs for boosting to be the headline |
| `classify_n_boot`      | 1000                 | Bootstrap resamples of genera for the AUROC and AUPRC intervals |
| `classify_n_sim`       | 200                  | Clones per stutter-null cell for `within_excess` |
| `classify_decontam_threshold` | 0.1           | `decontam::isContaminant` threshold; each is described in `docs/pipeline/classify.md` |

The catalogs use the `catalog_*` finder settings, shared with `--stage preprocess`. The
target-genus, kit, misclassified and bongori catalogs and the mock screen all arrive through `panel_specs`
and the `screen_*_spec` parameters with nothing here changing.

## Disk

Decompressed FASTQ never lands. The genomes `TR_LOCI` and `TR_SCREEN` sync (CHM13 is 982
MB) are deleted within their task. What stays is the published reads, and their size is set by the one
unknown, the pass fraction: ~22 GB over all 274 samples at 1%, ~110 GB at 5%. Publishing by
copy doubles that until `work/` is cleaned.

So the default runs plaque alone: 7 samples, 10 GB compressed. Read the pass fraction out of
the summary, project it, then decide whether stool and tongue run together or one at a time.
`--filter_body_sites` and `--filter_max_reads` are the two valves. `--filter_max_reads`
stops writing, not counting, so the summary still reports the true pass fraction.

## A limit worth knowing

The reads are 60–100 bp, with a median of 99–100. An allele length needs a read spanning
the tract plus an anchor on each side, so with ~20 bp anchors the longest measurable tract
is ~60 bp. The longest, most variable loci cannot be measured on this data, and truncating
the allele distribution compresses entropy on both sides of H1's comparison. The filter
keeps whatever hits regardless; this is a scope limit for the proposal, not a step here.

## Testing

```sh
pixi run test                       # filter, alleles, spike-check, spike-mix, on synthetic reads
pixi run -e test-catalog test       # loci too: it needs inTRuder and pyfastx
pixi run test-workflow              # the modules stubbed, and the whole stage stubbed
pixi run -e test-classify test      # the classifier too: it needs scikit-learn, LightGBM and SHAP
pixi run test-decontam              # DECONTAM with the real R script; run `pixi install -e decontam` once first
```

`loci`'s tests skip in the default environment, which has neither inTRuder nor pyfastx.
`screen` and `panel` need neither.
