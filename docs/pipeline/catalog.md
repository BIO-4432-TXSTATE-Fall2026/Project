# The locus panel

`--pipeline catalog` builds the reference the read gate matches against: every tandem-repeat
locus in the panel genomes that has unique flanking sequence and is absent from the human
genome. The process and parameter reference is in
[workflows/pipeline/README.md](../workflows/pipeline/README.md); how to launch a head job
is in [README.md](README.md).

## What it does

1. `TR_CATALOG` runs once per panel spec (`reference/hmp-target`, `reference/hmp-stool-target`, `reference/strains`,
   `reference/kit`, `reference/misclassified` and `reference/bongori`). It
   syncs the spec's genomes into the task directory, runs the repeat finder on each, and
   deletes the genomes. It publishes one catalog per spec.
2. `TR_LOCI` merges every spec's calls into loci and cuts each locus's flanking anchors
   from the genomes. Calls on one contig closer than `loci_anchor` become one locus, so an
   anchor never contains called repeat. Loci whose anchor runs off a contig are dropped, as
   are loci whose longest member repeat exceeds `loci_max_rep_length`, which a read cannot
   span. Members across genomes that share a canonical motif (circular, reverse
   complement) and an anchor pair get one `locus_id`; anchors that differ by at most
   `loci_anchor_mismatches` substitutions each count as the same pair.
3. `TR_SCREEN` runs twice. It cuts a genome spec into `screen_fragment` bp fragments
   (`shred.sh`) and runs them through the gate's own BBDuk match against `tr-loci.fa`, at
   the gate's `k` and Hamming distance. A fragment hit counts for the locus it names. The
   genomes are synced inside the task and deleted at its end.
   - Over `reference/chm13`, a hit means a read of that locus cannot be told from host
     DNA, so the locus is excluded.
   - Over `reference/hmp-mock`, a hit only annotates the locus with the fragments that
     recover it. Most kit and target genera are not in the mock community, so excluding on
     it would drop most of the panel.
4. `GENOME_SPECIES` maps each panel genome to its genus, role (`target`, `kit`,
   `misclassified` or `bongori`) and species, from the HMP reference listing and the FASTA
   headers, and clusters the genomes by ANI (see [Species](#species)).
5. `GENOTYPE` runs `hmp_project genotype` for each panel spec, searching every locus's
   anchor pair in every genome of the spec (see [Genotyping the loci](#genotyping-the-loci)).
6. `TR_PANEL` joins the loci with both screens, the taxa and the genotypes, drops the groups with human
   fragments, labels each group with its genera, role and whether it is `shared` (more than
   one genus), labels each member row's `poly_status` (`polymorphic`: a `single` genotype
   call in at least `panel_min_presence` of the species' genomes, carrying at least
   `panel_min_alleles` distinct gaps, where a species is an ANI cluster; `monomorphic`;
   `rare`; `ineligible` for a species with fewer than `panel_min_genomes` genomes), overrides it with `nonspecific` or
   `multicopy` where the genotypes show an artifact (see below), and writes the panel table
   and the gate reference. Presence and alleles come from the genotype calls rather than
   the finder's, which reports a tract only at three or more copies and so misses
   contracted alleles: counted from the finder, *S. sanguinis* (37 genomes) has no core
   locus at all. The gate reference holds every locus that passes the human screen, whatever its
   `poly_status`, so changing the polymorphism rule never changes which reads the gate
   keeps. Analyses select the `polymorphic` (and `ineligible`) rows of `tr-panel.tsv`; `nonspecific` and `multicopy` rows are never selected.

Two artifacts raise allele diversity without any real variation, so each marks the locus,
on every one of its member rows:

- `nonspecific`: the locus's member genomes span more than one species cluster, or a genome
  of a species that is not one of its members has a `single` or `multi` genotype call for it
  (`edge` is ignored). Reads from several species would pile onto one locus.
- `multicopy` (when not nonspecific): a genome of the locus's own species has a `multi`
  call, or a member genome has more than one member row or `rep_length` for the locus. One
  clone then yields several alleles. A genome's extra copies never count as polymorphism.

Specificity is checked only against the panel's own genomes. Congeners outside the panel
(for example RefSeq genomes of related species) are not searched, so a locus shared with
one of them is not marked.

## Species

Names disagree across sources: the HMP listing says *Prevotella copri* where NCBI now says
*Segatella copri*, and a draft is named `Fusobacterium sp. 3_1_27` for a species NCBI
calls *F. vincentii*. Grouping by name would split such a species, so the species of a
genome is its 95% ANI cluster, in the `species_cluster` column of `genome-taxa.tsv`. The
`species` column is still the name-based one, from the first FASTA header or the HMP
listing.

`GENOME_SPECIES` runs `skani triangle -E` over every genome of the panel specs and of
`reference/control-diverse`, with skani's default compression (`-c 125`, marker `-m 1000`;
accurate above 95% ANI, and a draft assembly's contigs count as one genome), its 80% ANI
screen (`-s 80`) and an aligned-fraction floor of 20% that only trims noise. `hmp_project
species` then clusters:

- Two genomes are linked at an ANI of at least 95% with at least 50% of the shorter genome
  aligned. A cluster is a connected component of the links, so the result does not depend
  on input order.
- A component can chain: A links B and B links C while A and C are less than 95% alike.
  `species-clusters.tsv` reports the lowest ANI skani gives between two members
  (`min_ani`) and `chained`, `true` when some pair of members is not itself linked, for
  review.
- A cluster is named after the most common `species` among its genomes from `ncbi` specs
  (strains, bongori, kit, misclassified and the control), ties going to the alphabetically
  first name. A cluster with no `ncbi` genome takes its most common name behind the marker
  `cluster:`. Two clusters with the same name are told apart: the largest keeps it and the
  rest take ` #2`, ` #3`.

The control's genomes are clustered with the panel's but are not in `genome-taxa.tsv`, so
they do not count toward a species' genomes in the polymorphism filter; they are in
`control-taxa.tsv`, which names the diverse control's groups. `species-overlap.tsv` lists
every control genome at or above 99.9% ANI to a panel genome. The control is meant to be
unlike the panel, so a row is for review; nothing is removed.

BBDuk credits a k-mer shared by several references to the first one loaded, so a human hit
can land on a sibling locus that shares the k-mer. The screen is conservative in that
direction: it can exclude a sibling, never keep a locus the human genome matches.

## Command

On the cluster, from `~/Project` at the commit to build (see [README.md](README.md) for
the pull and image refresh):

```sh
sbatch -p shared -c 1 --mem=4G -t 1-00:00:00 -J nf-catalog -o nf-catalog-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline catalog \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

Outputs, in `results/catalog/`:

| File | Content |
|---|---|
| `tr-catalog.<spec>.tsv` | The finder's calls for one panel spec |
| `tr-loci.tsv`, `tr-loci.fa` | One row per member of every locus group, and the padded FASTA |
| `tr-loci-stats.tsv` | `metric, spec, value`: calls, regions, edge_drops, gap_drops, long_groups, long_members, groups, members, tolerant_merges, transitive_groups, transitive_drops, for `all` and each spec |
| `<spec>.screen.tsv` | Per locus, the fragments of that screen spec that matched it |
| `genome-taxa.tsv` | `genome, spec, organism, species, genus, role, species_cluster` for every panel genome |
| `control-taxa.tsv` | The same columns for the genomes of `reference/control-diverse` |
| `species-clusters.tsv` | `species_cluster, n_genomes, n_ncbi, min_ani, chained, genomes` per ANI cluster |
| `species-overlap.tsv` | `control, panel, ani, af_control, af_panel` for each control genome at or above 99.9% ANI to a panel genome |
| `tr-panel.tsv` | Every member row of a locus that passes the human screen, with `human_fragments`, `mock_fragments`, and per group `genera` (sorted, `;`-joined), `role` (members' roles `;`-joined, e.g. `kit;target`), `shared`, and `poly_status` (`polymorphic`, `monomorphic`, `rare`, `ineligible`, or the locus-level `nonspecific` / `multicopy`) |
| `tr-gate.fa` | The gate reference: the `tr-loci.fa` records of every locus that passes the human screen, whatever its `poly_status` |
| `genotypes.<spec>.tsv`, `genotype-genomes.<spec>.tsv` | `genotype`'s calls (`genome, locus_id, call, gaps`) and per-genome summary for one panel spec, over every locus |
| `tr-panel-species.tsv` | `species, genomes, eligible, loci_seen, core_loci, polymorphic_core_loci, nonspecific_loci, multicopy_loci, kept` per species; `kept` counts loci that pass the human screen and are polymorphic (any status for an ineligible species) and neither `nonspecific` nor `multicopy` |

`--pipeline filter` reads `results/catalog/tr-gate.fa` when `catalog` is not in the run.

## Genotyping the loci

The finder reports a tract only at three or more copies, so an allele contracted below that
reads as no locus, and a genome with two copies of a locus looks polymorphic. `hmp_project
genotype` asks the genome instead, from the locus's anchor pair:

```sh
hmp_project genotype tr-loci.tsv --genomes genomes.tsv \
    --out genotypes.tsv --summary genotype-genomes.tsv
```

For every genome and locus it searches both strands for the left anchor then the right
anchor, each within `--mismatches` substitutions (Hamming, default 2) and `0` to
`--max-gap` bases apart (default 60 plus the locus's `motif_length`). `genotypes.tsv`
(`genome, locus_id, call, gaps`) has one row per locus that is not `absent`:

| `call` | Meaning |
|---|---|
| `single:<gap>` | One anchor pair, `<gap>` bases apart; `single:0` is an allele with no tract left |
| `multi` | More than one distinct pair; `gaps` lists each |
| `edge` | No pair, but an anchor lies within `--max-gap` plus the anchor length of a contig end, so the partner may be past it: missing, not absent |

A locus not listed for a genome is `absent` there. `genotype-genomes.tsv` has one row per
genome searched (`genome, loci, single, multi, edge, absent`), so `absent` is recoverable
from it and the locus table. A window with a non-ACGT base matches nothing.

With `--taxa genome-taxa.tsv --species-column species_cluster`, a locus's species are those
of its member genomes and each genome is searched only for loci of other species; the
output then lists, per foreign genome, the loci it has any anchor pair for (`single` or
`multi`). Such a locus is not specific to its species.

The search is exact (no hit within the tolerance is missed): an anchor cut into `H + 2`
blocks has two exact blocks under `H` substitutions, so every pair of blocks is a seed, the
genome's packed 20-mers are sorted by each seed, and each candidate is verified by XOR and
popcount. Its cost is set by the genome rather than the number of loci: on the 32,784 loci of
the catalog, 1.0 to 1.6 s per Mbp (a 6 Mbp genome in 5 to 8 s, 680 MB; an 11 Mbp genome in
17 s, 1.3 GB), about 110 bytes per base of peak memory. The catalog's 1.5 Gbp takes about 30
minutes on one core and a further 10 Gbp of congeners about 4 hours, so a run is sharded
by genome. The pipeline's `GENOTYPE` runs it once per panel spec with no `--taxa`, so every
locus is searched in every genome, and `--mismatches` is `loci_anchor_mismatches`.

## Parameters

| Parameter | Value |
|---|---|
| `panel_specs` | `reference/hmp-target,reference/hmp-stool-target,reference/strains,reference/kit,reference/misclassified,reference/bongori` |
| `catalog_max_extension` | unset: the pinned inTRuder's default, which is 0 (no extension) |
| `loci_anchor` | 20 |
| `loci_max_rep_length` | 60 |
| `loci_anchor_mismatches` | 2 |
| `panel_min_genomes`, `panel_min_presence`, `panel_min_alleles` | 10, 0.5, 2 |
| `filter_flank` | 50 |
| `screen_human_spec` | `reference/chm13` |
| `screen_mock_spec` | `reference/hmp-mock` |
| `screen_fragment`, `screen_overlap` | 100, 50 |
| `screen_mask_tract` | `true`: the human screen reads `TR_MASK`'s reference; `false` reads the unmasked one. The mock screen and the panel stay unmasked |
| `filter_k`, `filter_hdist` (the screen reuses them) | 25, 1 |

Resources: `catalog` tasks use 4 GB. `GENOTYPE` uses the `catalog` image with the `genotype`
label, 8 GB and 6 h: it holds one genome whole at about 110 bytes per base and takes about
1.6 s per Mbp, so the largest spec (`reference/strains`, about 0.75 Gbp) is about 20 minutes. The `screen` label is 4 CPUs, 32 GB and 12 h, because
bbduk's index of the loci at hdist 1 needs a heap of about 12 GB and `shred` holds a whole
CHM13 chromosome. A Java out-of-memory error exits the JVM, so it fails the task instead of
leaving a pipe idle.

## Run record

These results predate two later findings. The kit, bongori and misclassified genomes came
from the Kraken2-masked library (`library.fna.masked`), so most kit loci are runs of `X`
catalogued as single-base repeats. The kit and bongori rows (calls, groups, members, rates)
describe that masked reference and are superseded. The hmp-target rows are not affected.

Run `scruffy_bhabha` (head job 1643782), 2026-11-29, clone at `6be90e6`, 7 min 33 s. It
used the defaults: the four panel specs and `screen_mask_tract=true`, so the human screen
ran over the tract-masked reference (rule (c)). It resumed from `tiny_monod`. The first
sync of `reference/bongori` completed without error, and no task failed.

| Spec | Calls | Groups | Members | Excluded by human | Rate | Groups kept |
|---|---|---|---|---|---|---|
| `reference/hmp-target` | 16,790 | 11,666 | 15,963 | 3,980 | 34.1% | 7,686 |
| `reference/kit` | 76,742 | 35,237 | 36,718 | 4,904 | 13.9% | 30,333 |
| `reference/misclassified` | 8,264 | 4,102 | 4,505 | 1,022 | 24.9% | 3,080 |
| `reference/bongori` | 2,120 | 634 | 1,814 | 72 | 11.4% | 562 |
| all | 103,916 | 51,592 | 59,000 | 9,967 | 19.3% | 41,625 |

A group can hold members of more than one spec, so the per-spec group counts do not sum to
the total. The `hmp-target` and `kit` rows equal the `tiny_monod` masked screen (34.1 and
13.9 percent, within three groups on target). The misclassified genomes lose a quarter of
their groups to the human screen and *S. bongori* an eighth.

- **Panel.** 41,625 groups and 47,240 members (`tr-panel.tsv`), against 33,457 groups
  before the two new specs and the masked screen. By role, the groups are 30,333 `kit`,
  7,650 `target`, 3,044 `misclassified`, 562 `bongori`, and 36 `misclassified;target`
  (*Streptococcus* genomes in both specs). By member: 31,666 kit, 10,327 target, 3,406
  misclassified, 1,605 *S. bongori* and 236 `misclassified;target`.
- **Genera.** The 244 panel genomes cover 15 genera: 198 target genomes in 6 genera, 30 kit
  genomes in 5, 10 misclassified genomes in 4 (*Streptococcus*, *Staphylococcus*,
  *Mycobacterium*, *Waddlia*; *Streptococcus* is also a target genus), and 6 *S. bongori*
  genomes (*Salmonella*).
- **Shared groups.** 4 groups have members in more than one genus: *Porphyromonas* with
  *Prevotella* (target) and *Burkholderia* with *Methylobacterium* (kit).
- **Mock annotation.** 7,348 panel members have mock fragments.

## Earlier run record

Run `clever_galileo` (head job 1633389), 2026-11-28, clone at `9068dc8`. The per-spec
catalogs were reused from an identical earlier run of the same code (`-resume`).

| Spec | Calls | Edge drops | Groups too long | Groups | Members |
|---|---|---|---|---|---|
| `reference/hmp-target` | 16,790 | 222 | 416 | 11,666 | 15,963 |
| `reference/kit` | 76,742 | 3 | 37,724 | 35,237 | 36,718 |
| all | 93,532 | 225 | 38,140 | 46,903 | 52,681 |

The call counts equal the 2026-11-25 hand runs. A group can hold members of both specs, so
the per-spec group counts do not sum to the total.

- **Human screen (CHM13).** 62 million fragments matched against the loci in 95 s of bbduk
  time. They hit 13,446 of the 46,903 groups (29 percent), which are excluded.
  Per spec, by groups kept: `hmp-target` keeps 4,958 of 11,666 (57 percent excluded) and
  `kit` keeps 28,499 of 35,237 (19 percent excluded). By members: `hmp-target` 7,109 of
  15,963 kept and `kit` 29,746 of 36,718 kept. Target loci are the more often human-like,
  presumably because they sit in the genera that live on human hosts.
- **Mock recovery.** 20 of the target genomes belong to a species with a mock strain. Their
  682 members in the panel are 525 recovered by the mock fragments (77 percent). Members
  of species with no mock strain also match: 881 of 6,427 (14 percent), through repeats
  shared across genera.
- **Final panel.** 33,457 groups and 36,855 members (`tr-panel.tsv`), of which 7,109 are
  target and 29,746 kit members. `tr-panel.fa` has 35,024 records after sequence-identical
  members of one group are merged. In the panel, 1,406 target members and 3,064 kit members
  have mock fragments.

## Human-screen diagnostic

The human screen excludes 29 percent of groups, but 57.5 percent of target groups against
19.1 percent of kit groups. `hmp_project screen-report` (catalog environment) compares the
hit and kept groups from `tr-loci.tsv` and the screen, one row per group:

```sh
pixi run -e catalog python -m hmp_project screen-report results/catalog/tr-loci.tsv \
  --human results/catalog/chm13.screen.tsv [--masked results/catalog/chm13.masked.screen.tsv]
```

The candidate rules are (a) exclude any human hit, (b) exclude at `k` or more human
fragments, (c) rule (a) over a screen with the repeat tract masked, and (d) rule (c) plus
dropping groups with a low-complexity anchor (DUST score of `--max-dust`, default 1, or more).
`hmp_project mask-tracts` writes the reference for (c): `tr-loci.fa` with each record's
tract replaced by `N`, which bbduk does not index, so only k-mers touching a flank can hit.
`TR_MASK` runs it; its output replaces `tr-loci.fa` as the screen's reference.

Findings from the `clever_galileo` screen:

- **Fragment counts are heavy-tailed.** Excluded targets, by groups: 57.5 percent at N >= 1,
  50.2 at N >= 2, 41.0 at N >= 3, 33.0 at N >= 5, 23.6 at N >= 10. Kit: 19.1, 14.0, 7.2, 3.6,
  1.3. Among hit groups the median is 6 fragments for targets (90th percentile 138) and 2 for
  kit (90th percentile 7). A threshold of 3 or more removes most kit exclusions but leaves
  two fifths of targets excluded.
- **The tract's composition tracks the hit rate.** Target groups whose motif is only A and T
  are hit 86 percent of the time, those with a motif GC of at most a third 68 percent, those
  above a third 34 percent. The kit has no such gradient (about 20 percent whatever the
  motif). Among targets, motifs of 3 and 4 bases are hit 49 and 57 percent, 2-base motifs 82.
- **Anchors differ little.** Median anchor entropy is 1.65 bits for hit targets against 1.80 for
  kept, and median DUST 0.35 against 0.24. A DUST of 1 or more flags 4.5 percent of targets and
  0.7 percent of kit groups, and those targets are hit 89 percent of the time. Dropping them
  moves rule (d) a few points beyond (c), not the 57 vs 19 gap.
- **Tract length is not the driver.** Hit rate is 56 percent for target tracts of 12 to 17 bp
  and 65 to 71 percent for longer ones; kit tracts of 36 bp or more are hit less (14 percent).

Rules (c) and (d) come from the `tiny_monod` run (`--screen_mask_tract true`), whose masked
screen leaves the strict counts above unchanged. Masking the tract lowers the exclusion of
target groups from 57.5 to 34.1 percent (3,982 of 11,666) and of kit groups from 19.1 to 13.9
percent (4,904 of 35,237), so the target-versus-kit gap falls from 38 to 20 points: about
half of it came from tract hits. The rest remains, since a target group is still 2.5 times as
likely to be excluded as a kit group, so flank k-mers of target loci also match the human
genome. Rule (d) adds 1.2 points for targets (35.3 percent) and 0.4 for kit (14.3 percent).
Overall, (c) excludes 18.9 percent of groups and (d) 19.5, against 28.7 for (a).

**Decision (gate G1): rule (c).** The human screen is the any-hit screen over the
tract-masked reference, and `screen_mask_tract` defaults to `true`. A tract-only hit means
the human genome carries the same repeat, not the same locus, and the allele caller needs
both anchors to place a read, so a tract-only hit cannot make a read of the locus look like
host. Only a flank k-mer match excludes a locus.

## Earlier hand runs

Before the `catalog` part, the per-spec catalogs were built by running the `loci` part once
per spec on 2026-11-25 (clone at `14e71b622a`, `--catalog_max_extension 0`), with the table,
BED and FASTA names set by hand. They are superseded by the `catalog` part, which runs the
specs in one invocation and adds the merge and the screens. The commands, from
`nextflow log`:

| Run | Spec | Result |
|---|---|---|
| `zen_mestorf` | default catalog spec (hmp-target) | OK |
| `serene_baekeland` | `reference/hmp-target` | OK, 16,790 loci |
| `extravagant_cuvier` | `reference/hmp-mock` | OK, 33,362 loci |
| `jovial_torricelli` | `reference/kit` (after two failed attempts) | OK, 76,742 loci |
| `jolly_visvesvaraya` | `reference/misclassified` | OK, 8,264 loci |

Each ran the form below with the spec and file names changed (`hmp-target` shown;
`--catalog_genome_from` was `dir` for the target and mock specs and `file` for the others):

```sh
nextflow run . --stage pipeline --pipeline loci \
  --catalog_spec manifests/reference/hmp-target.json --catalog_genome_from dir \
  --catalog_max_extension 0 --catalog_table tr-catalog-hmp-target.tsv \
  --catalog_bed tr-catalog-hmp-target.bed --loci_fasta tr-loci-hmp-target.fa \
  -profile slurm,apptainer --slurm_queue shared -ansi-log false
```

A sweep of the finder's identity and seed parameters over the target spec preceded them
(`festering_franklin`, 14 minutes):

```sh
nextflow run . --stage preprocess --preprocess sweep \
  --catalog_spec manifests/reference/hmp-target.json --sweep_identities 0.8 \
  --sweep_seed_units 3 --sweep_seed_lengths 12 --sweep_table tr-sweep-target.tsv \
  -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume
```

The per-spec outputs are in `results/filter/` on the cluster, with a combined
`tr-loci-candidates.fa` of 120,450 records. The seven-sample subgingival plaque pilot ran
against the mock-community gate alone: 0.20 to 0.67 percent of reads passed, 23,000 to
190,000 reads kept per sample. Its commands were not recorded, and the filter is rerun
against the panel from `results/catalog/` (see the read-filter section of
[HPC/RUNNING.md](../HPC/RUNNING.md)).
