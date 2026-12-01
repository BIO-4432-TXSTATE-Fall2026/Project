# Allele calling and the spike-in check

`--pipeline filter` streams each HMP sample through the gate built from the panel,
`--pipeline alleles` measures the repeat length of every kept read between its locus's two
anchors, and `--pipeline spike` scores that caller against simulated genomes of known
lengths and mixes kit-like batches of them into the real samples as labelled contaminants,
each host with its own draw. The process and
parameter reference is in [workflows/pipeline/README.md](../workflows/pipeline/README.md);
the panel they read is built in [catalog.md](catalog.md); how to launch a head job is in
[README.md](README.md).

## Commands

On the cluster, from `~/Project`, with `results/catalog/tr-gate.fa` already published.
The parts take a comma list, so `filter` and `alleles` run as one head job:

```sh
sbatch -p shared -c 1 --mem=4G -t 1-00:00:00 -J nf-alleles -o nf-alleles-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline filter,alleles \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"

sbatch -p shared -c 1 --mem=4G -t 1-00:00:00 -J nf-spike -o nf-spike-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline spike \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

`spike` reads `results/alleles/alleles.tsv` for its hosts and `results/catalog/genome-taxa.tsv`
for the kit genera, so it runs after `alleles` and the catalog.

Outputs:

| Directory | Files |
|---|---|
| `results/filter/` | `reads/<sample>.loci.fastq.gz`, `counts/`, `filter-summary.tsv` |
| `results/alleles/` | `alleles.tsv` (`sample, locus_id, allele_bp, reads`), `allele-stats.tsv` |
| `results/spike/` | `spike-check.tsv`, `alleles-spiked.tsv`, `spike-labels.tsv` (`sample, host, batch, depth, locus_id, genome, spike_reads, host_reads, panel_member`), `spike-batches.tsv` (`batch, genome, genus, weight`), and the simulated reads' own `spike-alleles.tsv` and `spike-allele-stats.tsv` |

## Parameters

| Parameter | Value |
|---|---|
| `filter_body_sites` | `subgingival-plaque` (7 samples) |
| `filter_k`, `filter_hdist`, `filter_flank` | 25, 1, 50 |
| `alleles_anchor`, `alleles_mismatches` | unset (the `loci_anchor` of 20), 2 |
| `alleles_max_read_length` | 100: every read, each mate, is cut to its first 100 bases |
| `spike_spec` | `reference/kit` (30 genomes) |
| `spike_reads` | 1,000, 10,000, 100,000, 1,000,000 and 3,000,000 read pairs: the check's depths and the contamination depths |
| `spike_pool` | 5,000,000 read pairs per genome, the pool each host's draw is taken from |
| `spike_seed` | 1 (simulation, batches and draws) |
| `spike_duplicates`, `spike_alpha` | 2 duplicate-kit batches, Dirichlet concentration 1.0 |
| `spike_cross` | true: every batch is mixed into every host at every depth (7 hosts × 8 batches × 3 depths = 168 samples); false deals the hosts to the batches round-robin |
| `spike_hosts`, `spike_host_pattern` | unset and `^SRS`: every HMP sample in `alleles.tsv` |

### How the caller works

Candidate loci come from the reads, not from the gate. The caller indexes every anchor of
`tr-panel.tsv` once per task, as `mismatches + 2` blocks of each anchor taken two at a time.
With at most `alleles_mismatches` substitutions in an anchor, at least two of its blocks
match exactly, so a read window is compared with an anchor in full only where a block pair
matches. Both strands of the read are searched. The loci named in a read's header, which
`bbduk` credits to the first locus that owns a k-mer, are not used. A read that shows
anchors of several loci follows the rules above: the fewest mismatches, spanning before
flanking, a tie ambiguous.

A read pair is assigned per mate. When the mates fall at different loci the fragment counts
once at each locus. When they fall at one locus it counts once there.

Every read, each mate, is cut to its first `alleles_max_read_length` bases (a positive
integer) before anything else. HMP reads are about 100 to 101 bp, the Salter MiSeq runs are
2x150 and the SRA clonal sets may be longer. A longer read spans longer tracts and has a
different error profile, so every arm, the HMP samples, the Salter runs, the simulated
spike-in and the controls, is called on 100 bp. A tract that only a longer read could span
is called flanking.

The gate builds a hdist-1 index of every locus that passes the human screen, up to about 64
thousand member records and roughly 0.6 billion k-mers, which needs a bbduk heap of about
16 GB. The `stream` and `spike` labels are 32 GB. `TR_FILTER` and
`TR_GATE` give bbduk a heap of three quarters of the task memory, and every Java step exits
on an out-of-memory error, so a task that is too small fails with code 3 instead of idling.
Raise the memory of that process's label and rerun with `-resume`.

## Run record

Clone at `d799a41`, panel from catalog run `clever_galileo`, 2026-11-28.

| Part | Run | Head job | Wall time |
|---|---|---|---|
| `filter,alleles` | `festering_payne` | 1633393 | 4 min 39 s |
| `spike` | `desperate_lattes` | 1633410 | 24 min 9 s |

### Gate

Each plaque sample took 52 to 153 seconds to stream, decompress and gate.

| Sample | Reads seen | Passed | Pass fraction |
|---|---|---|---|
| SRS013950 | 28,293,689 | 163,810 | 0.58% |
| SRS014107 | 11,784,578 | 43,635 | 0.37% |
| SRS014477 | 11,592,657 | 40,100 | 0.35% |
| SRS014691 | 27,845,487 | 121,296 | 0.44% |
| SRS019029 | 29,676,084 | 109,618 | 0.37% |
| SRS019129 | 17,595,401 | 79,176 | 0.45% |
| SRS063215 | 26,146,463 | 114,218 | 0.44% |

Pass fractions run 0.35 to 0.58%, 0.44% overall. The earlier pilot against the
mock-community gate alone passed 0.20 to 0.67%, so the panel gate passes about the same
share while now covering the target and kit genera, minus the human-like loci. The 7
samples' published reads are 67 MB.

### Allele calls

| Sample | Spanning | Flanking | Ambiguous | Unassigned | Loci with a spanning read |
|---|---|---|---|---|---|
| SRS013950 | 8,666 | 41,749 | 6,230 | 107,165 | 977 |
| SRS014107 | 1,053 | 6,488 | 623 | 35,471 | 365 |
| SRS014477 | 1,731 | 7,643 | 901 | 29,825 | 544 |
| SRS014691 | 10,809 | 34,346 | 4,126 | 72,015 | 1,220 |
| SRS019029 | 6,315 | 26,562 | 3,093 | 73,648 | 1,243 |
| SRS019129 | 2,617 | 13,627 | 1,572 | 61,360 | 808 |
| SRS063215 | 5,910 | 25,877 | 3,029 | 79,402 | 895 |

Every sample has spanning reads. Across the 7 samples 2,154 distinct loci have a spanning
read, and 985 of them in at least 3 samples. Unassigned reads passed the gate on a k-mer
but show neither anchor within one mismatch. Fragments whose mates disagree on the length
are rare (0 to 5 per sample).

### Spike-in check

`spike-check.tsv` has one row per kit genome and size: each depth, and the pool
(`spike_pool` pairs), which is the file the mixes are drawn from (30 genomes). The fractions are over
called loci, and a genome has 547 to 1,540 expected loci, so depth shows in how many are
called.

| Read pairs | Mean exact | Mean within one unit | Mean loci called (of about 983) |
|---|---|---|---|
| 1,000 | 0.987 | 0.993 | 6.4 |
| 10,000 | 0.996 | 0.999 | 56 |
| 100,000 | 0.998 | 0.999 | 360 |

At 100,000 pairs every genome is above 0.97 exact (lowest 0.975). The few misses at 1,000
pairs are from genomes with 2 to 5 called loci, where one wrong call moves the fraction by
a fifth. `loci_unexpected` counts loci a genome's reads called that are not members of it
in the panel (a mean of 74 at 100,000 pairs), which the panel's groups can share across genomes.

## Small-dataset run record

These results predate two later findings. The kit and bongori genomes came from the
Kraken2-masked library, so many kit loci are `X` runs rather than real repeats, and the
spike contaminant class is 7 draws from one simulated pool. The kit-locus counts, the
spike-in check and every number derived from the spike cohorts are superseded. The plaque
gate and allele counts are not affected.

The 7 subgingival-plaque samples, the 35 Salter runs (`contaminants/salter-reads`) and the
spike-ins mixed into the 7 plaque hosts, against the rebuilt panel (`scruffy_bhabha`). The
earlier record above is the pilot on the previous panel, so its pass fractions are not
comparable.

| Run | Name | Head job | Code | Parts | Wall time |
|---|---|---|---|---|---|
| 1 | `hungry_volta` | 1643805 | `e58d542` | `filter,alleles,spike,entropy`, spike depths 1e3, 1e4, 1e5 | 1 h 23 min 33 s |
| 2 | `big_caravaggio` | 1646472 | `245e63d` | resumed run 1's `filter` and `alleles`; spike depths 1e3, 1e4, 1e5, 1e6, 3e6 from a pool of 5e6 | 4 h 45 min 05 s |

About 4 h of run 2 was `SIMULATE_READS`. The tables in `results/` are run 2's; the filter
and alleles tables are identical in the two runs because they were cached. Run 2 crossed
the 8 spike batches onto the 7 hosts at 5 depths, 280 spike samples. Run 1's spike cohorts
were almost all unmeasurable, which is why the spike depths changed; see
[entropy.md](entropy.md#design-change-spike-depths-of-1e6-and-3e6-read-pairs).

### Small-dataset gate and alleles

Each plaque sample took 57 to 154 seconds to gate and each Salter run 12 to 25 seconds. The
plaque samples pass 0.49 to 0.88% of reads (0.67% overall). Salter runs are far smaller:
4.46 million reads seen in all, 2.31% passed overall. Loci called is the number of
distinct panel loci with at least one called allele in the sample, fragments the sum of
`reads` in `alleles.tsv`.

| Sample | Reads seen | Passed | Pass fraction | Loci called | Fragments |
|---|---|---|---|---|---|
| SRS013950 | 28,293,689 | 249,610 | 0.88% | 1,518 | 12,666 |
| SRS014107 | 11,784,578 | 58,104 | 0.49% | 519 | 1,461 |
| SRS014477 | 11,592,657 | 60,039 | 0.52% | 794 | 2,293 |
| SRS014691 | 27,845,487 | 203,778 | 0.73% | 1,868 | 15,604 |
| SRS019029 | 29,676,084 | 170,220 | 0.57% | 1,894 | 9,161 |
| SRS019129 | 17,595,401 | 116,159 | 0.66% | 1,155 | 3,658 |
| SRS063215 | 26,146,463 | 172,907 | 0.66% | 1,311 | 8,007 |

| Kit | Dilution | Run | Reads seen | Passed | Pass fraction | Loci called | Fragments |
|---|---|---|---|---|---|---|---|
| CAMBIO | 1 | ERR588920 | 449,388 | 11,145 | 2.48% | 307 | 2,840 |
| CAMBIO | 2 | ERR588921 | 196,034 | 4,711 | 2.40% | 287 | 1,177 |
| CAMBIO | 3 | ERR588922 | 420 | 7 | 1.67% | 2 | 2 |
| CAMBIO | 4 | ERR588923 | 158 | 5 | 3.16% | 0 | 0 |
| CAMBIO | 5 | ERR588924 | 18 | 0 | 0.00% | 0 | 0 |
| CAMBIO | 6 | ERR588925 | 34 | 0 | 0.00% | 0 | 0 |
| CAMBIO | 7 | ERR588926 | 34 | 0 | 0.00% | 0 | 0 |
| CAMBIO | 8 | ERR588927 | 30 | 0 | 0.00% | 0 | 0 |
| CAMBIO | 9 | ERR588928 | 24 | 0 | 0.00% | 0 | 0 |
| CAMBIO | 10 | ERR588929 | 26 | 0 | 0.00% | 0 | 0 |
| MP_BIO | 1 | ERR588930 | 494,040 | 11,455 | 2.32% | 313 | 2,903 |
| MP_BIO | 2 | ERR588931 | 1,152,810 | 28,681 | 2.49% | 335 | 7,380 |
| MP_BIO | 3 | ERR588932 | 1,083,836 | 24,512 | 2.26% | 324 | 5,393 |
| MP_BIO | 4 | ERR588933 | 35,348 | 719 | 2.03% | 104 | 144 |
| MP_BIO | 5 | ERR588934 | 73,442 | 1,507 | 2.05% | 124 | 169 |
| MP_BIO | 6 | ERR588935 | 14,424 | 224 | 1.55% | 7 | 7 |
| MP_BIO | 7 | ERR588936 | 10,610 | 142 | 1.34% | 0 | 0 |
| MP_BIO | 8 | ERR588937 | 9,928 | 152 | 1.53% | 0 | 0 |
| MP_BIO | 9 | ERR588938 | 3,452 | 49 | 1.42% | 1 | 1 |
| MP_BIO | 10 | ERR588939 | 8,522 | 148 | 1.74% | 2 | 2 |
| QIAGEN | 1 | ERR588940 | 498,658 | 11,156 | 2.24% | 308 | 2,462 |
| QIAGEN | 2 | ERR588941 | 186,892 | 4,123 | 2.21% | 263 | 922 |
| QIAGEN | 3 | ERR588942 | 41,106 | 744 | 1.81% | 110 | 146 |
| QIAGEN | 4 | ERR588943 | 17,210 | 170 | 0.99% | 16 | 16 |
| QIAGEN | 5 | ERR588944 | 24,654 | 160 | 0.65% | 0 | 0 |
| QIAGEN | 6 | ERR588945 | 16,218 | 103 | 0.64% | 0 | 0 |
| QIAGEN | 7 | ERR588946 | 13,380 | 101 | 0.75% | 1 | 1 |
| QIAGEN | 8 | ERR588947 | 17,102 | 110 | 0.64% | 0 | 0 |
| QIAGEN | 9 | ERR588948 | 16,714 | 115 | 0.69% | 0 | 0 |
| QIAGEN | 10 | ERR588949 | 6,412 | 47 | 0.73% | 0 | 0 |
| PSP_PLUS | 1 | ERR588950 | 3,096 | 58 | 1.87% | 1 | 1 |
| PSP_PLUS | 2 | ERR588951 | 25,726 | 865 | 3.36% | 14 | 15 |
| PSP_PLUS | 3 | ERR588952 | 15,528 | 463 | 2.98% | 2 | 2 |
| PSP_PLUS | 4 | ERR588953 | 42,830 | 1,290 | 3.01% | 7 | 9 |
| none | - | ERR588954 | 620 | 16 | 2.58% | 1 | 1 |

Pass fractions run 0.6 to 3.4% across the Salter kits, and runs at the high dilutions see
only tens of reads: a CAMBIO run at dilution 5 or above sees 18 to 34, and none passes.

Only 21 of the 35 Salter runs appear in `alleles.tsv`; 14 gave no alleles:

| Kit | Runs with no alleles | Runs with alleles |
|---|---|---|
| CAMBIO | dilutions 4 to 10 (7) | dilutions 1 to 3 |
| MP_BIO | dilutions 7 and 8 (2) | dilutions 1 to 6, 9, 10 |
| QIAGEN | dilutions 5, 6, 8, 9, 10 (5) | dilutions 1 to 4, 7 |
| PSP_PLUS | none | dilutions 1 to 4 |
| no kit (`ERR588954`) | none | the run |

Across the Salter runs 378 distinct loci are called, against 3,281 across the plaque
samples; the runs past the first few dilutions of each kit hold one to a few loci. Every
one of the 3,653 distinct `locus_id` values in `alleles.tsv` is in
`results/catalog/tr-panel.tsv`.

### Small-dataset spike-in check

`spike-check.tsv` holds 30 genomes at each of the five depths and at the pool (5,000,000
pairs). Each genome expects 547 to 1,540 loci (a mean of 1,046).

| Read pairs | Mean exact | Lowest exact | Mean within one unit | Mean loci called | Mean loci unexpected |
|---|---|---|---|---|---|
| 1,000 | 0.989 | 0.667 | 0.994 | 7.2 | 0.8 |
| 10,000 | 0.997 | 0.926 | 0.999 | 63.8 | 10.3 |
| 100,000 | 0.998 | 0.977 | 0.999 | 405.6 | 76.3 |
| 1,000,000 | 0.999 | 0.982 | 0.999 | 766.7 | 152.5 |
| 3,000,000 | 0.999 | 0.983 | 0.999 | 835.9 | 171.6 |
| 5,000,000 (pool) | 0.999 | 0.981 | 0.999 | 852.7 | 180.3 |

The called loci grow with depth, from 7 at 1,000 pairs to 853 at the pool. The exact
fractions were measured on masked genomes, where many loci are `X` runs that cannot
misalign the way real sequence can. They are not evidence of accuracy on real sequence and
will be re-measured on unmasked genomes. The lowest exact fraction at 1,000 pairs is a
genome with few called loci.

## Next: stool and tongue

Not yet run. The 7 plaque samples are 10 GB compressed and publish 67 MB of reads, so the
other 267 samples (about 1.76 TB compressed) project to roughly 12 GB, or about 24 GB
while `work/` still holds the copies. Both sites fit together:

```sh
sbatch -p shared -c 1 --mem=4G -t 2-00:00:00 -J nf-alleles -o nf-alleles-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline filter,alleles \
          --filter_body_sites stool,tongue-dorsum \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

Plaque took 1 to 3 minutes per sample for 0.7 to 2 GB of compressed input, so the run is
dominated by how many task slots the queue grants. Run `--pipeline spike` again afterwards
to mix the kit genomes into every host.
