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

On the cluster, from `~/Project`, with `results/catalog/tr-panel.fa` already published.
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
| `alleles_anchor`, `alleles_mismatches` | unset (the `loci_anchor` of 20), 1 |
| `spike_spec` | `reference/kit` (30 genomes) |
| `spike_reads` | 1,000, 10,000, 100,000, 1,000,000 and 3,000,000 read pairs: the check's depths and the contamination depths |
| `spike_pool` | 5,000,000 read pairs per genome, the pool each host's draw is taken from |
| `spike_seed` | 1 (simulation, batches and draws) |
| `spike_duplicates`, `spike_alpha` | 2 duplicate-kit batches, Dirichlet concentration 1.0 |
| `spike_cross` | true: every batch is mixed into every host at every depth (7 hosts × 8 batches × 3 depths = 168 samples); false deals the hosts to the batches round-robin |
| `spike_hosts`, `spike_host_pattern` | unset and `^SRS`: every HMP sample in `alleles.tsv` |

The gate builds a hdist-1 index of the panel of about 224 million k-mers. `TR_FILTER` and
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
