# `reference/isolate-clones`

41 Illumina whole-genome runs of four single bacterial strains, each strain sequenced many
times, from the SRA. A strain is one clone, so the runs of a strain are repeated draws of
the same genome and the tandem-repeat alleles they show are the clone's own. They are the
third read source after HMP and Salter, and the real-data clonal cohorts for the panel
species: *Streptococcus pyogenes* SF370 and M3B, *Streptococcus pneumoniae* TIGR4 and
*Porphyromonas gingivalis* W50. Which run is which strain is in
[`clone-runs.md`](../../data/derived/clone-runs.md).

```sh
pixi run new reference/isolate-clones --dataset=sra \
  --accession=DRR035018 ...  # one --accession per run, 41 in all
  "--description=Repeated Illumina WGS runs of single bacterial strains (S. pyogenes SF370 \
and M3B, S. pneumoniae TIGR4, P. gingivalis W50), SRA; streamed through the locus filter, \
never stored"
pixi run sync manifests/reference/isolate-clones.json --no-download
```

| Strain | Runs | Study |
| ------ | ---- | ----- |
| *S. pyogenes* SF370 | `DRR035018 DRR035020 DRR035022 DRR035023 DRR035025 DRR035028 DRR035030 DRR035038 DRR035043 DRR035045 DRR035049 DRR035050` (12) | `DRP003577`, NCGM |
| *S. pyogenes* M3B | `DRR035076 DRR035081 DRR035085 DRR035087 DRR035090 DRR035091 DRR035092 DRR035094 DRR035096 DRR035098 DRR035101 DRR035104` (12) | `DRP003577`, NCGM |
| *S. pneumoniae* TIGR4 | `SRR364151 SRR364152 SRR364153 SRR364157 SRR364158 SRR392829 SRR6041261 SRR6041503 SRR6293560 SRR6293740 SRR8130456 SRR8130497` (12) | 6 from `SRP009303` (Broad); 2 each from `SRP117740`, `SRP125037`, `SRP167146` (St. Jude) |
| *P. gingivalis* W50 | `ERR985473 ERR985474 ERR985475 ERR985476 SRR413299` (5) | `ERP011510` (Melbourne Dental School); `SRP011027` (JCVI) |

## Selection rule

From the frozen SRA metadata snapshot, `manifests/sra-metadata-freeze.json` (09_01_2020), the
candidates are runs of a panel species with Illumina, `PAIRED`, `GENOMIC`, `WGS`, an average
spot length of at least 190 and 150 to 1200 Mb, whose sample's `strain_sam` names one strain.
Per strain, a seeded sample of the counts above was drawn per study (Python `random.seed(1)`,
`random.sample` over the study's runs sorted by accession), with `libraryselection` `RANDOM`.
W50 is every Illumina paired W50 run in the snapshot, which is why it has 5 runs.

*S. pneumoniae* R6 (Université Laval) is excluded: its runs come from transformation
experiments, so its genomes carry donor DNA and are not one clone.

41 `.sra` objects, 12.8 GB in all (94 MB to 1.4 GB each), from the `sra-pub-run-odp` bucket,
dataset `sra`. **Listing only:** the pipeline's filter fetches one run at a time into its
task directory, unpacks it with `fasterq-dump --split-spot --stdout` straight into the k-mer
gate, and deletes the archive. The runs are far larger than Salter's, so each filter task
needs room for its largest archive.

## Used by

- `--filter_sra_specs=contaminants/salter-reads,reference/isolate-clones` makes one filter
  sample per run, named by the run accession.
- `--samples_clone_spec=reference/isolate-clones` lists the runs in `samples.tsv` with a
  `source` of `clone` and the clone label in `site`.
- `extract manifests/sra-metadata-freeze.json --from-lock
  manifests/reference/isolate-clones.lock.json --profile clone` builds
  [`clone-runs.tsv`](../../data/derived/clone-runs.md).

## Traps

- **Do not sync without `--no-download`.** The reads are meant to be gated, not kept.
- **Read lengths vary.** Runs are 2x95 to 2x225, so the clones are not one read length;
  `alleles_max_read_length` trims every arm to a common length.
- **Sample is the run accession.** `DRR035018`, not the `DRS` sample; join to
  `clone-runs.tsv` on `run`.
- **Mates share a name.** `fasterq-dump --split-spot` writes `/1` and `/2` suffixes, so
  `alleles` collapses a pair into one fragment as it does for HMP and Salter.
- **Strains span centers.** The TIGR4 runs come from the Broad and St. Jude, so the cohort
  mixes sequencing centers and library preparations.
- **Not spiked.** `spike_host_pattern` keeps only `SRS` hosts, so clone runs are never hosts
  for the simulated spike-ins.
