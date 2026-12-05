# Running the pipeline on the cluster

Every step of the pipeline is a Nextflow process, and every run goes through the SLURM
head-job pattern below. This directory records the exact commands for each part and what
they produced.

| Page | Part | Output |
|---|---|---|
| [catalog.md](catalog.md) | `--pipeline catalog` | `results/catalog/`: the human-screened locus panel |
| [alleles.md](alleles.md) | `--pipeline filter`, `alleles`, `spike` | `results/{filter,alleles,spike}/`: gated reads, allele tables, the spike-in check |
| [entropy.md](entropy.md) | `entropy` thresholds | the pre-registered values of the entropy stage |
| [classify.md](classify.md) | `--pipeline classify` | `results/classify/`: the contaminant classifier, the `decontam` baseline and the transfer test |
| [ladder.md](ladder.md) | `ladder`, `strain`, `subjects` | `results/ladder/`, `results/strain/`, `results/entropy/subjects.tsv`: the protocol v2 controls |
| [explore.md](explore.md) | `entropy explore` | `results/entropy/explore-*.tsv`: the exploratory TR comparison (never a claim) |

## Pilot run

The pilot is one head job over a small data set: the 7 subgingival-plaque samples, the 38
tongue-dorsum discovery samples (about 230 GB streamed), the 35 Salter runs, and the
simulated kit spike-ins mixed into the 7 plaque hosts at 1e4, 1e5 and 1e6 read pairs. Stool
is left out because none of the six target genera is a stool genus. A third sample source,
the 41 runs of four single strains in `reference/isolate-clones`, is filtered with
`--filter_sra_specs contaminants/salter-reads,reference/isolate-clones` and listed in the
sample table by `--samples_clone_spec reference/isolate-clones`. After pushing, rebuild
the images (below) and delete every cached `project-*-latest` image, since the catalog,
filter, entropy and classify code all changed. Then:

```sh
sbatch -p shared -c 1 --mem=4G -t 0-06:00:00 -J nf-pilot -o nf-pilot-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline \
          --pipeline catalog,filter,alleles,spike,entropy,classify \
          --filter_body_sites subgingival-plaque,tongue-dorsum-discovery \
          --filter_sra_specs contaminants/salter-reads \
          --spike_hosts SRS013950,SRS014107,SRS014477,SRS014691,SRS019029,SRS019129,SRS063215 \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

The catalog is rebuilt from the unmasked kit and *S. bongori* genomes, so the read filter
has to wait for its gate. The spike simulation starts at once and runs beside it. The
results to read first:

| Question | Where |
|---|---|
| How many target loci survive the specificity screen | `results/catalog/tr-panel-species.tsv` (`kept`, `nonspecific_loci`, `multicopy_loci`) |
| H1 on real data: is each genuine genus more diverse across hosts than the real *S. bongori* clone? | `results/entropy/h1.tsv`, `analysis == clone_by_genus`, metric `jsd_excess` |
| Does the gap hold as depth falls? | `h1.tsv`, `analysis == titration`, `other == control` |
| Method check: does a known simulated clone read as clonal? | `h1.tsv`, `headline` and `mixed_model` against `contaminant` |
| Does the classifier, trained on simulated clones, call the real clone clonal? | `results/classify/genus-calls.tsv`, the `salter:all` *Salmonella* row |
| Does the between-sample test reject per-host strains and not shared ones, and at what depth? | `ladder.tsv`, `analysis == arm`: `n_informative`, `p_acat`, `median_informative_excess`; figure `ladder` |
| Is the ladder informative enough to set a detection limit? | `ladder.tsv`, `n_informative` in `per_host` against `ladder_min_informative` (not met in the wave 4 rerun) |
| Does the host alone cover the ladder loci? | `ladder.tsv`, `analysis == background` |
| Do the mixed BAMs read as the right strain relationships in inStrain? | `baseline-ladder.tsv`: `median_popANI`, `frac_same_strain`, `median_compared_frac` |
| Do samples of one subject share alleles more than samples of different subjects? | `results/entropy/subjects.tsv`, `metric == frac_diff`, `auc` and `q`; figure `subjects` |
| How do the exploratory features differ between kit and target loci? (confounded; not a claim) | `explore-contrasts.tsv`, `explore-mi.tsv`, `explore-panel.tsv`; figures `explore-panel`, `explore-auc`, `explore-nmi`, `explore-entropy-length`, `explore-entropy-allele`; see [explore.md](explore.md) |

Setup that is done once per clone (Pixi, Apptainer, `.env`, registry access) is in
[HPC/RUNNING.md](../HPC/RUNNING.md). The process and parameter reference is
[workflows/pipeline/README.md](../workflows/pipeline/README.md).

## Connect

```sh
ssh leap2
cd ~/Project
```

`leap2.txstate.edu` resolves only on the campus network or VPN. A dropped connection is
not a failed job: anything started with `sbatch` keeps running. A command that needs the
ssh session to stay open does not, so only ever launch work as a detached `sbatch` job.
When an `ssh` call fails with a DNS or connect error, treat the job state as unknown and
ask again later. Poll every 10 to 15 minutes with `ssh -o ConnectTimeout=15`.

## Update the clone and the images

Push to `main`, then on the cluster:

```sh
git pull --ff-only
git submodule update --init
```

The cluster runs the code in the clone, but the tools run inside the images, and code that
is baked into an image (`src/python/hmp_project`, which is the `${params.cli}` every
process calls) only changes when the image is rebuilt. After any change to that code or to
an environment:

```sh
gh workflow run containers.yml --ref main     # on a machine with gh
gh run watch                                  # wait for all three builds
```

Then delete the cached copies, so the next run pulls the new ones. Without
`NXF_APPTAINER_CACHEDIR` the cache is `work/singularity`:

```sh
rm -f "${NXF_APPTAINER_CACHEDIR:-work/singularity}"/*project-*-latest*
```

## Launch as a head job

The Nextflow driver is itself a small SLURM job, which submits each task as its own job
and survives the end of the ssh session:

```sh
sbatch -p shared -c 1 --mem=4G -t 1-00:00:00 -J nf-<part> -o nf-<part>-%j.log \
  --wrap "~/.pixi/bin/pixi run pipeline --stage pipeline --pipeline <part> \
          -profile slurm,apptainer --slurm_queue shared -ansi-log false -resume"
```

Follow it with `squeue -u $USER` and `tail nf-<part>-<jobid>.log`. Pixi is not on `PATH`
on the cluster, so call it by path. `-resume` reuses every task whose inputs are
unchanged, so rerunning after a fix repeats only the tasks that changed.

When a task fails, the log names its work directory. Read `work/<hash>/.command.err` and
`.command.sh` there, and list the run's tasks with `nextflow log`.

## Where outputs land

Published results go to `results/<part>/`, copied out of `work/`. The pipeline never
stores bulk sequence there: genomes are synced inside a task and deleted at its end, and
reads are streamed.

## Figures

`hmp_project figures` builds the pilot presentation's six figures (`h1-clone`,
`h1-isolates`, `h1-depth`, `simulated`, `classifier`, `h2-pcoa`) from the published tables:

```
~/.pixi/bin/pixi run -e figures python -m hmp_project figures --results results --out results/figures
```

- Inputs under `--results`: `entropy/h1.tsv`, `entropy/locus-entropy.tsv`,
  `entropy/h2.tsv`, `entropy/h2-pcoa.tsv` and `classify/scores.tsv`. `h2-pcoa` plots the
  `hmp_target_by_center` ordination: samples coloured by center, shaped by body site, with
  the PERMANOVA R², p and sample count. A figure whose inputs are missing or empty is skipped with a
  printed reason. `--min-samples` defaults to the entropy stage's `MIN_SAMPLES`.
- Outputs in `--out`, per figure: `<name>.png` (300 dpi) and `<name>.svg`, both with a
  transparent background, and `<name>.tsv`, the plotted values.

## Clean up

`work/` holds every task's directory and the `-resume` cache. Under the `slurm` profile a
run that succeeds deletes its own task directories (`cleanup = true` in
`conf/slurm.config`). Remove failed runs with `nextflow clean`:

```sh
~/.pixi/bin/pixi run -e nextflow nextflow clean -f -before <run name>
```

Deleting `work/` outright also removes the cached images unless `NXF_APPTAINER_CACHEDIR`
is set.
