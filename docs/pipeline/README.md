# Running the pipeline on the cluster

Every step of the pipeline is a Nextflow process, and every run goes through the SLURM
head-job pattern below. This directory records the exact commands for each part and what
they produced.

| Page | Part | Output |
|---|---|---|
| [catalog.md](catalog.md) | `--pipeline catalog` | `results/catalog/`: the human-screened locus panel |
| [alleles.md](alleles.md) | `--pipeline filter`, `alleles`, `spike` | `results/{filter,alleles,spike}/`: gated reads, allele tables, the spike-in check |
| [entropy.md](entropy.md) | `entropy` thresholds | the pre-registered values of the entropy stage |
| [premise.md](premise.md) | premise gate (G2) | the pre-registered test that genuine taxa are more diverse across hosts than a clone |
| [classify.md](classify.md) | `--pipeline classify` | `results/classify/`: the contaminant classifier, the `decontam` baseline and the transfer test |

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
rm -f "${NXF_APPTAINER_CACHEDIR:-work/singularity}"/*project-{catalog,filter}-latest*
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

## Clean up

`work/` holds every task's directory and the `-resume` cache. Remove old runs with
`nextflow clean`:

```sh
~/.pixi/bin/pixi run -e nextflow nextflow clean -f -before <run name>
```

Deleting `work/` outright also removes the cached images unless `NXF_APPTAINER_CACHEDIR`
is set.
