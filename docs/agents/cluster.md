# Cluster (leap2)

Heavy pipeline steps run on the leap2 SLURM cluster (`leap2.txstate.edu`). For the setup and launch procedure, see `docs/HPC/RUNNING.md` and
`docs/HPC/SLURM.md`.

## SLURM

- There is no default partition. Use `--partition=shared` (compute-[001-108]) for CPU
  jobs.
- Compute nodes have outbound HTTPS to S3, so tasks can stream reads directly.

## The VPN drops often

- Leap2 is sometimes reached over a VPN that disconnects repeatedly. While it is down,  
  the hostname does not resolve and ssh exits with 255.
- Launch every run as a detached `sbatch` head job. Never tie a run to an open ssh
  session.
- When polling, use `ssh -o ConnectTimeout=15` and treat an ssh or DNS failure as  
  "unknown, retry later", not as a job failure.
## Container extraction fills a node's /tmp

- Leap2's Apptainer has no `squashfuse`, so every task extracts its image into a sandbox
  under `/tmp` (about 20 GB per node). Several tasks extracting a large image at once fill
  it, and the tasks exit 255 with "no space left on device".
- Pass `--apptainer_tmpdir /scratch/$USER/apptainer-tmp` to every `slurm,apptainer` run, so
  extraction goes to the shared scratch filesystem instead (see `conf/apptainer.config`).
