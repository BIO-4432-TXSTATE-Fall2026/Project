# Data and manifests

## Manifests come only from the CLI

- Files in `manifests/` (dataset specs `<name>.json` and lockfiles `<name>.lock.json`)
  must be produced by the project CLI (`pixi run new ...`, `pixi run sync ...`). Never
  write or edit them by hand. They are a reproducibility record.
- To demonstrate or test syncing, point the CLI at a scratch location with  
  `--manifests-dir` and `--data-dir`. Add real manifests to the repository only when  
  asked, and only by running the CLI.

## Prefer AWS S3 sources

- When a dataset is reachable both from an S3 bucket (including AWS Open Data buckets
  such as `sra-pub-run-odp`) and from an HTTP or FTP API, use the S3 bucket.

## Stream bulk reads, do not download them

- Raw reads are too large to store. Stream them from S3
  through the locus filter on the cluster instead of downloading them with `sync`.
- Record listings with `sync --no-download`. Design new data steps as per-sample
  stream-and-filter SLURM array tasks.
- Small inputs, such as reference genomes and allele tables, may still be downloaded.