# The strain baseline's image: the project CLI, which owns the stream, with bowtie2 to map,
# samtools to keep the mapped reads in a sorted BAM, and inStrain to profile and compare
# them. Build from the repository root, not from containers/, because the build copies
# src/, pyproject.toml and pixi.lock:
#
#   pixi run build-container strain
#
# The `strain` environment is why this image needs no dependency list of its own:
# pixi.lock pins bowtie2, samtools, inStrain, and the lbzip2 and fasterq-dump the stream
# unpacks with.
FROM ghcr.io/prefix-dev/pixi:0.78.0-bookworm AS build

# /app is where the environment is installed and where it stays: pixi records absolute
# paths in the prefix -- the editable install of hmp_project is a .pth file holding
# /app/src/python -- so the runtime stage below has to mount it back at the same path.
WORKDIR /app

COPY pyproject.toml pixi.lock ./
COPY src/python ./src/python

# --frozen, not --locked, for the reason preprocess.Dockerfile gives.
RUN pixi install --frozen --no-progress -e strain

FROM debian:bookworm-slim

# procps for Nextflow's task metrics, as in the other images.
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /app/.pixi/envs/strain /app/.pixi/envs/strain
COPY --from=build /app/src/python /app/src/python

# Tasks run `python -m hmp_project strain-map`, which spawns bowtie2, samtools and
# lbzip2 by name, and `inStrain` for the stage after it. All are in the prefix's bin/ on
# linux-64, so PATH is the whole activation, as in the other images.
ENV PATH=/app/.pixi/envs/strain/bin:$PATH

# And again for login shells, because Debian's /etc/profile builds PATH from scratch.
RUN echo 'export PATH=/app/.pixi/envs/strain/bin:$PATH' > /etc/profile.d/pixi-env.sh

# Tasks run as the submitting user under Apptainer, so nothing here writes to $HOME.
WORKDIR /work
