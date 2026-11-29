# The decontam stage's image: R with the Bioconductor decontam package and optparse, for the
# contaminant screen. Build from the repository root, not from containers/, because the build
# copies pyproject.toml and pixi.lock:
#
#   pixi run build-container decontam
#
# One Dockerfile per stage, named for it, and one pixi environment per stage to match -- the
# same rule preprocess.Dockerfile follows. The `decontam` environment has no Python, so unlike
# the other stage images this one copies no source: the script a task runs comes from the
# workflow's bin/ directory.
FROM ghcr.io/prefix-dev/pixi:0.78.0-bookworm AS build

# /app is where the environment is installed and where it stays: pixi records absolute
# paths in the prefix, so the runtime stage below has to mount it back at the same path.
WORKDIR /app

COPY pyproject.toml pixi.lock ./

# --frozen, not --locked, for the reason preprocess.Dockerfile gives: --locked resolves
# every feature's path dependencies, including the inTRuder submodule this context
# leaves out.
RUN pixi install --frozen --no-progress -e decontam

FROM debian:bookworm-slim

# procps for Nextflow's task metrics, as in the other images.
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /app/.pixi/envs/decontam /app/.pixi/envs/decontam

# Tasks run Rscript, so the environment is on PATH rather than entered by an entrypoint, as
# in the other images.
ENV PATH=/app/.pixi/envs/decontam/bin:$PATH

# And again for login shells, because Debian's /etc/profile builds PATH from scratch.
RUN echo 'export PATH=/app/.pixi/envs/decontam/bin:$PATH' > /etc/profile.d/pixi-env.sh

# Tasks run as the submitting user under Apptainer, so nothing here writes to $HOME.
WORKDIR /work
