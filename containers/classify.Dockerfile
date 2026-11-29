# The classify stage's image: the project CLI with scikit-learn, lightgbm, shap, pandas, scipy
# and statsmodels, for the classifiers. Build from the repository root, not from containers/,
# because the build copies src/, pyproject.toml and pixi.lock:
#
#   pixi run build-container classify
#
# One Dockerfile per stage, named for it, and one pixi environment per stage to match -- the
# same rule preprocess.Dockerfile follows. It is a stage of its own, on Python 3.13 in its own
# solve group, so changing the classifiers never changes the image the other stages use.
#
# The `classify` environment is why this image needs no dependency list of its own:
# pixi.lock pins the libraries.
FROM ghcr.io/prefix-dev/pixi:0.78.0-bookworm AS build

# /app is where the environment is installed and where it stays: pixi records absolute
# paths in the prefix -- the editable install of hmp_project is a .pth file holding
# /app/src/python -- so the runtime stage below has to mount it back at the same path.
WORKDIR /app

# Only what the solve and the editable install read, so an edit to the workflows or the
# docs does not invalidate this layer.
COPY pyproject.toml pixi.lock ./
COPY src/python ./src/python

# --frozen, not --locked, for the reason preprocess.Dockerfile gives: --locked resolves
# every feature's path dependencies, including the inTRuder submodule this context
# leaves out.
RUN pixi install --frozen --no-progress -e classify

FROM debian:bookworm-slim

# procps for Nextflow's task metrics, as in the other images.
RUN apt-get update \
    && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /app/.pixi/envs/classify /app/.pixi/envs/classify
COPY --from=build /app/src/python /app/src/python

# Tasks run `python -m hmp_project classify` and `python -m hmp_project samples`, so the
# environment is on PATH rather than entered by an entrypoint, as in the other images.
ENV PATH=/app/.pixi/envs/classify/bin:$PATH

# And again for login shells, because Debian's /etc/profile builds PATH from scratch.
RUN echo 'export PATH=/app/.pixi/envs/classify/bin:$PATH' > /etc/profile.d/pixi-env.sh

# Tasks run as the submitting user under Apptainer, so nothing here writes to $HOME.
WORKDIR /work
