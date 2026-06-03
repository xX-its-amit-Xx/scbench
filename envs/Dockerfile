# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------------------------------------
# Reproducible scBench image pinning BOTH the Python (Scanpy) and R (Seurat)
# stacks, bridged by the file-based subprocess bridge. This image is the
# source of truth for reproducibility; the conda yml files are best-effort pins.
# ---------------------------------------------------------------------------
FROM mambaorg/micromamba:1.5.8

LABEL org.opencontainers.image.title="scbench" \
      org.opencontainers.image.description="Reproducible cross-ecosystem single-cell integration benchmark" \
      org.opencontainers.image.licenses="GPL-3.0-or-later" \
      org.opencontainers.image.source="https://github.com/your-org/scbench"

USER root
# git is needed for remotes::install_github(sceasy); build-essential for some wheels.
RUN apt-get update && apt-get install -y --no-install-recommends \
        git ca-certificates build-essential procps \
    && rm -rf /var/lib/apt/lists/*

ENV MAMBA_DOCKERFILE_ACTIVATE=1
WORKDIR /opt/scbench

# --- Create the two conda environments (cache these layers) ---------------
COPY envs/environment-python.yml envs/environment-r.yml ./envs/
# pip's `-e ..[test]` line in the python yml needs the package metadata; copy it.
COPY pyproject.toml README.md ./
COPY scbench ./scbench

RUN micromamba create -y -n scbench-py -f envs/environment-python.yml && \
    micromamba create -y -n scbench-r  -f envs/environment-r.yml && \
    micromamba clean -a -y

# --- Install sceasy from GitHub into the R env (not on conda) --------------
RUN micromamba run -n scbench-r Rscript -e \
    'remotes::install_github("cellgeni/sceasy", upgrade = "never")'

# --- Copy the rest of the repo and install scbench CLI into the py env -----
COPY . .
RUN micromamba run -n scbench-py pip install --no-deps -e .

# Make the R scripts discoverable by the bridge regardless of CWD.
ENV SCBENCH_R_SCRIPTS_DIR=/opt/scbench/workflow/scripts
# Point the bridge at the R env's Rscript.
ENV SCBENCH_RSCRIPT=/opt/conda/envs/scbench-r/bin/Rscript

# Default to the python env on shell-in.
ENV ENV_NAME=scbench-py
CMD ["micromamba", "run", "-n", "scbench-py", "scbench", "--version"]
