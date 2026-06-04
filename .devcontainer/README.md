# scBench devcontainer

A ready-to-run development environment for scBench, usable in
[GitHub Codespaces](https://github.com/features/codespaces) or locally with
[VS Code Dev Containers](https://code.visualstudio.com/docs/devcontainers/containers).

## What gets installed

| Component | How |
|-----------|-----|
| Ubuntu 24.04 base | `mcr.microsoft.com/devcontainers/base` image |
| micromamba | `ghcr.io/mamba-org/devcontainer-feature/micromamba` feature |
| `scbench-py` conda env | `micromamba create -f envs/environment-python.yml` |
| scBench CLI | `pip install -e .` into `scbench-py` |
| Smoke dataset | `python scripts/make_smoke_data.py` (synthetic, no network) |
| Java 21 | devcontainer Java feature (required by Nextflow) |
| Nextflow | downloaded from `get.nextflow.io` and placed in `/usr/local/bin/` |

The R env (`scbench-r`, for Seurat/CCA/RPCA/SCT methods) is **not** installed
by default because it adds roughly 10 minutes to container startup. See
[Adding the R environment](#adding-the-r-environment) below.

## Opening in GitHub Codespaces

**Via the GitHub UI:**

1. Navigate to the repository on GitHub.
2. Click the green **Code** button, choose the **Codespaces** tab, then
   **Create codespace on main**.
3. Wait for `postCreateCommand` to finish (watch the creation log); the
   scBench CLI and smoke data will be ready when it completes.

**Via the GitHub CLI:**

```bash
gh codespace create --repo <owner>/scbench --branch main
gh codespace ssh                    # connect to the running codespace
```

## Opening locally (VS Code Dev Containers)

1. Install the
   [Dev Containers extension](https://marketplace.visualstudio.com/items?itemName=ms-vscode-remote.remote-containers)
   and Docker Desktop (or Podman).
2. Open the repository folder in VS Code.
3. When prompted "Reopen in Container", click it (or run
   **Dev Containers: Reopen in Container** from the command palette).

## Running the smoke benchmark

Once inside the container (Codespace terminal or VS Code integrated terminal):

```bash
# Run the full smoke benchmark — no network required, smoke data is pre-generated.
micromamba run -n scbench-py scbench run -c configs/smoke.yaml --no-download
```

Results are written to `results_smoke/`.

## Running via Nextflow

```bash
# Activate the Python env so the `scbench` CLI is on PATH for Nextflow processes.
micromamba activate scbench-py

# Run the smoke workflow (local executor, smoke config).
nextflow run workflow/main.nf -profile test
```

Nextflow HTML reports (timeline, DAG) are written to `results/_nextflow/`.

## Adding the R environment

The R env adds Seurat 5, SCTransform, sceasy, and the file-based bridge
that lets the Python orchestrator call Seurat methods as subprocesses. See
[`envs/README.md`](../envs/README.md) for full details.

To build it inside the devcontainer:

```bash
# Build the R conda env (~5-10 min):
micromamba create -f envs/environment-r.yml -y

# Install sceasy from GitHub (not on conda):
micromamba run -n scbench-r Rscript -e 'remotes::install_github("cellgeni/sceasy")'

# Tell the bridge where to find Rscript:
export SCBENCH_RSCRIPT="$(micromamba run -n scbench-r which Rscript)"
```

Then add `seurat_cca`, `seurat_rpca`, or `seurat_sct` to the `methods` list
in your config and re-run `scbench run`.

To make this automatic on container creation, uncomment the `05-r-env` step
in `.devcontainer/devcontainer.json`.
