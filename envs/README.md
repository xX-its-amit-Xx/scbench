# Environments

scBench deliberately uses **two** conda environments, bridged by a file-based
subprocess call (see [`docs/bridging.md`](../docs/bridging.md)):

| Env | File | Stack | Used for |
|-----|------|-------|----------|
| `scbench-py` | `environment-python.yml` | Scanpy, scvi-tools, harmonypy, bbknn, scib | orchestration, Python methods, metrics, plotting, report |
| `scbench-r`  | `environment-r.yml` | Seurat, SCTransform, sceasy, reticulate | the Seurat (CCA/RPCA/SCT) methods |

Why two envs? The Python and R single-cell stacks have conflicting,
hard-to-co-solve dependency graphs. Isolating them removes the conflict and
gives crash isolation — an R segfault can't take down the Python orchestrator.
The bridge hands data over as `.h5ad` + `embedding.csv` on disk.

## Build the environments

```bash
# Python stack
micromamba create -f envs/environment-python.yml      # or conda/mamba

# R stack
micromamba create -f envs/environment-r.yml
# sceasy is NOT on conda — install it from GitHub into the R env:
micromamba run -n scbench-r Rscript -e 'remotes::install_github("cellgeni/sceasy")'
```

Tell the bridge which `Rscript` to use (only needed if it isn't first on PATH):

```bash
export SCBENCH_RSCRIPT="$(micromamba run -n scbench-r which Rscript)"
```

## Docker (exact reproducibility)

The [`Dockerfile`](Dockerfile) builds **both** stacks into one image, installs
sceasy from GitHub, and installs the `scbench` CLI. This image is the
reproducibility source of truth; the conda yml files are best-effort version
pins that may drift as upstream channels update.

```bash
docker build -t scbench -f envs/Dockerfile .
docker run --rm scbench                       # prints `scbench --version`
docker run --rm -v "$PWD:/data" scbench \
    micromamba run -n scbench-py scbench run -c /data/configs/smoke.yaml --no-download
```

## Honest caveat

`conda`/`micromamba` solves can resolve slightly different builds over time even
with pins. For a frozen, citable environment, use the Docker image (optionally
pin it by digest) or export a `conda-lock` / `micromamba env export --explicit`
lockfile from a known-good solve.
