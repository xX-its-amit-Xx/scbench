<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# scBench

**A reproducible benchmarking harness for single-cell RNA-seq integration &
clustering methods — across *both* the Python (Scanpy) and R (Seurat) ecosystems.**

[![CI](https://github.com/your-org/scbench/actions/workflows/ci.yml/badge.svg)](https://github.com/your-org/scbench/actions/workflows/ci.yml)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-3.10%20|%203.11-blue)

scBench runs the **same** integration + clustering task through many methods,
scores them on the standard batch-mixing and bio-conservation metrics, and emits
a tidy results table, publication-style plots, and a **self-contained HTML
report** ranking the methods on your dataset — all driven by a declarative YAML
config and wrapped in a containerized Nextflow pipeline so results are
reproducible.

---

## What / why / who

- **What.** A config-driven pipeline that benchmarks scRNA-seq batch-integration
  methods from two ecosystems on identical, fixed preprocessing, using
  `scib`-style metrics (with transparent in-house fallbacks).
- **Why.** Comparisons in papers and blog posts are often apples-to-oranges
  (different preprocessing, different metrics, Python-only or R-only). scBench
  fixes the preprocessing, standardizes the metrics, bridges Python↔R cleanly,
  and makes the whole thing reproducible from `config + container`.
- **Who.** Method developers validating a new integration method; analysts
  choosing a method for *their* data; reviewers/educators who want a transparent,
  runnable reference.

## Methods compared

| Method | Ecosystem | Backend | Notes |
|--------|-----------|---------|-------|
| `unintegrated` | Python | Scanpy | no-correction baseline (the control) |
| `harmony` | Python | harmonypy | corrects the PCA embedding |
| `bbknn` | Python | bbknn | **graph-only** (corrects the kNN graph) |
| `scvi` | Python | scvi-tools | deep generative latent space |
| `seurat_cca` | R | Seurat | CCA anchors |
| `seurat_rpca` | R | Seurat | RPCA anchors (faster, scalable) |
| `seurat_sct` | R | Seurat + SCTransform | SCT residual integration |

## Metrics

| Metric | Group | Measures | Orientation (as reported) |
|--------|-------|----------|---------------------------|
| `ari` | bio-conservation | cluster vs cell-type agreement | higher = better |
| `nmi` | bio-conservation | cluster vs cell-type mutual info | higher = better |
| `silhouette` | bio-conservation | cell-type separation in embedding | rescaled to [0,1] |
| `clisi` | bio-conservation | label consistency of neighbourhoods | reported so higher = better |
| `ilisi` | batch-correction | batch mixing of neighbourhoods | higher = better |
| `kbet` | batch-correction | local vs global batch composition | `1 − rejection` |
| `graph_connectivity` | batch-correction | same-type cells connected across batches | higher = better |

Overall score = `0.6 · mean(bio-conservation) + 0.4 · mean(batch-correction)`
(the scIB convention; weights live in `scbench/constants.py`). Every metric is
oriented so **higher is always better**. See [`docs/metrics.md`](docs/metrics.md).

## Results table (placeholder)

> ![results table placeholder](assets/results_table.png)
>
> *Placeholder — generate a real one by running the smoke benchmark
> (`scbench run -c configs/smoke.yaml --no-download`) and screenshotting
> `results_smoke/report.html`. We do not ship fabricated benchmark numbers.*

---

## Quickstart

### 0. Install (from source)

```bash
git clone https://github.com/your-org/scbench && cd scbench
# Light install (orchestration/scoring/report only):
pip install -e ".[test]"
# Full scientific stack via conda (recommended):
micromamba create -f envs/environment-python.yml   # Python methods + metrics
micromamba create -f envs/environment-r.yml         # Seurat methods (then install sceasy, see envs/README.md)
```

### A. One command on synthetic data (no downloads)

```bash
python scripts/make_smoke_data.py                  # writes data/smoke.h5ad
scbench run -c configs/smoke.yaml --no-download    # preprocess→integrate→score→report
open results_smoke/report.html                     # the self-contained report
```

### B. Full benchmark via Nextflow

```bash
# Fill the dataset URLs/checksums first (see docs/cookbook/01).
nextflow run workflow/main.nf -profile docker --config configs/full.yaml
```

### C. Docker (both stacks pinned)

```bash
docker build -t scbench -f envs/Dockerfile .
docker run --rm -v "$PWD:/data" scbench \
    micromamba run -n scbench-py scbench run -c /data/configs/smoke.yaml --no-download
```

Explore what's registered:

```bash
scbench list           # all methods and metrics
```

## Pipeline

```mermaid
flowchart LR
    A[download<br/>+ md5 verify] --> B[preprocess<br/>normalize · HVG · PCA]
    B --> C{per method}
    subgraph Python [Python · Scanpy stack]
      C --> H[harmony]
      C --> K[bbknn]
      C --> V[scvi]
      C --> U[unintegrated]
    end
    subgraph R [R · Seurat stack · via subprocess bridge]
      C --> CC[seurat_cca]
      C --> RP[seurat_rpca]
      C --> ST[seurat_sct]
    end
    H & K & V & U & CC & RP & ST --> CL[uniform<br/>neighbours · Leiden · UMAP]
    CL --> S[score<br/>batch + bio metrics]
    S --> AG[aggregate<br/>results.csv]
    AG --> RPT[HTML report<br/>+ plots]
```

## Python ↔ R bridge

The R (Seurat) methods run in a **separate process and conda env**, driven by
`Rscript`. Data crosses the boundary as files: Python writes the input `.h5ad`
(raw counts), the R script loads it into a Seurat object with
[`sceasy`](https://github.com/cellgeni/sceasy), runs the integration, and writes
the integrated embedding as an **`embedding.csv`** that the Python side merges
into the original AnnData's `obsm["X_emb"]`. This embedding-only handshake
decouples us from sceasy's version-dependent (and on SeuratObject 5, broken)
Seurat→AnnData export. The bridge also runs `Rscript` in an environment
activated for R's own conda env to avoid cross-environment DLL/ABI crashes. Full
details and conversion gotchas are in [`docs/bridging.md`](docs/bridging.md).

## Why Nextflow? (and not a plain script)

Picking a real workflow framework is deliberate:

- **Per-task environments.** Each process declares its own conda env / container,
  so the Python tasks and the R (Seurat) tasks run in their own pinned stacks
  without dependency conflicts — exactly the Python/R split scBench needs.
- **Trivial parallelism.** The `(dataset × method)` matrix fans out across cores
  / cluster nodes / cloud with no extra code.
- **Resume & caching.** `-resume` re-runs only what changed.
- **Portability.** The same pipeline runs locally, on SLURM, or on AWS Batch by
  switching an executor — no rewrite.
- **Provenance.** Nextflow emits a timeline, DAG, and resource report per run.

We chose Nextflow over Snakemake mainly for its first-class per-process
container/conda model and cloud executors; Snakemake would also work and the
stage boundaries (each a `scbench` subcommand) are framework-agnostic.

## Repository layout

```
scbench/            Python package
  io.py metrics.py plotting.py report.py pipeline.py cli.py rbridge.py preprocess.py
  registry.py config.py constants.py        # the extensibility + contract core
  methods/          python_methods.py · r_methods.py
  templates/        report.html.j2 · report.css
workflow/           Nextflow pipeline (main.nf, nextflow.config) + R scripts
  scripts/          _common.R · seurat_{cca,rpca,sct}.R
envs/               environment-python.yml · environment-r.yml · Dockerfile
configs/            full.yaml · smoke.yaml · datasets.yaml
scripts/            make_smoke_data.py · download_data.py · checksums.md5
tests/              pytest suite (light + heavy + rbridge markers)
docs/               architecture · metrics · bridging · what-it-measures · cookbook/
results*/           generated outputs (gitignored)
```

## What this benchmark does and does **not** measure

**Does:** the *relative* batch-mixing vs biological-structure preservation of each
method, **under a fixed shared preprocessing**, on **the datasets and parameters
you configure**.

**Does not:** establish absolute biological correctness; guarantee the ranking
generalizes to other data; measure rare-population recovery, trajectory/lineage
preservation, or runtime/memory at atlas scale (beyond any timings shown). The
metrics are **proxies**, and the "ground-truth" labels are themselves imperfect.
Read [`docs/what-it-measures.md`](docs/what-it-measures.md) before quoting a
ranking — it is a starting point for your own validation, not a verdict.

## Documentation

- [Architecture & data contract](docs/architecture.md)
- [Metrics explained](docs/metrics.md)
- [The Python↔R bridge](docs/bridging.md)
- [What it does and does not measure](docs/what-it-measures.md)
- **Cookbook** (worked, runnable recipes): [docs/cookbook/](docs/cookbook/)
  1. [Benchmark integration methods on the pancreas dataset](docs/cookbook/01-benchmark-pancreas.md)
  2. [Add your own method in ~20 lines](docs/cookbook/02-add-your-own-method.md)
  3. [Add your own dataset](docs/cookbook/03-add-your-own-dataset.md)
  4. [Interpret the report](docs/cookbook/04-interpret-the-report.md)
  5. [Export results back to Scanpy & Seurat](docs/cookbook/05-export-to-scanpy-and-seurat.md)

## Citing

If you use scBench, please cite this repository (see [`CITATION.cff`](CITATION.cff))
**and** the underlying methods/metrics you report: scib (Luecken et al. 2022),
Scanpy, Seurat, Harmony, scVI, BBKNN, and the LISI/kBET metric papers.

## License

GNU General Public License v3.0 — see [`LICENSE`](LICENSE).
