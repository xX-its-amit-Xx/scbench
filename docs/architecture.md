# scBench Architecture & Data Contract

This document is the **single source of truth** for how scBench fits together.
Every method wrapper, metric, R script, Nextflow process, and the report all
obey the contracts described here. If you are extending scBench, read this
first; if you are an automated contributor, treat the signatures and key names
below as fixed.

---

## 1. The benchmark, in one sentence

For each **(dataset × method)** pair, scBench produces a standardized integrated
representation, clusters it identically, scores it with batch-mixing and
bio-conservation **metrics**, and aggregates everything into a tidy CSV, a set
of plots, and a self-contained HTML report ranking the methods.

```
download → preprocess → [per method: integrate → cluster → embed] → [per metric: score] → aggregate → report
```

## 2. Pipeline stages (the DAG)

| Stage | CLI command | Input | Output |
|-------|-------------|-------|--------|
| Download | `scbench download` | config | `data/<name>.h5ad` (+ md5 verify) |
| Preprocess | `scbench preprocess` | raw `.h5ad` | `preprocessed.h5ad` (shared HVG+PCA) |
| Integrate | `scbench run-method` | `preprocessed.h5ad` | `integrated.h5ad` (per method) |
| Score | `scbench run-metrics` | `integrated.h5ad` | `metrics.json` (per method) |
| Aggregate | `scbench aggregate` | many `metrics.json` | `results.csv` |
| Report | `scbench report` | `results.csv` + `integrated.h5ad`s | `report.html` + plots |

Nextflow wires these as processes (see `workflow/main.nf`); the CLI lets a user
run any single stage by hand (this is what the cookbook uses).

## 3. Standardized AnnData slots (see `scbench/constants.py`)

The contract between stages is carried *in the AnnData object*:

- `obsm["X_pca"]` (`PCA_KEY`) — uncorrected baseline PCA, identical for every
  method (computed once in preprocessing, copied into each method's input).
- `obsm["X_emb"]` (`EMB_KEY`) — the **integrated** embedding a method produces.
  Embedding-based metrics and the UMAP are computed on this.
- `obsm["X_umap"]` (`UMAP_KEY`) — 2-D UMAP of `X_emb`, for the embedding grid.
- `obs["scbench_clusters"]` (`CLUSTER_KEY`) — Leiden labels computed on `X_emb`.
- `uns["scbench_run"]` (`PROVENANCE_KEY`) — dict: `{method, ecosystem, params,
  runtime_s, peak_mem_mb, graph_only, versions}`.

**Graph-only methods (BBKNN)** do not produce a new embedding. They set
`uns["scbench_run"]["graph_only"] = True`, copy `X_pca` into `X_emb` for
plotting, and leave a corrected neighbours graph in `obsp`. Embedding metrics
that cannot use a corrected graph return `NaN` for these methods (handled in
`scbench/metrics.py`).

The two per-dataset config keys `batch_key` and `label_key` name the `obs`
columns holding the **batch/technology** and the **ground-truth cell type**.

## 4. Method runner contract (`scbench/registry.py`)

A method is a Python callable registered with `@register_method`:

```python
@register_method("harmony", ecosystem="python", description="Harmony integration")
def run_harmony(adata, *, batch_key, label_key, params, seed):
    # ... lazy-import harmonypy here ...
    adata.obsm[EMB_KEY] = corrected
    return adata
```

Rules:
- **Signature**: `(adata, *, batch_key, label_key, params, seed) -> AnnData`.
- Must populate `obsm["X_emb"]` (or set `graph_only=True` and the flag in uns).
- Must **not** read or write files (the CLI does IO); must not mutate the
  caller's object in a way that leaks across methods (operate on a copy).
- **Heavy imports must be lazy** (inside the function body) so `import scbench`
  works in a minimal env.
- R methods register a thin Python wrapper (`ecosystem="r"`) that calls
  `scbench.rbridge.run_r_method(...)` — see §6.

Clustering, neighbours, and UMAP are applied **uniformly afterwards** by the CLI
(`scbench/pipeline.py`), *not* inside each method, so methods only differ in how
they produce `X_emb`.

### Required built-in methods
| name | ecosystem | backend | notes |
|------|-----------|---------|-------|
| `unintegrated` | python | scanpy | baseline: `X_emb = X_pca`, no correction |
| `harmony` | python | harmonypy / `sc.external.pp.harmony_integrate` | |
| `bbknn` | python | bbknn | **graph_only** |
| `scvi` | python | scvi-tools | latent space → `X_emb` |
| `seurat_cca` | r | Seurat | CCA anchors; embedding = integrated PCA |
| `seurat_rpca` | r | Seurat | RPCA anchors (faster, scalable) |
| `seurat_sct` | r | Seurat + SCTransform | SCT normalization + integration |

## 5. Metric contract (`scbench/registry.py`)

A metric is registered with `@register_metric`:

```python
@register_metric("ari", group=BIO_CONSERVATION, needs_embedding=False)
def ari(adata, *, batch_key, label_key, emb_key, cluster_key):
    return float(...)   # higher == better, in roughly [0, 1]
```

Rules:
- **Signature**: `(adata, *, batch_key, label_key, emb_key, cluster_key) -> float`.
- **Orientation-normalized so higher is always better.** Examples: kBET is
  reported as `1 - rejection_rate`; cLISI is reported as `1 - normalized_cLISI`
  so that good label-separation scores high alongside iLISI.
- Return `NaN` when not computable for a given method (e.g. embedding metrics on
  graph-only results); `NaN` rows are dropped from aggregation.
- Prefer `scib` implementations; only hand-implement what scib lacks, and say so
  in the docstring.

### Required built-in metrics
| name | group | source | orientation note |
|------|-------|--------|------------------|
| `ari` | bio | sklearn/scib (clusters vs labels) | higher better |
| `nmi` | bio | sklearn/scib | higher better |
| `silhouette` | bio | scib `silhouette` (ASW on labels) | rescaled to [0,1] |
| `clisi` | bio | scib `clisi_graph` | reported as `1 - cLISI` |
| `ilisi` | batch | scib `ilisi_graph` | reported as `(iLISI-1)/(B-1)` |
| `kbet` | batch | scib `kBET` (impl. fallback if missing) | `1 - rejection` |
| `graph_connectivity` | batch | scib `graph_connectivity` | higher better |

## 6. Python ↔ R bridge (`scbench/rbridge.py` + `workflow/scripts/*.R`)

The bridge is **subprocess-based and file-mediated** for hermeticity (no
in-process rpy2 needed for the pipeline path; rpy2/anndata2ri is an optional
extra used only for the interactive cookbook examples):

1. Python writes the integration input as `.h5ad` with **raw counts in `.X`** (so
   Seurat normalizes from counts) and the method params as a small JSON sidecar.
2. Python calls `Rscript workflow/scripts/<method>.R --input in.h5ad
   --output out.h5ad --params params.json --batch-key ... --label-key ...`, with
   `Rscript` run in an environment *activated for R's own conda env* (clean
   `PATH`/`CONDA_PREFIX`/`RETICULATE_PYTHON`) to avoid cross-env DLL/ABI crashes.
3. The R script reads `.h5ad` → Seurat object via **`sceasy::convertFormat`**
   (which uses `anndata`/`reticulate` under the hood), rebuilds a clean object,
   runs the Seurat integration + `RunPCA`, and writes **only `embedding.csv`**
   (cells × dims) — the Seurat→AnnData direction is avoided (it is broken on
   SeuratObject 5 and unnecessary).
4. Python attaches `embedding.csv` to the **original** AnnData's `obsm["X_emb"]`
   (subsetting to the cells R returned); clustering is left to the Python side
   for uniformity.

`scbench/rbridge.py` owns: locating `Rscript`, building the argv, running the
subprocess with a captured log, raising a clear error on non-zero exit, and
round-tripping params as JSON. The conversion details and gotchas
(`X` vs `counts`, gene/cell name sanitization, factor levels) are documented in
`docs/bridging.md`.

## 7. Tidy results schema (`results.csv`)

One row per (dataset, method, metric). Columns (see `RESULTS_COLUMNS`):

```
dataset, method, ecosystem, metric, value, metric_group, runtime_s, peak_mem_mb, status
```

`value` is already orientation-normalized (higher better). The overall score
used for ranking is `0.6 * mean(bio_conservation) + 0.4 * mean(batch_correction)`
(scIB convention; weights in `constants.py`).

## 8. CLI (`scbench/cli.py`)

`scbench` is an `argparse` console entrypoint with subcommands matching §2:
`download`, `preprocess`, `run-method`, `run-metrics`, `aggregate`, `report`,
plus `list` (show registered methods/metrics) and `run` (run the whole config
end-to-end in-process, used by the smoke test and the "single command" path).
`cli.main()` calls `registry.load_plugins()` first so the registries are
populated. Each subcommand is a thin wrapper over a function in
`scbench/pipeline.py`.

## 9. Nextflow (`workflow/main.nf`)

Channels are built from the config (parsed by a tiny `scbench config-json`
helper or by Nextflow reading the YAML). Processes: `DOWNLOAD`, `PREPROCESS`,
`INTEGRATE` (one task per method, `tag "${dataset}:${method}"`), `SCORE`,
`AGGREGATE`, `REPORT`. Each process body is a one-line `scbench <subcommand>`
call. R-method tasks use the R conda env / R Docker layer; Python tasks use the
Python env. `nextflow.config` defines `conda` and `docker` profiles plus a
`test` profile pointing at `configs/smoke.yaml`.

## 10. File ownership map

```
scbench/
  __init__.py        public API (done)
  constants.py       standardized keys + schema (done)
  registry.py        method/metric/dataset registries (done)
  config.py          YAML schema + loader (done)
  logging_utils.py   logging + resource measurement (done)
  io.py              download (md5), read/write h5ad, params JSON sidecars
  preprocess.py      normalize/HVG/PCA → preprocessed.h5ad
  pipeline.py        orchestration glue used by CLI (cluster/umap/score/aggregate)
  cli.py             argparse entrypoint (scbench ...)
  rbridge.py         subprocess R bridge (h5ad<->rds via sceasy)
  metrics.py         all @register_metric implementations (scib-backed)
  plotting.py        bar/box plots + UMAP embedding grid
  report.py          jinja2 HTML report assembly
  methods/
    __init__.py
    python_methods.py  unintegrated, harmony, bbknn, scvi
    r_methods.py       seurat_cca, seurat_rpca, seurat_sct (register R wrappers)
  templates/
    report.html.j2     report template
    report.css         report styles
workflow/
  main.nf, nextflow.config
  scripts/seurat_cca.R, seurat_rpca.R, seurat_sct.R, _common.R
envs/
  environment-python.yml, environment-r.yml, Dockerfile
configs/
  full.yaml, smoke.yaml, datasets.yaml
scripts/
  make_smoke_data.py   tiny synthetic dataset generator (no network, for CI)
tests/                  pytest suite (light + heavy/rbridge markers)
docs/                   architecture (this), metrics, bridging, cookbook/
```

## 11. Conventions

- SPDX header on every source file: `# SPDX-License-Identifier: GPL-3.0-or-later`
  (`# ...` for Python/R/YAML, `// ...` for Nextflow).
- Lazy-import heavy deps inside functions.
- Determinism: thread `seed` everywhere (numpy, scanpy, scvi, R `set.seed`).
- Never hard-code dataset paths; derive from config + `data_dir`/`output_dir`.
- Tests for pure utilities must run without scanpy/scib (use markers for heavy).
