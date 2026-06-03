<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# The Python ↔ R bridge

scBench drives the R (Seurat) methods from Python without embedding R in-process.
This document explains the design, the exact protocol, and the conversion
pitfalls — so you can debug a failing Seurat run or add another R method.

## Why subprocess + files (not in-process rpy2)?

- **Dependency isolation.** The Python (Scanpy/scvi) and R (Seurat) stacks have
  conflicting transitive dependencies. Each lives in its own conda env; the
  bridge is the only contact point.
- **Crash isolation.** A segfault deep in a C++ Seurat/Matrix routine kills a
  subprocess, not your orchestrator. The Python side turns a non-zero exit into a
  clear error (and keeps the temp dir for debugging).
- **Reproducibility & provenance.** The handoff is just files on disk, so a run
  is inspectable and cacheable.

The in-process path (rpy2 / `anndata2ri` / `sceasy`) is still useful
*interactively* — the cookbook's [export recipe](cookbook/05-export-to-scanpy-and-seurat.md)
uses it — but the pipeline path is the subprocess one.

## The protocol

Implemented in `scbench/rbridge.py` (Python) and `workflow/scripts/*.R` (R).

```
Python (scbench/rbridge.py)              R (workflow/scripts/<method>.R)
──────────────────────────────          ──────────────────────────────────────
write  <tmp>/input.h5ad        ───────▶  read input.h5ad  (sceasy: anndata→Seurat)
       (.X = RAW counts)                  rebuild a clean Seurat object
write  <tmp>/params.json       ───────▶  read params.json (jsonlite)
                                          set.seed; SplitObject by batch
                                          run integration (CCA / RPCA / SCT)
                                          RunPCA on the integrated assay
       embedding.csv           ◀───────  write embedding.csv (Embeddings(obj,"pca"))
take the ORIGINAL input AnnData,
attach embedding.csv → obsm["X_emb"]
(subset to the cells R returned)
```

Concretely, the Python side calls:

```
Rscript workflow/scripts/<method>.R \
    --input  <tmp>/input.h5ad \
    --output <tmp>/output.h5ad \    # only its dirname is used (for embedding.csv)
    --params <tmp>/params.json \
    --batch-key <key> --label-key <key> --seed <int>
```

`params.json` is `{"params": {...}, "batch_key": "...", "label_key": "...", "seed": N}`.

### The `embedding.csv` handshake — and why it's the *only* thing R returns

R writes just the integrated cell embedding as `embedding.csv` (cells × dims,
indexed by barcode). Python then takes the **original input AnnData** (which
already has the counts, obs, and baseline PCA) and attaches the embedding into
`obsm["X_emb"]`, subsetting to whatever cells R returned.

We deliberately do **not** round-trip the expression matrix back through
sceasy's Seurat→AnnData path. Two reasons:

1. **We don't need it** — the Python side already holds the full matrix; only the
   integrated embedding is new.
2. **It's fragile** — sceasy's `seurat → anndata` direction calls the
   `GetAssayData(slot=)` API that is **defunct in SeuratObject 5**, and sceasy's
   placement/naming of a `DimReduc` inside a round-tripped `.h5ad` varies by
   version anyway. An explicit CSV is a version-stable contract for the one array
   we need, and realigning by barcode survives any cell reordering during
   integration.

### Running R cleanly (the cross-environment trap)

R and Python live in **separate conda envs**. When the bridge launches the R
env's `Rscript` while the *Python* env is still active, R (on Windows
especially) loads the Python env's DLLs (hdf5, libpng, `pythonXX`, …) found
first on `PATH` — an ABI mismatch that **segfaults R before it prints anything**.
`scbench/rbridge.py` therefore runs `Rscript` with an environment "activated"
for R's own env: it prepends the R env's directories to `PATH`, strips the
launching env's directories, sets `CONDA_PREFIX` to the R env, and pins
`RETICULATE_PYTHON` to the R env's own Python (which has `anndata`). Without the
`RETICULATE_PYTHON` pin, reticulate's auto-discovery can also latch onto an
unrelated interpreter — e.g. it detects the repo's `pyproject.toml` and tries a
Poetry venv that lacks `anndata`.

## Conversion gotchas (read before adding an R method)

`sceasy::convertFormat(path, from="anndata", to="seurat")` uses `reticulate` +
the Python `anndata` package under the hood. Watch for:

- **counts vs data.** AnnData `.X` (log-normalized in our pipeline) maps to the
  Seurat `data` slot; `layers["counts"]` maps to `counts`. Our R scripts
  re-run `NormalizeData`/`SCTransform` explicitly rather than trusting which slot
  is populated, so behaviour is deterministic regardless of conversion quirks.
- **Name sanitization.** Seurat may rewrite cell/feature names (e.g. underscores
  → dashes, enforcing uniqueness). Because we realign the embedding by the
  **Seurat** cell names written into `embedding.csv` and reindex on the Python
  side to the original `obs_names`, this is handled — but if you add a method,
  key any per-cell output on the same names.
- **Factors vs characters.** Cell-type / batch columns arrive in `meta.data`;
  treat them as characters when splitting.
- **Gene name uniqueness & sparsity.** Large dense conversions are memory-hungry;
  Seurat keeps sparse matrices — avoid needless `as.matrix`.

## Worked snippet (the direction the bridge uses)

```r
library(sceasy); library(Seurat)

# AnnData (.h5ad) -> Seurat. We rebuild a clean object from the counts matrix to
# dodge feature-name-sanitization validity errors (SeuratObject 5).
obj <- sceasy::convertFormat("input.h5ad", from = "anndata", to = "seurat")
obj <- CreateSeuratObject(counts = SeuratObject::LayerData(obj, layer = "counts"),
                          meta.data = obj@meta.data)

# ... integrate, then RunPCA so Embeddings(obj, "pca") exists ...

# Hand the integrated embedding back to Python (Seurat -> AnnData is NOT used).
write.csv(Embeddings(obj, "pca"), "embedding.csv", row.names = TRUE)
```

> For the *interactive* Seurat→AnnData direction (e.g. the
> [export cookbook](cookbook/05-export-to-scanpy-and-seurat.md)) prefer the R
> `anndata` package or a sceasy version compatible with your SeuratObject, since
> sceasy's export path uses the defunct `slot=` API on SeuratObject 5.

## Configuring the bridge

| Variable | Purpose |
|----------|---------|
| `SCBENCH_RSCRIPT` | Path to the `Rscript` of the R env (else first on PATH). |
| `SCBENCH_R_SCRIPTS_DIR` | Override the location of `workflow/scripts/`. |

On failure the bridge raises `RuntimeError` with the last ~50 lines of the R log
and **keeps the temp working dir** (path printed) so you can rerun the `Rscript`
command by hand.
