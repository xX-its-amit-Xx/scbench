# SPDX-License-Identifier: GPL-3.0-or-later
"""Canonical, project-wide constants and standardized AnnData keys.

Every method wrapper, metric, and plotting routine reads/writes these exact keys
so that the rest of the pipeline is method-agnostic. This module is the single
source of truth for the "data contract" between pipeline stages.
"""
from __future__ import annotations

# ---------------------------------------------------------------------------
# Standardized AnnData slots (the contract between pipeline stages)
# ---------------------------------------------------------------------------

#: ``adata.obsm`` key holding the integrated, batch-corrected low-dim embedding
#: that downstream neighbours/UMAP/clustering and the embedding-based metrics use.
EMB_KEY = "X_emb"

#: ``adata.obsm`` key holding the *uncorrected* baseline PCA (always computed in
#: preprocessing so every method shares an identical starting point).
PCA_KEY = "X_pca"

#: ``adata.obsm`` key for the 2-D UMAP used in the embedding-grid figure.
UMAP_KEY = "X_umap"

#: ``adata.obs`` column holding the Leiden clustering computed on ``EMB_KEY``.
CLUSTER_KEY = "scbench_clusters"

#: ``adata.uns`` key under which each method stamps run provenance
#: (method name, ecosystem, params, runtime, peak memory, package versions).
PROVENANCE_KEY = "scbench_run"

#: For graph-only methods (e.g. BBKNN) that produce a corrected neighbour graph
#: rather than a new embedding, this flag in ``adata.uns[PROVENANCE_KEY]`` tells
#: the metrics layer to fall back to the graph / PCA for embedding-based scores.
GRAPH_ONLY_FLAG = "graph_only"

# ---------------------------------------------------------------------------
# Tidy results-table schema (results.csv) — produced by `scbench aggregate`
# ---------------------------------------------------------------------------

#: Column order for the long/tidy results table. One row per
#: (dataset, method, metric). This is the contract the plotting & report
#: layers consume, so DO NOT reorder casually.
RESULTS_COLUMNS = [
    "dataset",     # dataset name (from config)
    "method",      # method name (registry key)
    "ecosystem",   # "python" | "r"
    "metric",      # metric name (registry key)
    "value",       # float metric value (already orientation-normalized: higher = better)
    "metric_group",  # "batch_correction" | "bio_conservation"
    "runtime_s",   # wall-clock seconds for the *method* step (NaN for metric-only rows is invalid)
    "peak_mem_mb",  # peak RSS in MB for the method step
    "status",      # "ok" | "failed" | "skipped"
]

#: Metric grouping used for the aggregate "overall score" and report layout.
#: scIB-style: overall = 0.6 * mean(bio) + 0.4 * mean(batch).
BIO_WEIGHT = 0.6
BATCH_WEIGHT = 0.4

# ---------------------------------------------------------------------------
# Defaults (overridable via config)
# ---------------------------------------------------------------------------
DEFAULT_N_TOP_GENES = 2000
DEFAULT_N_PCS = 50
DEFAULT_N_NEIGHBORS = 15
DEFAULT_RESOLUTION = 1.0
DEFAULT_SEED = 0

#: Filenames used consistently across the Nextflow pipeline and the CLI.
PREPROCESSED_H5AD = "preprocessed.h5ad"
INTEGRATED_H5AD = "integrated.h5ad"
METRICS_JSON = "metrics.json"
RESULTS_CSV = "results.csv"
REPORT_HTML = "report.html"
