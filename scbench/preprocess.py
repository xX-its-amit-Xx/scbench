# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared preprocessing: every method starts from the *same* normalized,
HVG-selected, PCA'd representation so that differences in the benchmark reflect
the integration method, not preprocessing noise.

scanpy is imported lazily so importing this module is cheap.
"""
from __future__ import annotations

from . import constants as C
from .config import PreprocessingConfig
from .logging_utils import get_logger

log = get_logger(__name__)


def run_preprocessing(adata, pp: PreprocessingConfig, *, seed: int = C.DEFAULT_SEED):
    """Normalize → log1p → HVG → (optional scale) → PCA on a copy of ``adata``.

    Stores the baseline PCA in ``obsm['X_pca']`` (``PCA_KEY``). The raw counts are
    preserved in ``adata.layers['counts']`` because scVI and SCTransform need
    them. Returns a new AnnData (does not mutate the input).
    """
    import numpy as np
    import scanpy as sc

    sc.settings.verbosity = 1
    np.random.seed(seed)

    adata = adata.copy()

    # Preserve raw counts for count-based methods (scVI, SCTransform).
    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    if pp.normalize:
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)

    # Keep the full log-normalized matrix around for methods/metrics that want it.
    adata.raw = adata

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=pp.n_top_genes,
        flavor="seurat",
        batch_key=_batch_key_if_present(adata),
    )
    adata = adata[:, adata.var["highly_variable"]].copy()

    if pp.scale:
        sc.pp.scale(adata, max_value=10)

    sc.tl.pca(adata, n_comps=pp.n_pcs, svd_solver="arpack", random_state=seed)
    # Standardize the slot name regardless of scanpy version.
    if "X_pca" in adata.obsm and C.PCA_KEY != "X_pca":
        adata.obsm[C.PCA_KEY] = adata.obsm["X_pca"]

    log.info(
        "Preprocessed: %d cells x %d HVGs, %d PCs",
        adata.n_obs,
        adata.n_vars,
        pp.n_pcs,
    )
    return adata


def _batch_key_if_present(adata):
    # HVG selection is more robust when done per-batch if a batch column exists.
    for key in ("batch", "tech", "Batch"):
        if key in adata.obs:
            return key
    return None


def compute_clustering_and_umap(
    adata,
    *,
    n_neighbors: int = C.DEFAULT_N_NEIGHBORS,
    resolution: float = C.DEFAULT_RESOLUTION,
    algorithm: str = "leiden",
    seed: int = C.DEFAULT_SEED,
    graph_only: bool = False,
):
    """Uniform post-integration step applied to *every* method.

    Builds neighbours on ``obsm['X_emb']`` (unless the method already produced a
    corrected graph, i.e. ``graph_only``), then clusters (Leiden/Louvain) and
    computes a 2-D UMAP. Mutates ``adata`` in place.
    """
    import scanpy as sc

    if not graph_only:
        sc.pp.neighbors(adata, use_rep=C.EMB_KEY, n_neighbors=n_neighbors, random_state=seed)
    # else: the method (e.g. BBKNN) already populated adata.obsp neighbours.

    if algorithm == "louvain":
        sc.tl.louvain(adata, resolution=resolution, key_added=C.CLUSTER_KEY, random_state=seed)
    else:
        try:
            sc.tl.leiden(
                adata,
                resolution=resolution,
                key_added=C.CLUSTER_KEY,
                random_state=seed,
                flavor="igraph",
                n_iterations=2,
                directed=False,
            )
        except TypeError:
            # Older scanpy without the igraph flavor kwarg.
            sc.tl.leiden(adata, resolution=resolution, key_added=C.CLUSTER_KEY, random_state=seed)

    sc.tl.umap(adata, random_state=seed)
    return adata
