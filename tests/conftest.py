# SPDX-License-Identifier: GPL-3.0-or-later
"""Shared pytest fixtures.

The light suite (everything not marked ``heavy``/``rbridge``) must run with only
numpy, pandas, anndata, pyyaml and scikit-learn installed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

# Make the repo root importable so `import scbench` (from source) and
# `import scripts.make_smoke_data` work regardless of pytest's import mode.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from scbench import constants as C


def build_adata(n_per_type: int = 30, n_types: int = 4, n_genes: int = 50,
                n_batches: int = 2, perfect_clusters: bool = True, seed: int = 0):
    """Build a tiny in-memory AnnData with well-separated cell types.

    Populates the standardized slots so it can be fed to metrics directly:
    ``obsm['X_pca']``, ``obsm['X_emb']``, ``obs['batch']``, ``obs['cell_type']``,
    ``obs['scbench_clusters']``, and ``uns['scbench_dataset']``.
    """
    import anndata as ad
    import pandas as pd

    rng = np.random.default_rng(seed)
    n = n_per_type * n_types
    cell_type = np.repeat(np.arange(n_types), n_per_type)
    batch = rng.integers(0, n_batches, size=n)

    # Well-separated embedding: each type centered far apart.
    dim = 10
    centers = rng.normal(0, 10, size=(n_types, dim))
    emb = centers[cell_type] + rng.normal(0, 0.5, size=(n, dim))

    X = np.abs(rng.poisson(1.0, size=(n, n_genes))).astype(np.float32)
    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical([f"type_{t}" for t in cell_type]),
            "batch": pd.Categorical([f"batch_{b}" for b in batch]),
        },
        index=[f"c{i}" for i in range(n)],
    )
    adata = ad.AnnData(X=X, obs=obs)
    adata.obsm[C.PCA_KEY] = emb.copy()
    adata.obsm[C.EMB_KEY] = emb.copy()
    if perfect_clusters:
        clusters = cell_type.astype(str)
    else:
        clusters = rng.integers(0, n_types, size=n).astype(str)
    adata.obs[C.CLUSTER_KEY] = pd.Categorical(clusters)
    adata.uns["scbench_dataset"] = {"name": "test", "batch_key": "batch", "label_key": "cell_type"}
    return adata


@pytest.fixture
def make_adata():
    """Factory fixture: call with the same kwargs as :func:`build_adata`."""
    return build_adata


@pytest.fixture
def adata():
    return build_adata()


@pytest.fixture
def adata_random():
    return build_adata(perfect_clusters=False)


@pytest.fixture
def smoke_config_dict(tmp_path):
    """A minimal valid config dict (1 dataset, 1 method, 2 metrics)."""
    return {
        "output_dir": str(tmp_path / "out"),
        "data_dir": str(tmp_path / "data"),
        "seed": 0,
        "datasets": [
            {"name": "test", "filename": "test.h5ad", "url": "", "md5": "",
             "batch_key": "batch", "label_key": "cell_type"}
        ],
        "methods": ["unintegrated"],
        "metrics": ["ari", "nmi"],
        "preprocessing": {"n_top_genes": 30, "n_pcs": 10},
        "clustering": {"resolution": 1.0},
    }
