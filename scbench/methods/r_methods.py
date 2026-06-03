# SPDX-License-Identifier: GPL-3.0-or-later
"""R (Seurat-stack) integration methods.

Each is a thin Python wrapper that dispatches to the corresponding R script via
:func:`scbench.rbridge.run_r_method`. The heavy lifting (CCA/RPCA anchors,
SCTransform, IntegrateData) happens in ``workflow/scripts/<method>.R``. These
register with ``ecosystem="r"`` and return an AnnData carrying the integrated
embedding in ``obsm['X_emb']`` (the R side writes it via the embedding.csv
handshake), so the rest of the pipeline treats them identically to Python methods.
"""
from __future__ import annotations

from ..registry import register_method


@register_method("seurat_cca", ecosystem="r",
                 description="Seurat CCA anchor-based integration")
def run_seurat_cca(adata, *, batch_key, label_key, params, seed):
    from .. import rbridge

    return rbridge.run_r_method(
        "seurat_cca", adata, batch_key=batch_key, label_key=label_key, params=params, seed=seed
    )


@register_method("seurat_rpca", ecosystem="r",
                 description="Seurat RPCA anchor-based integration (faster/scalable)")
def run_seurat_rpca(adata, *, batch_key, label_key, params, seed):
    from .. import rbridge

    return rbridge.run_r_method(
        "seurat_rpca", adata, batch_key=batch_key, label_key=label_key, params=params, seed=seed
    )


@register_method("seurat_sct", ecosystem="r",
                 description="Seurat SCTransform + anchor-based integration")
def run_seurat_sct(adata, *, batch_key, label_key, params, seed):
    from .. import rbridge

    return rbridge.run_r_method(
        "seurat_sct", adata, batch_key=batch_key, label_key=label_key, params=params, seed=seed
    )
