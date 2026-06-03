# SPDX-License-Identifier: GPL-3.0-or-later
"""Python (Scanpy-stack) integration methods.

Each method follows the contract in ``docs/architecture.md`` section 4::

    def run(adata, *, batch_key, label_key, params, seed) -> AnnData

It operates on a copy, populates ``adata.obsm[EMB_KEY]`` with the integrated
embedding (or, for graph-only methods, leaves a corrected neighbour graph and
flags it), and returns the AnnData. Heavy backends are imported lazily so that
importing this module never forces scvi-tools / harmonypy / bbknn to be present.
The uniform neighbours / clustering / UMAP step is applied afterwards by the
pipeline -- methods only differ in how they produce ``EMB_KEY``.
"""
from __future__ import annotations

from .. import constants as C
from ..logging_utils import get_logger
from ..registry import register_method

log = get_logger(__name__)


def _missing(pkg: str, extra: str) -> ImportError:
    return ImportError(
        f"'{pkg}' is required for this method but is not installed. "
        f"Install the scientific stack, e.g. `pip install scbench[{extra}]` "
        f"or use the provided conda env (envs/environment-python.yml)."
    )


@register_method("unintegrated", ecosystem="python",
                 description="No batch correction baseline (raw PCA)")
def run_unintegrated(adata, *, batch_key, label_key, params, seed):
    """Control: the integrated embedding is just the uncorrected baseline PCA."""
    adata = adata.copy()
    if C.PCA_KEY not in adata.obsm:
        raise RuntimeError(f"Expected baseline {C.PCA_KEY!r} in obsm; was preprocessing run?")
    adata.obsm[C.EMB_KEY] = adata.obsm[C.PCA_KEY].copy()
    return adata


@register_method("harmony", ecosystem="python",
                 description="Harmony integration on the baseline PCA")
def run_harmony(adata, *, batch_key, label_key, params, seed):
    """Harmony (Korsunsky et al. 2019): iteratively corrects the PCA embedding.

    Calls harmonypy directly (we do NOT use scanpy's ``harmony_integrate``
    wrapper, which applies a transpose that is wrong for harmonypy>=0.2 where
    ``Z_corr`` is already (cells, dims)). The orientation is guarded so this
    works regardless of the harmonypy version. Honoured params: ``theta``,
    ``max_iter_harmony``.
    """
    import numpy as np

    np.random.seed(seed)
    adata = adata.copy()
    params = params or {}

    try:
        import harmonypy
    except ImportError as exc:
        raise _missing("harmonypy", "integration") from exc

    ho = harmonypy.run_harmony(
        adata.obsm[C.PCA_KEY],
        adata.obs,
        [batch_key],
        theta=params.get("theta"),
        max_iter_harmony=params.get("max_iter_harmony", 10),
    )
    Z = np.asarray(ho.Z_corr)
    # Orient to (n_obs, n_dims) regardless of harmonypy version.
    if Z.shape[0] != adata.n_obs and Z.shape[1] == adata.n_obs:
        Z = Z.T
    adata.obsm[C.EMB_KEY] = np.ascontiguousarray(Z)
    return adata


@register_method("bbknn", ecosystem="python", graph_only=True,
                 description="BBKNN batch-balanced kNN graph correction")
def run_bbknn(adata, *, batch_key, label_key, params, seed):
    """BBKNN (Polanski et al. 2020): builds a batch-balanced neighbour graph.

    BBKNN corrects the *graph*, not the embedding, so we flag it graph-only and
    copy the baseline PCA into EMB_KEY purely so a UMAP can still be drawn. The
    pipeline detects the graph-only flag and does not recompute neighbours.
    Honoured params: ``neighbors_within_batch``, ``n_pcs``.
    """
    adata = adata.copy()
    params = params or {}
    try:
        import bbknn
    except ImportError as exc:
        raise _missing("bbknn", "integration") from exc

    bbknn.bbknn(
        adata,
        batch_key=batch_key,
        use_rep=C.PCA_KEY,
        neighbors_within_batch=params.get("neighbors_within_batch", 3),
        n_pcs=params.get("n_pcs", adata.obsm[C.PCA_KEY].shape[1]),
    )
    adata.obsm[C.EMB_KEY] = adata.obsm[C.PCA_KEY].copy()
    prov = adata.uns.get(C.PROVENANCE_KEY, {})
    prov[C.GRAPH_ONLY_FLAG] = True
    adata.uns[C.PROVENANCE_KEY] = prov
    return adata


@register_method("scvi", ecosystem="python",
                 description="scVI deep generative integration (latent space)")
def run_scvi(adata, *, batch_key, label_key, params, seed):
    """scVI (Lopez et al. 2018): learns a batch-corrected latent space from raw counts.

    Uses the raw counts preserved in ``layers['counts']``. Honoured params:
    ``n_latent`` (default 30), ``max_epochs`` (default 400; smoke configs pass a
    tiny value), ``n_layers``, ``n_hidden``.
    """
    adata = adata.copy()
    params = params or {}
    try:
        import scvi
    except ImportError as exc:
        raise _missing("scvi-tools", "integration") from exc

    scvi.settings.seed = seed
    if "counts" not in adata.layers:
        raise RuntimeError("scVI needs raw counts in adata.layers['counts'] (set by preprocessing).")

    scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=batch_key)
    model = scvi.model.SCVI(
        adata,
        n_latent=params.get("n_latent", 30),
        n_layers=params.get("n_layers", 2),
        n_hidden=params.get("n_hidden", 128),
    )
    model.train(
        max_epochs=params.get("max_epochs", 400),
        early_stopping=params.get("early_stopping", True),
    )
    adata.obsm[C.EMB_KEY] = model.get_latent_representation()
    return adata
