# SPDX-License-Identifier: GPL-3.0-or-later
"""Benchmark metrics: batch-mixing and bio-conservation scores.

Every metric is registered via :func:`scbench.registry.register_metric` and obeys
the contract in ``docs/architecture.md`` section 5:

    def metric(adata, *, batch_key, label_key, emb_key, cluster_key) -> float

and is **orientation-normalized so that higher is always better**.

Where possible we delegate to ``scib`` (the community-standard implementation).
Because ``scib`` is a heavy optional dependency, every scib-backed metric has a
transparent in-house fallback so the harness still produces meaningful numbers in
a minimal environment. Each fallback is clearly documented and only runs when
scib is unavailable or errors.
"""
from __future__ import annotations

import math
from typing import Optional

import numpy as np

from . import constants as C
from .logging_utils import get_logger
from .registry import (
    BATCH_CORRECTION,
    BIO_CONSERVATION,
    get_metric,
    register_metric,
)

log = get_logger(__name__)


# ===========================================================================
# Dispatcher (called by pipeline.stage_score)
# ===========================================================================

def compute_one(adata, metric_name, *, batch_key, label_key) -> float:
    """Compute a single registered metric on an integrated AnnData.

    Handles the graph-only guard: coordinate-embedding metrics (silhouette) are
    not meaningful for methods that only correct the neighbour graph (BBKNN),
    so they return NaN for those. Graph-based metrics (LISI, kBET, connectivity)
    are valid for graph-only methods because they use the corrected graph.
    """
    metric = get_metric(metric_name)
    graph_only = bool(adata.uns.get(C.PROVENANCE_KEY, {}).get(C.GRAPH_ONLY_FLAG, False))
    if metric.needs_embedding and graph_only:
        log.info("Metric %s skipped (graph-only method): NaN", metric_name)
        return float("nan")
    value = metric.fn(
        adata,
        batch_key=batch_key,
        label_key=label_key,
        emb_key=C.EMB_KEY,
        cluster_key=C.CLUSTER_KEY,
    )
    return float(value)


# ===========================================================================
# Shared helpers
# ===========================================================================

def _ensure_neighbors(adata, emb_key: str, n_neighbors: int = 15) -> None:
    """Ensure a kNN graph exists; build one on ``emb_key`` if absent.

    For graph-only methods (BBKNN) a corrected graph is already present and is
    reused; for embedding methods we build neighbours on the integrated embedding.
    """
    if "neighbors" in adata.uns:
        return
    import scanpy as sc

    sc.pp.neighbors(adata, use_rep=emb_key, n_neighbors=n_neighbors)


def _labels(adata, key: str) -> np.ndarray:
    return np.asarray(adata.obs[key].values)


def _knn_indices(emb: np.ndarray, k: int) -> np.ndarray:
    """Return indices of the ``k`` nearest neighbours (excluding self) per row."""
    from sklearn.neighbors import NearestNeighbors

    nn = NearestNeighbors(n_neighbors=min(k + 1, emb.shape[0])).fit(emb)
    idx = nn.kneighbors(emb, return_distance=False)
    return idx[:, 1:]  # drop self


def _neighbor_lists(adata, emb_key: str, k: int):
    """Per-cell neighbour index arrays, preferring the EXISTING kNN graph.

    For graph-only methods (BBKNN) the corrected graph lives in
    ``adata.obsp['distances']`` and we must use it (the embedding coordinates are
    the *uncorrected* PCA). For embedding methods the pipeline already built the
    graph on the integrated embedding, so reusing it keeps the in-house metrics
    consistent with the scib (graph-based) implementations. Falls back to a fresh
    kNN on ``emb_key`` only if no graph is present.
    """
    obsp = getattr(adata, "obsp", {})
    graph = None
    for key in ("distances", "connectivities"):
        if key in obsp:
            graph = obsp[key]
            break
    if graph is not None:
        from scipy.sparse import csr_matrix

        g = csr_matrix(graph)
        return [g.indices[g.indptr[i]:g.indptr[i + 1]] for i in range(g.shape[0])]
    knn = _knn_indices(np.asarray(adata.obsm[emb_key]), k)
    return [knn[i] for i in range(knn.shape[0])]


def _simpson_lisi(neighbor_lists, labels: np.ndarray) -> np.ndarray:
    """In-house LISI approximation (inverse Simpson index over neighbour labels).

    For each cell, compute the inverse Simpson index of its neighbours' label
    distribution -- the *effective number of distinct labels* locally. This is a
    simplified, unweighted version of the Korsunsky et al. LISI (the original uses
    Gaussian-kernel weights from a perplexity search). Used ONLY as a fallback
    when scib is unavailable; neighbours come from the (possibly batch-corrected)
    kNN graph via :func:`_neighbor_lists`.
    """
    cats = {c: i for i, c in enumerate(np.unique(labels))}
    codes = np.array([cats[x] for x in labels])
    n_cat = len(cats)
    out = np.empty(len(neighbor_lists), dtype=float)
    for i, nb in enumerate(neighbor_lists):
        if len(nb) == 0:
            out[i] = 1.0
            continue
        counts = np.bincount(codes[nb], minlength=n_cat).astype(float)
        p = counts / counts.sum()
        simpson = float(np.sum(p * p))
        out[i] = 1.0 / simpson if simpson > 0 else 1.0
    return out


# ===========================================================================
# Bio-conservation metrics
# ===========================================================================

@register_metric("ari", group=BIO_CONSERVATION, needs_embedding=False,
                  description="Adjusted Rand Index between clusters and cell-type labels")
def ari(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """ARI of the integrated clustering vs ground-truth labels (sklearn). Higher better."""
    from sklearn.metrics import adjusted_rand_score

    return float(adjusted_rand_score(_labels(adata, label_key), _labels(adata, cluster_key)))


@register_metric("nmi", group=BIO_CONSERVATION, needs_embedding=False,
                  description="Normalized Mutual Information between clusters and labels")
def nmi(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """NMI of the integrated clustering vs ground-truth labels (sklearn). Higher better."""
    from sklearn.metrics import normalized_mutual_info_score

    return float(normalized_mutual_info_score(_labels(adata, label_key), _labels(adata, cluster_key)))


@register_metric("silhouette", group=BIO_CONSERVATION, needs_embedding=True,
                  description="Average silhouette width on cell-type labels (rescaled to [0,1])")
def silhouette(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """ASW on labels in the integrated embedding. Higher = better separation.

    Prefers scib.metrics.silhouette (already in [0,1]); falls back to
    sklearn silhouette rescaled to [0,1] via (s+1)/2.
    """
    try:
        import scib

        return float(scib.metrics.silhouette(adata, label_key=label_key, embed=emb_key))
    except Exception as exc:  # noqa: BLE001
        log.warning("scib silhouette unavailable (%s); using sklearn fallback", exc)
    from sklearn.metrics import silhouette_score

    emb = np.asarray(adata.obsm[emb_key])
    labels = _labels(adata, label_key)
    if len(np.unique(labels)) < 2:
        return float("nan")
    s = silhouette_score(emb, labels)
    return float((s + 1.0) / 2.0)


@register_metric("clisi", group=BIO_CONSERVATION, needs_embedding=False,
                  description="Cell-type LISI (label consistency of neighbourhoods), higher=better")
def clisi(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """cLISI: do local neighbourhoods stay within one cell type? Higher = better.

    scib's clisi_graph already returns a normalized score in [0,1] where 1 means
    perfectly label-consistent neighbourhoods. Fallback: in-house LISI on the
    cell-type labels, normalized as 1 - (lisi-1)/(L-1) so higher=better.
    """
    try:
        import scib

        _ensure_neighbors(adata, emb_key)
        return float(scib.metrics.clisi_graph(adata, label_key=label_key, type_="embed", use_rep=emb_key))
    except Exception as exc:  # noqa: BLE001
        log.warning("scib clisi unavailable (%s); using in-house LISI fallback", exc)
    labels = _labels(adata, label_key)
    n_lab = len(np.unique(labels))
    if n_lab < 2:
        return float("nan")
    lisi = _simpson_lisi(_neighbor_lists(adata, emb_key, k=30), labels).mean()
    return float(1.0 - (lisi - 1.0) / (n_lab - 1.0))


# ===========================================================================
# Batch-correction metrics
# ===========================================================================

@register_metric("ilisi", group=BATCH_CORRECTION, needs_embedding=False,
                  description="Integration LISI (batch mixing of neighbourhoods), higher=better")
def ilisi(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """iLISI: are local neighbourhoods well mixed across batches? Higher = better.

    scib's ilisi_graph returns a normalized score in [0,1] (1 = perfectly mixed).
    Fallback: in-house LISI on the batch labels, normalized as (lisi-1)/(B-1).
    """
    try:
        import scib

        _ensure_neighbors(adata, emb_key)
        return float(scib.metrics.ilisi_graph(adata, batch_key=batch_key, type_="embed", use_rep=emb_key))
    except Exception as exc:  # noqa: BLE001
        log.warning("scib ilisi unavailable (%s); using in-house LISI fallback", exc)
    batches = _labels(adata, batch_key)
    n_batch = len(np.unique(batches))
    if n_batch < 2:
        return float("nan")
    lisi = _simpson_lisi(_neighbor_lists(adata, emb_key, k=30), batches).mean()
    return float((lisi - 1.0) / (n_batch - 1.0))


@register_metric("kbet", group=BATCH_CORRECTION, needs_embedding=False,
                  description="kBET acceptance rate (local batch composition vs global), higher=better")
def kbet(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """kBET: report 1 - rejection_rate so higher = better mixing.

    Prefers scib.metrics.kBET. Fallback is a TRANSPARENT in-house kBET: for a
    random sample of cells, compare the batch composition among each cell's kNN
    to the global batch composition with a chi-square test; the acceptance rate
    is the fraction of cells whose local composition is *not* significantly
    different from global. This is an approximation of Buttner et al. kBET used
    only when scib is unavailable.
    """
    try:
        import scib

        _ensure_neighbors(adata, emb_key)
        val = scib.metrics.kBET(adata, batch_key=batch_key, label_key=label_key,
                                type_="embed", embed=emb_key)
        return float(val)  # scib returns an acceptance-based score (higher better)
    except Exception as exc:  # noqa: BLE001
        log.warning("scib kBET unavailable (%s); using in-house chi-square fallback", exc)
    return _kbet_inhouse(adata, batch_key, emb_key)


def _kbet_inhouse(adata, batch_key: str, emb_key: str, k: int = 25,
                  alpha: float = 0.05, sample: int = 1000, seed: int = 0) -> float:
    from scipy.stats import chi2

    batches = _labels(adata, batch_key)
    uniq, glob_counts = np.unique(batches, return_counts=True)
    code = {b: i for i, b in enumerate(uniq)}
    codes = np.array([code[b] for b in batches])
    global_freq = glob_counts / glob_counts.sum()
    nbrs = _neighbor_lists(adata, emb_key, int(k))
    n = len(nbrs)
    rng = np.random.default_rng(seed)
    idx_sample = rng.choice(n, size=int(min(sample, n)), replace=False)
    dof = len(uniq) - 1
    rejections = 0
    counted = 0
    for i in idx_sample:
        nb = nbrs[i]
        if len(nb) == 0:
            continue
        obs = np.bincount(codes[nb], minlength=len(uniq)).astype(float)
        ksize = obs.sum()
        expected = global_freq * ksize
        with np.errstate(divide="ignore", invalid="ignore"):
            stat = np.nansum((obs - expected) ** 2 / np.where(expected > 0, expected, np.nan))
        p = 1.0 - chi2.cdf(stat, dof)
        counted += 1
        if p < alpha:
            rejections += 1
    if counted == 0:
        return float("nan")
    return float(1.0 - rejections / counted)


@register_metric("graph_connectivity", group=BATCH_CORRECTION, needs_embedding=False,
                 description="Are cells of the same type connected across batches? Higher=better")
def graph_connectivity(adata, *, batch_key, label_key, emb_key, cluster_key) -> float:
    """Graph connectivity: for each label, fraction of its cells in the largest
    connected component of its kNN subgraph, averaged over labels. Higher better.

    Prefers scib.metrics.graph_connectivity; in-house fallback uses scipy's
    connected components on the kNN graph restricted to each label.
    """
    try:
        import scib

        _ensure_neighbors(adata, emb_key)
        return float(scib.metrics.graph_connectivity(adata, label_key=label_key))
    except Exception as exc:  # noqa: BLE001
        log.warning("scib graph_connectivity unavailable (%s); using in-house fallback", exc)
    return _graph_connectivity_inhouse(adata, label_key, emb_key)


def _graph_connectivity_inhouse(adata, label_key: str, emb_key: str, k: int = 15) -> float:
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    labels = _labels(adata, label_key)
    nbrs = _neighbor_lists(adata, emb_key, int(k))
    scores = []
    for lab in np.unique(labels):
        mask = np.where(labels == lab)[0]
        if len(mask) < 2:
            continue
        remap = {orig: j for j, orig in enumerate(mask)}
        rows, cols = [], []
        mask_set = set(mask.tolist())
        for orig in mask:
            for nb in nbrs[orig]:
                if nb in mask_set:
                    rows.append(remap[orig])
                    cols.append(remap[nb])
        if not rows:
            scores.append(1.0 / len(mask))
            continue
        m = len(mask)
        graph = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(m, m))
        graph = graph + graph.T
        _, comp = connected_components(graph, directed=False)
        _, counts = np.unique(comp, return_counts=True)
        scores.append(counts.max() / m)
    return float(np.mean(scores)) if scores else float("nan")
