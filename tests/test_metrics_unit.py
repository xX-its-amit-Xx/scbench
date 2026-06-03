# SPDX-License-Identifier: GPL-3.0-or-later
"""Unit tests for the orientation/correctness of the lightweight metrics.

ari/nmi/silhouette and the in-house LISI/kBET fallbacks need only
numpy/scikit-learn/scipy, so they run in the light suite. scib-backed paths are
exercised by the heavy smoke test.
"""
import math

from scbench import metrics


def test_ari_nmi_perfect_match(make_adata):
    ad = make_adata(perfect_clusters=True)
    assert metrics.compute_one(ad, "ari", batch_key="batch", label_key="cell_type") > 0.99
    assert metrics.compute_one(ad, "nmi", batch_key="batch", label_key="cell_type") > 0.99


def test_ari_lower_when_random(make_adata):
    perfect = make_adata(perfect_clusters=True)
    rand = make_adata(perfect_clusters=False, seed=1)
    a_perfect = metrics.compute_one(perfect, "ari", batch_key="batch", label_key="cell_type")
    a_rand = metrics.compute_one(rand, "ari", batch_key="batch", label_key="cell_type")
    assert a_perfect > a_rand


def test_silhouette_high_for_separated_types(make_adata):
    ad = make_adata()
    s = metrics.compute_one(ad, "silhouette", batch_key="batch", label_key="cell_type")
    assert 0.0 <= s <= 1.0
    assert s > 0.7  # well-separated centers


def test_inhouse_lisi_orientation(make_adata):
    ad = make_adata(n_batches=2)
    il = metrics.compute_one(ad, "ilisi", batch_key="batch", label_key="cell_type")
    cl = metrics.compute_one(ad, "clisi", batch_key="batch", label_key="cell_type")
    assert not math.isnan(il)
    assert 0.0 <= cl <= 1.0
    assert cl > 0.7  # label-consistent neighbourhoods


def test_kbet_and_connectivity_run(make_adata):
    ad = make_adata()
    kb = metrics.compute_one(ad, "kbet", batch_key="batch", label_key="cell_type")
    gc = metrics.compute_one(ad, "graph_connectivity", batch_key="batch", label_key="cell_type")
    assert 0.0 <= kb <= 1.0
    assert 0.0 <= gc <= 1.0


def test_graph_only_skips_embedding_metric(make_adata):
    from scbench.constants import PROVENANCE_KEY, GRAPH_ONLY_FLAG

    ad = make_adata()
    ad.uns[PROVENANCE_KEY] = {GRAPH_ONLY_FLAG: True}
    val = metrics.compute_one(ad, "silhouette", batch_key="batch", label_key="cell_type")
    assert math.isnan(val)
