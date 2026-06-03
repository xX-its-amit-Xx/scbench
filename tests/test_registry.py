# SPDX-License-Identifier: GPL-3.0-or-later
import pytest

from scbench import registry
from scbench.registry import (
    BIO_CONSERVATION,
    get_method,
    get_metric,
    load_plugins,
    register_method,
    register_metric,
)


def test_register_and_get_method():
    @register_method("dummy_method_xyz", ecosystem="python", description="d")
    def _run(adata, *, batch_key, label_key, params, seed):
        return adata

    m = get_method("dummy_method_xyz")
    assert m.ecosystem == "python"
    assert m.name == "dummy_method_xyz"
    # cleanup so reruns don't collide
    registry.METHODS.pop("dummy_method_xyz", None)


def test_register_and_get_metric():
    @register_metric("dummy_metric_xyz", group=BIO_CONSERVATION)
    def _m(adata, *, batch_key, label_key, emb_key, cluster_key):
        return 1.0

    assert get_metric("dummy_metric_xyz").group == BIO_CONSERVATION
    registry.METRICS.pop("dummy_metric_xyz", None)


def test_unknown_raises():
    with pytest.raises(KeyError):
        get_method("does_not_exist")
    with pytest.raises(KeyError):
        get_metric("does_not_exist")


def test_load_plugins_registers_builtins():
    load_plugins()
    expected_methods = {"unintegrated", "harmony", "bbknn", "scvi",
                        "seurat_cca", "seurat_rpca", "seurat_sct"}
    assert expected_methods <= set(registry.METHODS)
    expected_metrics = {"ari", "nmi", "silhouette", "clisi", "ilisi",
                        "kbet", "graph_connectivity"}
    assert expected_metrics <= set(registry.METRICS)


def test_method_ecosystems():
    load_plugins()
    assert registry.METHODS["seurat_cca"].ecosystem == "r"
    assert registry.METHODS["harmony"].ecosystem == "python"
    assert registry.METHODS["bbknn"].graph_only is True
