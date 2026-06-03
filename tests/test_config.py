# SPDX-License-Identifier: GPL-3.0-or-later
from pathlib import Path

import pytest

from scbench.config import from_dict, load_config


def test_from_dict_roundtrip(smoke_config_dict):
    cfg = from_dict(smoke_config_dict)
    assert cfg.dataset_names == ["test"]
    assert cfg.methods == ["unintegrated"]
    assert cfg.metrics == ["ari", "nmi"]
    assert cfg.preprocessing.n_top_genes == 30
    assert cfg.dataset("test").batch_key == "batch"


def test_method_params_default_empty(smoke_config_dict):
    cfg = from_dict(smoke_config_dict)
    assert cfg.method_params("unintegrated") == {}


@pytest.mark.parametrize("missing", ["datasets", "methods", "metrics"])
def test_missing_required_key_raises(smoke_config_dict, missing):
    bad = dict(smoke_config_dict)
    bad.pop(missing)
    with pytest.raises(ValueError):
        from_dict(bad)


def test_empty_datasets_raises(smoke_config_dict):
    bad = dict(smoke_config_dict)
    bad["datasets"] = []
    with pytest.raises(ValueError):
        from_dict(bad)


def test_dataset_missing_keys_raises():
    with pytest.raises(ValueError):
        from_dict({
            "datasets": [{"name": "x"}],  # missing batch_key/label_key
            "methods": ["unintegrated"],
            "metrics": ["ari"],
        })


def test_load_smoke_yaml():
    cfg = load_config(Path("configs/smoke.yaml"))
    assert "smoke" in cfg.dataset_names
    assert "unintegrated" in cfg.methods
    assert cfg.dataset("smoke").batch_key == "batch"
    assert cfg.dataset("smoke").label_key == "cell_type"
