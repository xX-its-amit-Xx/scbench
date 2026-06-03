# SPDX-License-Identifier: GPL-3.0-or-later
"""Declarative YAML configuration for a benchmark run.

A config fully specifies *what* to benchmark: which datasets, which methods,
which metrics, and the shared preprocessing/clustering parameters. The CLI and
the Nextflow pipeline both read the same schema, so a run is reproducible from
the config + pinned environment alone.

Example (see ``configs/full.yaml`` and ``configs/smoke.yaml``)::

    output_dir: results
    seed: 0
    preprocessing:
      n_top_genes: 2000
      n_pcs: 50
    clustering:
      n_neighbors: 15
      resolution: 1.0
    datasets:
      - name: pancreas
        url: https://figshare.com/.../pancreas.h5ad
        md5: 0123abcd...
        batch_key: tech
        label_key: celltype
    methods: [unintegrated, harmony, bbknn, scvi, seurat_cca]
    metrics: [ari, nmi, silhouette, ilisi, clisi, kbet]
    params:
      scvi: { n_latent: 30, max_epochs: 400 }
      seurat_cca: { dims: 30 }
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List

import yaml

from . import constants as C
from .registry import Dataset


@dataclass
class PreprocessingConfig:
    n_top_genes: int = C.DEFAULT_N_TOP_GENES
    n_pcs: int = C.DEFAULT_N_PCS
    #: If True, normalize_total + log1p before HVG/PCA. Disable for data already
    #: on a log scale.
    normalize: bool = True
    #: Scale (z-score) genes before PCA. scIB default is False for the shared rep.
    scale: bool = False


@dataclass
class ClusteringConfig:
    n_neighbors: int = C.DEFAULT_N_NEIGHBORS
    resolution: float = C.DEFAULT_RESOLUTION
    #: "leiden" (default) or "louvain".
    algorithm: str = "leiden"


@dataclass
class Config:
    datasets: List[Dataset]
    methods: List[str]
    metrics: List[str]
    output_dir: Path = Path("results")
    seed: int = C.DEFAULT_SEED
    preprocessing: PreprocessingConfig = field(default_factory=PreprocessingConfig)
    clustering: ClusteringConfig = field(default_factory=ClusteringConfig)
    #: Per-method parameter overrides, keyed by method name.
    params: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    #: Where datasets are cached/downloaded to.
    data_dir: Path = Path("data")

    # -- helpers ---------------------------------------------------------
    def dataset(self, name: str) -> Dataset:
        for ds in self.datasets:
            if ds.name == name:
                return ds
        raise KeyError(f"Dataset {name!r} not found in config")

    def method_params(self, method: str) -> Dict[str, Any]:
        return dict(self.params.get(method, {}))

    @property
    def dataset_names(self) -> List[str]:
        return [d.name for d in self.datasets]


def _parse_dataset(d: Dict[str, Any]) -> Dataset:
    required = {"name", "batch_key", "label_key"}
    missing = required - set(d)
    if missing:
        raise ValueError(f"Dataset entry missing required keys {sorted(missing)}: {d!r}")
    return Dataset(
        name=d["name"],
        url=d.get("url", ""),
        md5=d.get("md5", ""),
        batch_key=d["batch_key"],
        label_key=d["label_key"],
        description=d.get("description", ""),
        filename=d.get("filename"),
        extra=d.get("extra", {}) or {},
    )


def load_config(path: str | Path) -> Config:
    """Load and validate a benchmark config from a YAML file."""
    path = Path(path)
    with path.open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    return from_dict(raw)


def from_dict(raw: Dict[str, Any]) -> Config:
    """Validate a raw config dict and build a :class:`Config`."""
    if not isinstance(raw, dict):
        raise TypeError("Config root must be a mapping")

    for key in ("datasets", "methods", "metrics"):
        if key not in raw:
            raise ValueError(f"Config missing required top-level key: {key!r}")
    if not raw["datasets"]:
        raise ValueError("Config must list at least one dataset")
    if not raw["methods"]:
        raise ValueError("Config must list at least one method")

    pp = raw.get("preprocessing", {}) or {}
    cl = raw.get("clustering", {}) or {}

    return Config(
        datasets=[_parse_dataset(d) for d in raw["datasets"]],
        methods=list(raw["methods"]),
        metrics=list(raw["metrics"]),
        output_dir=Path(raw.get("output_dir", "results")),
        data_dir=Path(raw.get("data_dir", "data")),
        seed=int(raw.get("seed", C.DEFAULT_SEED)),
        preprocessing=PreprocessingConfig(**pp),
        clustering=ClusteringConfig(**cl),
        params=raw.get("params", {}) or {},
    )
