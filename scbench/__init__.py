# SPDX-License-Identifier: GPL-3.0-or-later
"""scBench: a reproducible benchmarking harness for single-cell RNA-seq
integration & clustering methods across the Python (Scanpy) and R (Seurat)
ecosystems.

Public API surface is intentionally small and stable::

    from scbench import (
        load_config, register_method, register_metric,
        METHODS, METRICS, constants,
    )

Importing :mod:`scbench` is deliberately light-weight: heavy scientific
backends (scanpy, scvi-tools, scib, ...) are imported lazily inside the
functions that need them, so the package imports cleanly in a minimal
environment (e.g. the CI smoke test before the full conda env is built).
"""
from __future__ import annotations

from . import constants
from .config import Config, load_config, from_dict
from .registry import (
    METHODS,
    METRICS,
    DATASETS,
    Method,
    Metric,
    Dataset,
    register_method,
    register_metric,
    register_dataset,
    get_method,
    get_metric,
    load_plugins,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "constants",
    "Config",
    "load_config",
    "from_dict",
    "METHODS",
    "METRICS",
    "DATASETS",
    "Method",
    "Metric",
    "Dataset",
    "register_method",
    "register_metric",
    "register_dataset",
    "get_method",
    "get_metric",
    "load_plugins",
]
