# SPDX-License-Identifier: GPL-3.0-or-later
"""Central plugin registries for methods, metrics, and datasets.

This is the extensibility backbone of scBench. Adding a new integration method,
metric, or dataset means registering it here (typically via a decorator) and
referencing it by name in a YAML config. Nothing else in the pipeline needs to
change — the CLI, Nextflow processes, and report all dispatch by name.

See ``docs/architecture.md`` for the full data contract.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, Optional

# ---------------------------------------------------------------------------
# Methods
# ---------------------------------------------------------------------------

#: Signature of a method runner.
#:
#:     def run(adata, batch_key, label_key, params, seed) -> AnnData
#:
#: It must return an AnnData with an integrated embedding in ``obsm[EMB_KEY]``
#: (graph-only methods set ``uns[PROVENANCE_KEY][GRAPH_ONLY_FLAG] = True`` and
#: leave a corrected neighbours graph instead). It must NOT mutate the on-disk
#: input. Heavy imports (scvi, harmonypy, ...) must be done lazily *inside* the
#: function so ``import scbench`` stays light.
MethodFn = Callable[..., "object"]


@dataclass(frozen=True)
class Method:
    name: str
    fn: MethodFn
    ecosystem: str = "python"          # "python" | "r"
    description: str = ""
    #: Whether this method produces a corrected graph rather than an embedding.
    graph_only: bool = False


METHODS: Dict[str, Method] = {}


def register_method(
    name: str,
    *,
    ecosystem: str = "python",
    description: str = "",
    graph_only: bool = False,
) -> Callable[[MethodFn], MethodFn]:
    """Decorator that registers an integration/clustering method by name."""

    def decorator(fn: MethodFn) -> MethodFn:
        if name in METHODS:
            raise ValueError(f"Method {name!r} already registered")
        METHODS[name] = Method(
            name=name,
            fn=fn,
            ecosystem=ecosystem,
            description=description or (fn.__doc__ or "").strip().split("\n")[0],
            graph_only=graph_only,
        )
        return fn

    return decorator


def get_method(name: str) -> Method:
    try:
        return METHODS[name]
    except KeyError:
        raise KeyError(
            f"Unknown method {name!r}. Registered methods: {sorted(METHODS)}"
        ) from None


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

#: Signature of a metric:
#:
#:     def metric(adata, batch_key, label_key, emb_key, cluster_key) -> float
#:
#: Returned values must be orientation-normalized so that **higher = better**
#: (e.g. kBET acceptance rate is reported as ``1 - rejection``). NaN is allowed
#: when a metric is not computable for a given method (e.g. silhouette on a
#: graph-only result) and is dropped from aggregation.
MetricFn = Callable[..., float]

BATCH_CORRECTION = "batch_correction"
BIO_CONSERVATION = "bio_conservation"


@dataclass(frozen=True)
class Metric:
    name: str
    fn: MetricFn
    group: str                          # BATCH_CORRECTION | BIO_CONSERVATION
    description: str = ""
    #: True if the metric only needs the clustering labels (not the embedding),
    #: so it can score graph-only methods too.
    needs_embedding: bool = True


METRICS: Dict[str, Metric] = {}


def register_metric(
    name: str,
    *,
    group: str,
    description: str = "",
    needs_embedding: bool = True,
) -> Callable[[MetricFn], MetricFn]:
    """Decorator that registers a scoring metric by name."""
    if group not in (BATCH_CORRECTION, BIO_CONSERVATION):
        raise ValueError(f"group must be one of batch_correction/bio_conservation, got {group!r}")

    def decorator(fn: MetricFn) -> MetricFn:
        if name in METRICS:
            raise ValueError(f"Metric {name!r} already registered")
        METRICS[name] = Metric(
            name=name,
            fn=fn,
            group=group,
            description=description or (fn.__doc__ or "").strip().split("\n")[0],
            needs_embedding=needs_embedding,
        )
        return fn

    return decorator


def get_metric(name: str) -> Metric:
    try:
        return METRICS[name]
    except KeyError:
        raise KeyError(
            f"Unknown metric {name!r}. Registered metrics: {sorted(METRICS)}"
        ) from None


# ---------------------------------------------------------------------------
# Datasets
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Dataset:
    name: str
    url: str
    md5: str
    batch_key: str
    label_key: str
    description: str = ""
    filename: Optional[str] = None      # local cache filename; defaults to "<name>.h5ad"
    extra: dict = field(default_factory=dict)

    @property
    def cache_filename(self) -> str:
        return self.filename or f"{self.name}.h5ad"


DATASETS: Dict[str, Dataset] = {}


def register_dataset(ds: Dataset) -> Dataset:
    if ds.name in DATASETS:
        raise ValueError(f"Dataset {ds.name!r} already registered")
    DATASETS[ds.name] = ds
    return ds


# ---------------------------------------------------------------------------
# Discovery: import side-effecting subpackages so registries are populated.
# ---------------------------------------------------------------------------

def load_plugins() -> None:
    """Import the built-in method/metric modules to populate the registries.

    Idempotent and import-safe: heavy backends are imported lazily inside the
    registered functions, so this only triggers the (cheap) decorator calls.
    """
    # Local imports to avoid import cycles at module load time.
    from . import metrics as _metrics  # noqa: F401
    from .methods import python_methods as _pm  # noqa: F401
    from .methods import r_methods as _rm  # noqa: F401
