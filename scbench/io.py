# SPDX-License-Identifier: GPL-3.0-or-later
"""IO utilities: dataset download with checksum verification, AnnData read/write,
and JSON parameter sidecars used by the R bridge.

Kept dependency-light: only ``anndata`` is imported lazily (h5ad read/write).
Everything else uses the standard library so these helpers are unit-testable in
a minimal environment.
"""
from __future__ import annotations

import hashlib
import json
import os
import urllib.request
from pathlib import Path
from typing import Any, Dict, Optional

from .logging_utils import get_logger
from .registry import Dataset

log = get_logger(__name__)

_CHUNK = 1 << 20  # 1 MiB


# ---------------------------------------------------------------------------
# Checksums & download
# ---------------------------------------------------------------------------

def md5sum(path: str | Path, chunk: int = _CHUNK) -> str:
    """Streaming MD5 of a file (does not load it into memory)."""
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def verify_md5(path: str | Path, expected: str) -> bool:
    if not expected:
        log.warning("No md5 provided for %s; skipping verification", path)
        return True
    actual = md5sum(path)
    ok = actual.lower() == expected.lower()
    if not ok:
        log.error("MD5 mismatch for %s: expected %s, got %s", path, expected, actual)
    return ok


def download_url(url: str, dest: str | Path, *, overwrite: bool = False) -> Path:
    """Download ``url`` to ``dest`` (atomic via a .part temp file)."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and not overwrite:
        log.info("Already present: %s", dest)
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    log.info("Downloading %s -> %s", url, dest)
    req = urllib.request.Request(url, headers={"User-Agent": "scbench/0.1"})
    with urllib.request.urlopen(req) as resp, open(tmp, "wb") as out:  # noqa: S310
        while True:
            block = resp.read(_CHUNK)
            if not block:
                break
            out.write(block)
    os.replace(tmp, dest)
    return dest


def fetch_dataset(ds: Dataset, data_dir: str | Path, *, force: bool = False) -> Path:
    """Ensure a dataset is present locally and checksum-valid; return its path.

    Re-downloads if the file is missing or fails verification.
    """
    data_dir = Path(data_dir)
    dest = data_dir / ds.cache_filename
    if dest.exists() and not force:
        if verify_md5(dest, ds.md5):
            log.info("Using cached dataset %s (md5 ok)", dest)
            return dest
        log.warning("Cached %s failed checksum; re-downloading", dest)
    if not ds.url:
        raise FileNotFoundError(
            f"Dataset {ds.name!r} has no local file at {dest} and no URL to download from."
        )
    download_url(ds.url, dest, overwrite=True)
    if not verify_md5(dest, ds.md5):
        raise ValueError(f"Downloaded dataset {ds.name!r} failed MD5 verification.")
    return dest


# ---------------------------------------------------------------------------
# AnnData read/write (lazy anndata import)
# ---------------------------------------------------------------------------

def read_h5ad(path: str | Path):
    import anndata as ad

    log.info("Reading %s", path)
    return ad.read_h5ad(str(path))


def write_h5ad(adata, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    log.info("Writing %s (%d cells x %d genes)", path, adata.n_obs, adata.n_vars)
    adata.write_h5ad(str(path))
    return path


# ---------------------------------------------------------------------------
# JSON sidecars (params for the R bridge; metrics.json; provenance)
# ---------------------------------------------------------------------------

def write_json(obj: Dict[str, Any], path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2, default=_json_default)
    return path


def read_json(path: str | Path) -> Dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _json_default(o: Any):
    # Make numpy scalars / paths JSON-serializable.
    try:
        import numpy as np

        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
    except Exception:
        pass
    if isinstance(o, Path):
        return str(o)
    raise TypeError(f"Object of type {type(o)} is not JSON serializable")


# ---------------------------------------------------------------------------
# Output-tree layout helpers (keep paths consistent across CLI & Nextflow)
# ---------------------------------------------------------------------------

def dataset_dir(output_dir: str | Path, dataset: str) -> Path:
    return Path(output_dir) / dataset


def method_dir(output_dir: str | Path, dataset: str, method: str) -> Path:
    return Path(output_dir) / dataset / method


def preprocessed_path(output_dir: str | Path, dataset: str) -> Path:
    from .constants import PREPROCESSED_H5AD

    return dataset_dir(output_dir, dataset) / PREPROCESSED_H5AD


def integrated_path(output_dir: str | Path, dataset: str, method: str) -> Path:
    from .constants import INTEGRATED_H5AD

    return method_dir(output_dir, dataset, method) / INTEGRATED_H5AD


def metrics_path(output_dir: str | Path, dataset: str, method: str) -> Path:
    from .constants import METRICS_JSON

    return method_dir(output_dir, dataset, method) / METRICS_JSON
