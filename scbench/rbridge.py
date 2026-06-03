# SPDX-License-Identifier: GPL-3.0-or-later
"""Python <-> R bridge (subprocess, file-mediated).

We drive the R (Seurat) methods by shelling out to ``Rscript`` and exchanging
data on disk rather than embedding R in-process. This buys hermeticity (the R
stack lives in its own conda env / Docker layer), crash isolation (an R segfault
cannot take down the Python orchestrator), and reproducibility. The interactive
in-process path via rpy2/anndata2ri is reserved for the cookbook export example.

Protocol (see ``docs/architecture.md`` section 6 and ``docs/bridging.md``):

    Python                          R (workflow/scripts/<method>.R)
    ------                          ------------------------------
    write input.h5ad     ───────▶   read input.h5ad  (sceasy: anndata -> Seurat)
    write params.json    ───────▶   run Seurat integration
                         ◀───────   write output.h5ad (sceasy: Seurat -> anndata)
                         ◀───────   write embedding.csv (cells x dims, indexed by barcode)
    read output.h5ad,
    attach embedding.csv -> obsm['X_emb']

The ``embedding.csv`` handshake intentionally decouples us from sceasy's
version-dependent naming of reductions inside the round-tripped ``.h5ad``.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd

from . import constants as C
from . import io
from .logging_utils import get_logger

log = get_logger(__name__)


def _find_repo_root(start: Optional[Path] = None) -> Path:
    """Walk up from this module looking for a dir containing ``workflow/scripts``."""
    start = start or Path(__file__).resolve()
    for parent in [start] + list(start.parents):
        if (parent / "workflow" / "scripts").is_dir():
            return parent
    # Fall back to the package parent (repo root in an editable install).
    return Path(__file__).resolve().parent.parent


def _scripts_dir() -> Path:
    env = os.environ.get("SCBENCH_R_SCRIPTS_DIR")
    if env:
        return Path(env)
    return _find_repo_root() / "workflow" / "scripts"


def _rscript_exe() -> str:
    exe = os.environ.get("SCBENCH_RSCRIPT") or shutil.which("Rscript")
    if not exe:
        raise RuntimeError(
            "Rscript not found. Install R (>=4.1) and ensure 'Rscript' is on PATH, "
            "or set the SCBENCH_RSCRIPT environment variable. The Seurat methods "
            "require the R environment (see envs/environment-r.yml)."
        )
    return exe


def _r_env_python(rscript: str) -> Optional[Path]:
    """Locate the Python interpreter inside the *same* conda env as ``rscript``.

    sceasy talks to Python via reticulate; on Windows especially, loading a
    Python from a *different* conda env than R causes ABI clashes / segfaults.
    Rscript lives at ``<env>/bin/Rscript`` (POSIX) or ``<env>/Scripts/Rscript.exe``
    (Windows), so the env prefix is two levels up. We point RETICULATE_PYTHON at
    that env's interpreter so R and Python share one ABI.
    """
    try:
        env_prefix = Path(rscript).resolve().parent.parent
    except Exception:
        return None
    for cand in (env_prefix / "python.exe", env_prefix / "bin" / "python",
                 env_prefix / "python3"):
        if cand.exists():
            return cand
    return None


def _conda_env_dirs(prefix: Path):
    """Directories a conda 'activate' prepends to PATH for ``prefix``."""
    if os.name == "nt":
        return [prefix, prefix / "Library" / "mingw-w64" / "bin",
                prefix / "Library" / "usr" / "bin", prefix / "Library" / "bin",
                prefix / "Scripts", prefix / "bin"]
    return [prefix / "bin"]


def _build_r_env(rscript: str, base: dict) -> dict:
    """Return a subprocess environment 'activated' for R's own conda env.

    Critical on Windows: if we launch R while the *Python* env is active, R/its
    packages load the Python env's DLLs (hdf5, libpng, pythonXX, ...) found first
    on PATH, which is an ABI mismatch and segfaults R before it prints anything.
    We therefore prepend the R env's dirs to PATH, strip the launching env's dirs,
    set CONDA_PREFIX to the R env, and pin RETICULATE_PYTHON to the R env Python.
    """
    env = dict(base)
    try:
        r_prefix = Path(rscript).resolve().parent.parent
    except Exception:  # noqa: BLE001
        return env
    sep = os.pathsep
    current = (base.get("CONDA_PREFIX") or sys.prefix or "").lower()
    kept = [p for p in base.get("PATH", "").split(sep) if p and (not current or current not in p.lower())]
    r_dirs = [str(d) for d in _conda_env_dirs(r_prefix) if d.exists()]
    env["PATH"] = sep.join(r_dirs + kept)
    env["CONDA_PREFIX"] = str(r_prefix)
    pyexe = _r_env_python(rscript)
    if pyexe is not None:
        env["RETICULATE_PYTHON"] = str(pyexe)
    return env


def run_r_method(method, adata, *, batch_key, label_key, params, seed, script=None):
    """Run an R-ecosystem integration method and return the integrated AnnData.

    Parameters
    ----------
    method : str
        Registry name, e.g. ``"seurat_cca"``. Maps to ``workflow/scripts/<method>.R``.
    adata : AnnData
        Preprocessed input (raw counts preserved in ``layers['counts']``).
    """
    script_path = Path(script) if script else (_scripts_dir() / f"{method}.R")
    if not script_path.is_file():
        raise FileNotFoundError(f"R script for method {method!r} not found at {script_path}")
    rscript = _rscript_exe()

    workdir = Path(tempfile.mkdtemp(prefix="scbench_r_"))
    input_h5ad = workdir / "input.h5ad"
    output_h5ad = workdir / "output.h5ad"
    embedding_csv = workdir / "embedding.csv"
    params_json = workdir / "params.json"

    # Seurat normalizes/transforms from RAW counts, so hand R the counts (not the
    # log-normalized .X our preprocessing leaves behind). sceasy maps .X -> the
    # Seurat counts slot, so we set .X = layers['counts'] on a copy.
    to_send = adata
    if "counts" in getattr(adata, "layers", {}):
        to_send = adata.copy()
        to_send.X = to_send.layers["counts"]
    io.write_h5ad(to_send, input_h5ad)
    io.write_json(
        {"params": params or {}, "batch_key": batch_key, "label_key": label_key, "seed": int(seed)},
        params_json,
    )

    # Run R inside its own conda env's activated environment (clean PATH +
    # CONDA_PREFIX + RETICULATE_PYTHON) to avoid cross-env DLL/ABI crashes.
    run_env = _build_r_env(rscript, os.environ)

    argv = [
        rscript, str(script_path),
        "--input", str(input_h5ad),
        "--output", str(output_h5ad),
        "--params", str(params_json),
        "--batch-key", batch_key,
        "--label-key", label_key,
        "--seed", str(int(seed)),
    ]
    log.info("Running R bridge: %s", " ".join(argv))
    proc = subprocess.run(argv, capture_output=True, text=True, env=run_env)
    # Always persist the full R log next to the I/O for debugging.
    log_path = workdir / "r_debug.log"
    try:
        log_path.write_text((proc.stdout or "") + "\n----- STDERR -----\n" + (proc.stderr or ""),
                            encoding="utf-8")
    except Exception:  # noqa: BLE001
        pass
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + "\n" + proc.stderr).splitlines()[-50:])
        raise RuntimeError(
            f"R method {method!r} failed (exit {proc.returncode}).\n"
            f"Working dir kept for debugging: {workdir}\n"
            f"Full R log: {log_path}\n"
            f"--- R log (last 50 lines) ---\n{tail}"
        )
    if proc.stdout.strip():
        log.debug("R stdout:\n%s", proc.stdout)

    if not embedding_csv.is_file():
        raise RuntimeError(
            f"R method {method!r} did not write {embedding_csv}. Kept {workdir} for debugging "
            f"(see {workdir / 'r_debug.log'})."
        )

    # Build the result from the ORIGINAL AnnData (it already has obs/X/layers/PCA)
    # plus the integrated embedding from R. We do not round-trip the expression
    # matrix through sceasy's seurat->anndata path (broken on SeuratObject 5).
    emb_df = pd.read_csv(embedding_csv, index_col=0)
    emb_df.index = emb_df.index.astype(str)
    result = adata.copy()
    obs_names = [str(x) for x in result.obs_names]
    have = set(emb_df.index)
    common = [n for n in obs_names if n in have]
    if not common:
        raise RuntimeError(
            f"R embedding.csv shares no cell names with the input ({len(obs_names)} cells). "
            f"Kept {workdir} for debugging."
        )
    if len(common) < len(obs_names):
        log.warning("R method %s returned %d/%d cells; subsetting to the integrated cells.",
                    method, len(common), len(obs_names))
        result = result[common].copy()
    result.obsm[C.EMB_KEY] = emb_df.reindex([str(x) for x in result.obs_names]).to_numpy()

    prov = result.uns.get(C.PROVENANCE_KEY, {})
    prov.setdefault("ecosystem", "r")
    result.uns[C.PROVENANCE_KEY] = prov

    shutil.rmtree(workdir, ignore_errors=True)
    return result
