# SPDX-License-Identifier: GPL-3.0-or-later
"""Stage orchestration shared by the CLI and (via the CLI) the Nextflow pipeline.

Each ``stage_*`` function is self-contained: it reads its inputs from the
standardized output tree, does one unit of work, and writes its outputs back.
This is what makes the pipeline resumable and trivially parallelizable by
Nextflow — every stage is a pure function of files on disk + the config.
"""
from __future__ import annotations

import math
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from . import constants as C
from . import io
from .config import Config
from .logging_utils import get_logger, measure
from .preprocess import compute_clustering_and_umap, run_preprocessing
from .registry import BATCH_CORRECTION, get_method, get_metric, load_plugins

log = get_logger(__name__)


# ---------------------------------------------------------------------------
# Stage 1: download
# ---------------------------------------------------------------------------

def stage_download(cfg: Config, dataset: Optional[str] = None, *, force: bool = False) -> List[Path]:
    paths = []
    for ds in cfg.datasets:
        if dataset and ds.name != dataset:
            continue
        paths.append(io.fetch_dataset(ds, cfg.data_dir, force=force))
    return paths


# ---------------------------------------------------------------------------
# Stage 2: preprocess
# ---------------------------------------------------------------------------

def stage_preprocess(cfg: Config, dataset: str, *, input_path: Optional[Path] = None) -> Path:
    ds = cfg.dataset(dataset)
    raw_path = Path(input_path) if input_path else io.fetch_dataset(ds, cfg.data_dir)
    adata = io.read_h5ad(raw_path)
    _require_obs(adata, ds.batch_key, ds.label_key, dataset)
    pre = run_preprocessing(adata, cfg.preprocessing, seed=cfg.seed)
    # Stamp dataset metadata so downstream stages don't need the config.
    pre.uns["scbench_dataset"] = {
        "name": ds.name,
        "batch_key": ds.batch_key,
        "label_key": ds.label_key,
    }
    out = io.preprocessed_path(cfg.output_dir, dataset)
    return io.write_h5ad(pre, out)


# ---------------------------------------------------------------------------
# Stage 3: integrate (one method)
# ---------------------------------------------------------------------------

def stage_integrate(cfg: Config, dataset: str, method: str, *, input_path: Optional[Path] = None) -> Path:
    load_plugins()
    ds = cfg.dataset(dataset)
    m = get_method(method)
    pre_path = Path(input_path) if input_path else io.preprocessed_path(cfg.output_dir, dataset)
    adata = io.read_h5ad(pre_path)

    params = cfg.method_params(method)
    with measure(f"{dataset}:{method}") as box:
        result = m.fn(
            adata,
            batch_key=ds.batch_key,
            label_key=ds.label_key,
            params=params,
            seed=cfg.seed,
        )
    usage = box.usage

    graph_only = bool(result.uns.get(C.PROVENANCE_KEY, {}).get(C.GRAPH_ONLY_FLAG, False)) or m.graph_only
    if C.EMB_KEY not in result.obsm:
        if graph_only and C.PCA_KEY in result.obsm:
            result.obsm[C.EMB_KEY] = result.obsm[C.PCA_KEY]
        else:
            raise RuntimeError(
                f"Method {method!r} did not populate obsm[{C.EMB_KEY!r}] and is not graph_only."
            )

    compute_clustering_and_umap(
        result,
        n_neighbors=cfg.clustering.n_neighbors,
        resolution=cfg.clustering.resolution,
        algorithm=cfg.clustering.algorithm,
        seed=cfg.seed,
        graph_only=graph_only,
    )

    prov = result.uns.get(C.PROVENANCE_KEY, {})
    prov.update(
        {
            "method": method,
            "ecosystem": m.ecosystem,
            "dataset": dataset,
            "params": params,
            "graph_only": graph_only,
            "runtime_s": usage.runtime_s,
            "peak_mem_mb": usage.peak_mem_mb,
        }
    )
    result.uns[C.PROVENANCE_KEY] = prov

    out = io.integrated_path(cfg.output_dir, dataset, method)
    return io.write_h5ad(result, out)


# ---------------------------------------------------------------------------
# Stage 4: score (one method)
# ---------------------------------------------------------------------------

def stage_score(cfg: Config, dataset: str, method: str, *, input_path: Optional[Path] = None) -> Path:
    load_plugins()
    from . import metrics as metrics_mod  # lazy: pulls scib only when scoring

    ds = cfg.dataset(dataset)
    int_path = Path(input_path) if input_path else io.integrated_path(cfg.output_dir, dataset, method)
    adata = io.read_h5ad(int_path)
    prov = adata.uns.get(C.PROVENANCE_KEY, {})

    values: Dict[str, float] = {}
    status = "ok"
    for metric_name in cfg.metrics:
        try:
            values[metric_name] = metrics_mod.compute_one(
                adata,
                metric_name,
                batch_key=ds.batch_key,
                label_key=ds.label_key,
            )
        except Exception as exc:  # a single metric failing must not sink the row
            log.exception("Metric %s failed for %s:%s: %s", metric_name, dataset, method, exc)
            values[metric_name] = float("nan")
            status = "partial"

    record = {
        "dataset": dataset,
        "method": method,
        "ecosystem": prov.get("ecosystem", "python"),
        "runtime_s": prov.get("runtime_s", float("nan")),
        "peak_mem_mb": prov.get("peak_mem_mb", float("nan")),
        "status": status,
        "metrics": values,
    }
    out = io.metrics_path(cfg.output_dir, dataset, method)
    return io.write_json(record, out)


# ---------------------------------------------------------------------------
# Stage 5: aggregate
# ---------------------------------------------------------------------------

def stage_aggregate(cfg: Config) -> Path:
    load_plugins()
    rows = []
    for dataset in cfg.dataset_names:
        for method in cfg.methods:
            mpath = io.metrics_path(cfg.output_dir, dataset, method)
            if not mpath.exists():
                log.warning("Missing metrics for %s:%s (%s)", dataset, method, mpath)
                continue
            rec = io.read_json(mpath)
            for metric_name, value in rec.get("metrics", {}).items():
                try:
                    group = get_metric(metric_name).group
                except KeyError:
                    group = ""
                rows.append(
                    {
                        "dataset": rec["dataset"],
                        "method": rec["method"],
                        "ecosystem": rec.get("ecosystem", ""),
                        "metric": metric_name,
                        "value": value,
                        "metric_group": group,
                        "runtime_s": rec.get("runtime_s", float("nan")),
                        "peak_mem_mb": rec.get("peak_mem_mb", float("nan")),
                        "status": rec.get("status", "ok"),
                    }
                )
    df = pd.DataFrame(rows, columns=C.RESULTS_COLUMNS)
    out = Path(cfg.output_dir) / C.RESULTS_CSV
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    log.info("Wrote %d result rows -> %s", len(df), out)
    return out


def compute_overall_ranking(df: pd.DataFrame) -> pd.DataFrame:
    """Collapse the tidy table into a per-(dataset, method) overall score.

    overall = BIO_WEIGHT * mean(bio_conservation) + BATCH_WEIGHT * mean(batch_correction),
    using only non-NaN metric values. Returns a ranked wide table.
    """
    valid = df[df["value"].apply(lambda v: isinstance(v, (int, float)) and not math.isnan(v))]
    grp = (
        valid.groupby(["dataset", "method", "ecosystem", "metric_group"])["value"]
        .mean()
        .unstack("metric_group")
    )
    bio = grp.get("bio_conservation")
    batch = grp.get(BATCH_CORRECTION)
    overall = pd.DataFrame(index=grp.index)
    overall["bio_conservation"] = bio if bio is not None else float("nan")
    overall["batch_correction"] = batch if batch is not None else float("nan")
    overall["overall"] = (
        C.BIO_WEIGHT * overall["bio_conservation"].fillna(0)
        + C.BATCH_WEIGHT * overall["batch_correction"].fillna(0)
    )
    overall = overall.reset_index().sort_values(["dataset", "overall"], ascending=[True, False])
    overall["rank"] = overall.groupby("dataset")["overall"].rank(ascending=False, method="min").astype(int)
    return overall


# ---------------------------------------------------------------------------
# Stage 6: report
# ---------------------------------------------------------------------------

def stage_report(cfg: Config) -> Path:
    from . import plotting, report  # lazy: matplotlib/jinja2

    results_csv = Path(cfg.output_dir) / C.RESULTS_CSV
    if not results_csv.exists():
        results_csv = stage_aggregate(cfg)
    df = pd.read_csv(results_csv)
    overall = compute_overall_ranking(df)

    plots_dir = Path(cfg.output_dir) / "plots"
    integrated = {
        (d, m): io.integrated_path(cfg.output_dir, d, m)
        for d in cfg.dataset_names
        for m in cfg.methods
        if io.integrated_path(cfg.output_dir, d, m).exists()
    }
    plot_paths = plotting.make_all_plots(df, overall, integrated, plots_dir)
    return report.build_report(cfg, df, overall, plot_paths, Path(cfg.output_dir) / C.REPORT_HTML)


# ---------------------------------------------------------------------------
# Whole-config convenience (used by `scbench run` and the CI smoke test)
# ---------------------------------------------------------------------------

def run_all(cfg: Config, *, download: bool = True) -> Path:
    load_plugins()
    for dataset in cfg.dataset_names:
        if download:
            stage_download(cfg, dataset)
        stage_preprocess(cfg, dataset)
        for method in cfg.methods:
            try:
                stage_integrate(cfg, dataset, method)
                stage_score(cfg, dataset, method)
            except Exception as exc:
                log.exception("Method %s on %s failed; recording failure row: %s", method, dataset, exc)
                _write_failure(cfg, dataset, method, exc)
    stage_aggregate(cfg)
    return stage_report(cfg)


def _write_failure(cfg: Config, dataset: str, method: str, exc: Exception) -> None:
    from .registry import METHODS

    eco = METHODS[method].ecosystem if method in METHODS else "python"
    record = {
        "dataset": dataset,
        "method": method,
        "ecosystem": eco,
        "runtime_s": float("nan"),
        "peak_mem_mb": float("nan"),
        "status": "failed",
        "metrics": {name: float("nan") for name in cfg.metrics},
        "error": str(exc),
    }
    io.write_json(record, io.metrics_path(cfg.output_dir, dataset, method))


def _require_obs(adata, batch_key: str, label_key: str, dataset: str) -> None:
    for key, what in [(batch_key, "batch_key"), (label_key, "label_key")]:
        if key not in adata.obs:
            raise KeyError(
                f"Dataset {dataset!r}: {what} {key!r} not found in adata.obs "
                f"(available: {list(adata.obs.columns)})"
            )
