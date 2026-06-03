# SPDX-License-Identifier: GPL-3.0-or-later
"""Self-contained HTML report assembly.

Renders a single portable ``report.html`` with the CSS inlined and every figure
embedded as a base64 data URI, so the report can be emailed or archived with no
external assets. Tables and the ranking are derived from the tidy results frame.
"""
from __future__ import annotations

import base64
from pathlib import Path
from typing import Dict

import pandas as pd

from . import __version__
from . import constants as C
from .logging_utils import get_logger

log = get_logger(__name__)


def _b64_img(path: Path) -> str:
    data = Path(path).read_bytes()
    return "data:image/png;base64," + base64.b64encode(data).decode("ascii")


def _jinja_env():
    import jinja2

    templates = Path(__file__).resolve().parent / "templates"
    return jinja2.Environment(
        loader=jinja2.FileSystemLoader(str(templates)),
        autoescape=jinja2.select_autoescape(["html"]),
        trim_blocks=True,
        lstrip_blocks=True,
    )


def _ranking_records(overall: pd.DataFrame):
    records = []
    for ds, sub in overall.groupby("dataset"):
        rows = []
        for _, r in sub.sort_values("rank").iterrows():
            rows.append({
                "rank": int(r["rank"]),
                "method": r["method"],
                "ecosystem": r["ecosystem"],
                "bio": _fmt(r.get("bio_conservation")),
                "batch": _fmt(r.get("batch_correction")),
                "overall": _fmt(r.get("overall")),
                "winner": int(r["rank"]) == 1,
            })
        records.append({"dataset": ds, "rows": rows})
    return records


def _metric_tables(df: pd.DataFrame):
    """Per-dataset wide pivot (methods x metrics) with the best value flagged."""
    tables = []
    d = df.copy()
    d["value"] = pd.to_numeric(d["value"], errors="coerce")
    for ds, sub in d.groupby("dataset"):
        pivot = sub.pivot_table(index="method", columns="metric", values="value", aggfunc="mean")
        metrics = list(pivot.columns)
        best = {m: pivot[m].max(skipna=True) for m in metrics}
        rows = []
        for method, prow in pivot.iterrows():
            cells = []
            for m in metrics:
                v = prow[m]
                cells.append({
                    "value": _fmt(v),
                    "best": (pd.notna(v) and pd.notna(best[m]) and abs(v - best[m]) < 1e-9),
                })
            rows.append({"method": method, "cells": cells})
        tables.append({"dataset": ds, "metrics": metrics, "rows": rows})
    return tables


def _fmt(v) -> str:
    try:
        if v is None or pd.isna(v):
            return "—"
        return f"{float(v):.3f}"
    except (TypeError, ValueError):
        return "—"


def build_report(cfg, df, overall, plot_paths: Dict[str, Path], out_path) -> Path:
    """Render the HTML report. See :func:`scbench.pipeline.stage_report`."""
    import datetime

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    css = (Path(__file__).resolve().parent / "templates" / "report.css").read_text(encoding="utf-8")
    figures = []
    captions = {
        "overall_ranking": "Overall score per method (0.6·bio-conservation + 0.4·batch-correction).",
        "batch_vs_bio": "The batch-correction vs bio-conservation trade-off. Top-right is best; the unintegrated baseline typically sits high-bio / low-batch.",
        "metric_bars": "Every metric, per method (all oriented so higher is better).",
        "metric_box": "Distribution of metric values per method, split by metric group.",
        "umap_grid": "UMAP of each method's integrated embedding, colored by cell type and by batch.",
    }
    for name in ["overall_ranking", "batch_vs_bio", "umap_grid", "metric_bars", "metric_box"]:
        p = plot_paths.get(name)
        if p and Path(p).is_file():
            figures.append({"name": name, "src": _b64_img(p), "caption": captions.get(name, "")})

    context = {
        "version": __version__,
        "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "datasets": cfg.dataset_names,
        "methods": cfg.methods,
        "metrics": cfg.metrics,
        "seed": cfg.seed,
        "n_rows": len(df),
        "ranking": _ranking_records(overall),
        "metric_tables": _metric_tables(df),
        "figures": figures,
        "css": css,
        "bio_weight": C.BIO_WEIGHT,
        "batch_weight": C.BATCH_WEIGHT,
    }

    html = _jinja_env().get_template("report.html.j2").render(**context)
    out_path.write_text(html, encoding="utf-8")
    log.info("Wrote report %s", out_path)
    return out_path
