# SPDX-License-Identifier: GPL-3.0-or-later
"""Figure generation for the benchmark report.

All functions are defensive: missing metrics, NaNs, or absent UMAPs degrade
gracefully (the plot is skipped) rather than crashing the report. matplotlib is
forced to the non-interactive Agg backend so this works headless (CI/Docker).
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, Tuple

from . import constants as C
from .logging_utils import get_logger

log = get_logger(__name__)

# Colorblind-friendly ecosystem palette.
_ECO_COLORS = {"python": "#0173B2", "r": "#DE8F05"}


def _setup():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # noqa: F401
    import seaborn as sns

    sns.set_theme(style="whitegrid", context="talk")
    return plt, sns


def make_all_plots(df, overall, integrated, plots_dir) -> Dict[str, Path]:
    """Produce all report figures; return a mapping name -> PNG path.

    Parameters mirror :func:`scbench.pipeline.stage_report`. Any figure that
    cannot be built (no data) is simply omitted from the returned dict.
    """
    plots_dir = Path(plots_dir)
    plots_dir.mkdir(parents=True, exist_ok=True)
    plt, sns = _setup()

    out: Dict[str, Path] = {}
    builders = [
        ("overall_ranking", _plot_overall_ranking),
        ("batch_vs_bio", _plot_batch_vs_bio),
        ("metric_bars", _plot_metric_bars),
        ("metric_box", _plot_metric_box),
    ]
    for name, fn in builders:
        try:
            path = fn(df, overall, plots_dir, plt, sns)
            if path:
                out[name] = path
        except Exception as exc:  # noqa: BLE001 -- a bad plot must not sink the report
            log.warning("Plot %s failed: %s", name, exc)

    try:
        path = _plot_umap_grid(integrated, plots_dir, plt)
        if path:
            out["umap_grid"] = path
    except Exception as exc:  # noqa: BLE001
        log.warning("UMAP grid failed: %s", exc)

    return out


# ---------------------------------------------------------------------------

def _plot_overall_ranking(df, overall, plots_dir, plt, sns):
    if overall is None or len(overall) == 0:
        return None
    datasets = list(overall["dataset"].unique())
    fig, axes = plt.subplots(
        len(datasets), 1, figsize=(9, max(3, 2 + 1.2 * len(datasets)) * len(datasets)),
        squeeze=False,
    )
    for ax, ds in zip(axes[:, 0], datasets):
        sub = overall[overall["dataset"] == ds].sort_values("overall")
        colors = [_ECO_COLORS.get(e, "#777") for e in sub["ecosystem"]]
        ax.barh(sub["method"], sub["overall"], color=colors)
        for y, v in enumerate(sub["overall"]):
            ax.text(v, y, f" {v:.3f}", va="center", fontsize=11)
        ax.set_title(f"Overall score — {ds}  (0.6·bio + 0.4·batch)")
        ax.set_xlabel("overall score (higher = better)")
    _eco_legend(fig, plt)
    return _save(fig, plots_dir / "overall_ranking.png", plt)


def _plot_batch_vs_bio(df, overall, plots_dir, plt, sns):
    if overall is None or len(overall) == 0:
        return None
    datasets = list(overall["dataset"].unique())
    fig, axes = plt.subplots(1, len(datasets), figsize=(6 * len(datasets), 5.5), squeeze=False)
    for ax, ds in zip(axes[0], datasets):
        sub = overall[overall["dataset"] == ds]
        for _, row in sub.iterrows():
            ax.scatter(row["batch_correction"], row["bio_conservation"],
                       color=_ECO_COLORS.get(row["ecosystem"], "#777"), s=120, zorder=3)
            ax.annotate(row["method"], (row["batch_correction"], row["bio_conservation"]),
                        textcoords="offset points", xytext=(6, 4), fontsize=10)
        ax.set_xlabel("batch correction →")
        ax.set_ylabel("bio conservation →")
        ax.set_title(f"Trade-off — {ds}\n(top-right is best)")
    _eco_legend(fig, plt)
    return _save(fig, plots_dir / "batch_vs_bio.png", plt)


def _plot_metric_bars(df, overall, plots_dir, plt, sns):
    valid = _numeric(df)
    if valid.empty:
        return None
    datasets = list(valid["dataset"].unique())
    fig, axes = plt.subplots(len(datasets), 1, figsize=(12, 5 * len(datasets)), squeeze=False)
    for ax, ds in zip(axes[:, 0], datasets):
        sub = valid[valid["dataset"] == ds]
        sns.barplot(data=sub, x="metric", y="value", hue="method", ax=ax)
        ax.set_title(f"Per-metric scores — {ds}")
        ax.set_ylabel("value (higher = better)")
        ax.tick_params(axis="x", rotation=30)
        ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=9)
    return _save(fig, plots_dir / "metric_bars.png", plt)


def _plot_metric_box(df, overall, plots_dir, plt, sns):
    valid = _numeric(df)
    if valid.empty:
        return None
    fig, ax = plt.subplots(figsize=(11, 6))
    sns.boxplot(data=valid, x="method", y="value", hue="metric_group", ax=ax)
    sns.stripplot(data=valid, x="method", y="value", color="0.25", size=4, ax=ax, dodge=True)
    ax.set_title("Score distribution per method (by metric group)")
    ax.set_ylabel("value (higher = better)")
    ax.tick_params(axis="x", rotation=30)
    return _save(fig, plots_dir / "metric_box.png", plt)


def _plot_umap_grid(integrated, plots_dir, plt):
    if not integrated:
        return None
    from . import io

    # Group by dataset.
    by_ds: Dict[str, list] = {}
    for (ds, method), path in integrated.items():
        by_ds.setdefault(ds, []).append((method, path))

    panels = []  # (dataset, method, umap, batch, label, batch_key, label_key)
    for ds, items in by_ds.items():
        for method, path in sorted(items):
            try:
                ad = io.read_h5ad(path)
            except Exception as exc:  # noqa: BLE001
                log.warning("UMAP: cannot read %s: %s", path, exc)
                continue
            if C.UMAP_KEY not in ad.obsm:
                continue
            meta = ad.uns.get("scbench_dataset", {})
            bk = meta.get("batch_key")
            lk = meta.get("label_key")
            panels.append((ds, method, ad.obsm[C.UMAP_KEY],
                           ad.obs[bk].astype(str).values if bk in ad.obs else None,
                           ad.obs[lk].astype(str).values if lk in ad.obs else None))
    if not panels:
        return None

    n = len(panels)
    fig, axes = plt.subplots(n, 2, figsize=(11, 4.2 * n), squeeze=False)
    for i, (ds, method, umap, batch, label) in enumerate(panels):
        _scatter_cat(axes[i, 0], umap, label, f"{ds} / {method}\ncolored by cell type", plt)
        _scatter_cat(axes[i, 1], umap, batch, f"{ds} / {method}\ncolored by batch", plt)
    fig.suptitle("UMAP of integrated embeddings (one row per method)", y=1.0)
    return _save(fig, plots_dir / "umap_grid.png", plt)


# ---------------------------------------------------------------------------

def _scatter_cat(ax, coords, cats, title, plt):
    import numpy as np

    if cats is None:
        ax.text(0.5, 0.5, "n/a", ha="center", va="center")
        ax.set_title(title)
        ax.set_xticks([]); ax.set_yticks([])
        return
    cats = np.asarray(cats)
    uniq = sorted(set(cats))
    cmap = plt.get_cmap("tab20", max(len(uniq), 1))
    for j, c in enumerate(uniq):
        m = cats == c
        ax.scatter(coords[m, 0], coords[m, 1], s=5, color=cmap(j), label=str(c), alpha=0.7)
    ax.set_title(title)
    ax.set_xticks([]); ax.set_yticks([])
    if len(uniq) <= 12:
        ax.legend(markerscale=2, fontsize=7, loc="best", framealpha=0.6)


def _numeric(df):
    import numpy as np
    import pandas as pd

    if df is None or len(df) == 0:
        return pd.DataFrame()
    d = df.copy()
    d["value"] = pd.to_numeric(d["value"], errors="coerce")
    return d[~d["value"].isna()]


def _eco_legend(fig, plt):
    handles = [plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=v,
                          markersize=10, label=k) for k, v in _ECO_COLORS.items()]
    fig.legend(handles=handles, title="ecosystem", loc="upper right")


def _save(fig, path: Path, plt):
    fig.tight_layout()
    fig.savefig(path, dpi=120, bbox_inches="tight")
    plt.close(fig)
    log.info("Wrote %s", path)
    return path
