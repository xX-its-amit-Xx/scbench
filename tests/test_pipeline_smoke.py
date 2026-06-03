# SPDX-License-Identifier: GPL-3.0-or-later
"""End-to-end smoke through the real pipeline on a tiny synthetic dataset.

Marked ``heavy`` because the uniform clustering step needs scanpy + leidenalg.
Run with:  pytest -m heavy
"""
import math

import pytest

pytest.importorskip("scanpy")
pytest.importorskip("leidenalg")

from scbench import pipeline  # noqa: E402
from scbench.config import from_dict  # noqa: E402


pytestmark = pytest.mark.heavy


def _config(tmp_path):
    return from_dict({
        "output_dir": str(tmp_path / "out"),
        "data_dir": str(tmp_path / "data"),
        "seed": 0,
        "datasets": [
            {"name": "smoke", "filename": "smoke.h5ad", "url": "", "md5": "",
             "batch_key": "batch", "label_key": "cell_type"}
        ],
        "methods": ["unintegrated"],
        "metrics": ["ari", "nmi", "silhouette"],
        "preprocessing": {"n_top_genes": 200, "n_pcs": 15},
        "clustering": {"resolution": 1.0},
    })


def test_end_to_end_unintegrated(tmp_path):
    import scripts.make_smoke_data as msd  # noqa

    cfg = _config(tmp_path)
    # Generate the tiny dataset into the config's data dir.
    ad = msd.make_adata(n_cells=300, n_genes=300, seed=0)
    (tmp_path / "data").mkdir(parents=True, exist_ok=True)
    ad.write_h5ad(str(tmp_path / "data" / "smoke.h5ad"))

    pipeline.stage_preprocess(cfg, "smoke")
    pipeline.stage_integrate(cfg, "smoke", "unintegrated")
    pipeline.stage_score(cfg, "smoke", "unintegrated")
    results = pipeline.stage_aggregate(cfg)
    assert results.exists()

    import pandas as pd

    df = pd.read_csv(results)
    assert len(df) == 3  # 3 metrics
    assert set(df["metric"]) == {"ari", "nmi", "silhouette"}

    overall = pipeline.compute_overall_ranking(df)
    assert "overall" in overall.columns
    assert (overall["method"] == "unintegrated").all()
    # ARI should be a real number for a separable synthetic dataset.
    ari = df.loc[df["metric"] == "ari", "value"].iloc[0]
    assert not math.isnan(ari)
