# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate a small, deterministic synthetic scRNA-seq dataset for smoke tests.

No network required. The dataset has genuine structure so the benchmark is
non-trivial and the metrics are non-degenerate:

  * 5 cell types, each with its own up-regulated marker gene programme
    (so cell types are separable -> bio-conservation metrics have signal),
  * 3 batches, each with a multiplicative library-size factor and a per-gene
    additive/multiplicative shift (so there is a real batch effect to correct
    -> the unintegrated baseline should mix batches poorly).

Counts are integers (raw counts in ``.X``). The batch column is ``"batch"`` and
the cell-type column is ``"cell_type"`` -- these MUST match ``configs/smoke.yaml``.

Usage::

    python scripts/make_smoke_data.py --out data/smoke.h5ad --seed 0
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def make_adata(n_cells: int = 800, n_genes: int = 500, n_types: int = 5,
               n_batches: int = 3, seed: int = 0):
    import anndata as ad
    import pandas as pd
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(seed)

    # Assign cells to types and batches.
    cell_type = rng.integers(0, n_types, size=n_cells)
    batch = rng.integers(0, n_batches, size=n_cells)

    # Each cell type up-regulates a contiguous block of marker genes.
    block = n_genes // n_types
    base = rng.uniform(0.2, 0.6, size=n_genes)           # baseline expression
    type_programs = np.tile(base, (n_types, 1))
    for t in range(n_types):
        lo, hi = t * block, (t + 1) * block
        type_programs[t, lo:hi] += rng.uniform(2.0, 4.0, size=hi - lo)  # markers

    # Per-batch effects: library-size factor + per-gene multiplicative shift.
    batch_lib = rng.uniform(0.7, 1.4, size=n_batches)
    batch_gene = rng.uniform(0.5, 1.6, size=(n_batches, n_genes))

    rate = np.empty((n_cells, n_genes), dtype=float)
    for i in range(n_cells):
        mu = type_programs[cell_type[i]] * batch_gene[batch[i]] * batch_lib[batch[i]]
        rate[i] = mu
    counts = rng.poisson(rate).astype(np.float32)

    type_names = np.array([f"celltype_{i}" for i in range(n_types)])
    batch_names = np.array([f"batch_{i}" for i in range(n_batches)])
    obs = pd.DataFrame(
        {
            "cell_type": pd.Categorical(type_names[cell_type]),
            "batch": pd.Categorical(batch_names[batch]),
        },
        index=[f"cell_{i:04d}" for i in range(n_cells)],
    )
    var = pd.DataFrame(index=[f"gene_{j:04d}" for j in range(n_genes)])
    adata = ad.AnnData(X=csr_matrix(counts), obs=obs, var=var)
    adata.uns["scbench_synthetic"] = {"seed": seed, "n_types": n_types, "n_batches": n_batches}
    return adata


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="data/smoke.h5ad", help="Output .h5ad path")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-cells", type=int, default=800)
    ap.add_argument("--n-genes", type=int, default=500)
    args = ap.parse_args(argv)

    adata = make_adata(n_cells=args.n_cells, n_genes=args.n_genes, seed=args.seed)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(str(out))
    print(f"Wrote {out}  ({adata.n_obs} cells x {adata.n_vars} genes)")
    print(f"  obs columns: {list(adata.obs.columns)}  "
          f"(batch_key='batch', label_key='cell_type')")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
