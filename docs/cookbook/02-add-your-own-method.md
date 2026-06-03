<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# 2. Add your own method in ~20 lines

A method is just a function that turns a preprocessed AnnData into an integrated
embedding in `obsm["X_emb"]`, registered with `@register_method`. The pipeline
does neighbours / Leiden / UMAP / scoring uniformly afterwards, so your method
only has to produce the embedding.

## The contract

```python
def run(adata, *, batch_key, label_key, params, seed) -> AnnData:
    adata = adata.copy()
    adata.obsm["X_emb"] = ...    # your integrated embedding (n_cells × n_dims)
    return adata
```

(`X_emb` is `scbench.constants.EMB_KEY`; the baseline PCA is in
`adata.obsm["X_pca"]`, raw counts in `adata.layers["counts"]`.)

## A complete example (~20 lines)

Here's a real method — **Scanorama** integration — in a user module
`my_methods.py`:

```python
# my_methods.py
from scbench.constants import EMB_KEY, PCA_KEY
from scbench.registry import register_method


@register_method("scanorama", ecosystem="python",
                 description="Scanorama mutual-nearest-neighbour integration")
def run_scanorama(adata, *, batch_key, label_key, params, seed):
    import numpy as np
    import scanpy as sc
    import scanorama                       # pip install scanorama

    np.random.seed(seed)
    adata = adata.copy()
    # Split by batch, integrate, stitch the corrected embeddings back together.
    batches = [adata[adata.obs[batch_key] == b].copy()
               for b in adata.obs[batch_key].cat.categories]
    scanorama.integrate_scanpy(batches, dimred=params.get("dimred", 50))
    emb = np.zeros((adata.n_obs, batches[0].obsm["X_scanorama"].shape[1]))
    for b in batches:
        emb[adata.obs_names.get_indexer(b.obs_names)] = b.obsm["X_scanorama"]
    adata.obsm[EMB_KEY] = emb
    return adata
```

## Use it

1. **Make scBench import your module** so the decorator runs. Either import it
   before invoking the pipeline in Python:

   ```python
   import my_methods                       # registers "scanorama"
   from scbench.config import load_config
   from scbench import pipeline
   cfg = load_config("configs/smoke.yaml")
   pipeline.stage_integrate(cfg, "smoke", "scanorama")
   ```

   …or set `PYTHONSTARTUP` / a small wrapper that does `import my_methods` before
   calling the `scbench` CLI. (For a permanent built-in, add it to
   `scbench/methods/` and reference it in `scbench.registry.load_plugins`.)

2. **Add the name to your config's `methods:` list:**

   ```yaml
   methods: [unintegrated, harmony, scanorama]
   params:
     scanorama: { dimred: 50 }
   ```

3. **Run** — your method now appears in `results.csv`, the ranking, the
   trade-off plot, and the UMAP grid alongside the built-ins:

   ```bash
   scbench list | grep scanorama          # confirm it registered
   scbench run -c configs/smoke.yaml --no-download
   ```

## Tips

- **Graph-only methods** (correct the kNN graph, not coordinates): pass
  `graph_only=True` to `@register_method`, set `uns["scbench_run"]["graph_only"]
  = True`, and copy `X_pca` into `X_emb` for plotting — see `run_bbknn` in
  `scbench/methods/python_methods.py`.
- **R methods**: wrap an `Rscript` via `scbench.rbridge.run_r_method` and register
  with `ecosystem="r"` — see `scbench/methods/r_methods.py`.
- Keep heavy imports **inside** the function so `import scbench` stays light.
