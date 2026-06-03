<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# 3. Add your own dataset

scBench works on any dataset that provides raw counts plus a batch column and a
ground-truth cell-type column.

## Requirements

An `.h5ad` (AnnData) where:

- `adata.X` holds **raw counts** (integers). scBench's preprocessing normalizes,
  log-transforms, selects HVGs, and PCAs — and scVI/SCTransform need the raw
  counts (preserved in `layers["counts"]`).
- `adata.obs` has a **batch** column (e.g. donor / technology) and a
  **cell-type label** column (your ground truth).

Check your file:

```python
import anndata
ad = anndata.read_h5ad("data/mydata.h5ad")
print(ad.shape)
print(ad.obs.columns.tolist())     # find your batch + label column names
print(ad.X[:5, :5].todense() if hasattr(ad.X, "todense") else ad.X[:5, :5])
```

## Option A — a downloadable dataset (with checksum)

Add an entry to `configs/datasets.yaml` (or directly to your run config):

```yaml
datasets:
  - name: mydata
    url: "https://example.org/mydata.h5ad"
    md5: ""                      # leave empty the first time
    filename: mydata.h5ad
    batch_key: donor             # <-- your obs column
    label_key: cell_type         # <-- your obs column
    description: My cohort, 4 donors.
```

Download and capture the real checksum, then paste it back into `md5:`:

```bash
python scripts/download_data.py --dataset mydata
# prints:  md5 = ...   (paste this into the config)
```

## Option B — a local file (no URL)

Put the file at `data/mydata.h5ad` and leave `url: ""`. With no URL, the download
stage is a no-op and scBench reads the local file directly (verification is
skipped with a warning unless you also set `md5`). This is exactly how the
synthetic smoke dataset works — see `configs/smoke.yaml`.

```yaml
datasets:
  - name: mydata
    filename: mydata.h5ad
    url: ""
    md5: ""
    batch_key: donor
    label_key: cell_type
```

> Coming from a Scanpy AnnData or a 10x matrix already in memory? Just
> `adata.write_h5ad("data/mydata.h5ad")` after making sure `.X` is raw counts and
> the two `obs` columns exist.

## Run it

Add `mydata` to the `datasets:` list of a config (or make a one-dataset config)
and run:

```bash
scbench preprocess  -c configs/full.yaml --dataset mydata   # sanity-check one stage
scbench run         -c configs/full.yaml                    # or the whole thing
```

If preprocessing errors with `batch_key/label_key not found in adata.obs`, your
column names don't match the config — fix `batch_key`/`label_key`.

## Sanity tips

- Aim for a meaningful batch structure (≥2 batches) and ≥2 cell types, or the
  batch/bio metrics are degenerate.
- Very large datasets: start with the `unintegrated` + one method to estimate
  runtime, then scale out with Nextflow (`-profile docker`) which parallelizes the
  `dataset × method` matrix.
