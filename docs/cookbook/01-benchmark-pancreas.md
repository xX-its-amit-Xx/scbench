<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# 1. Benchmark integration methods on the pancreas dataset

Goal: run all seven methods on the human **pancreas** integration task and read
the ranking. The pancreas dataset (scIB / Luecken 2022) has strong technology
batch structure, which makes it a classic integration benchmark.

> **No downloads yet?** Jump to [Try it now on synthetic data](#try-it-now-on-synthetic-data)
> at the bottom — same flow, no network, ~1 minute.

## Step 1 — get the data (and its checksum)

`configs/datasets.yaml` ships the dataset entry with an **empty** `md5` (we never
fabricate checksums). The download script fills it for you:

```bash
# Set the pancreas `url:` in configs/datasets.yaml first (see that file's comments),
# then download and print the real checksum:
python scripts/download_data.py --dataset pancreas
# -> [ok]   pancreas: data/pancreas.h5ad
#    md5 = a1b2c3...   (NO md5 in config — paste this in)
```

Paste the printed md5 into the `md5:` field of the pancreas entry in both
`configs/datasets.yaml` and `configs/full.yaml`. Subsequent runs now verify
integrity automatically.

Confirm the `obs` column names match the config (`batch_key: tech`,
`label_key: celltype`):

```bash
python -c "import anndata; print(anndata.read_h5ad('data/pancreas.h5ad').obs.columns.tolist())"
```

## Step 2 — run just the pancreas dataset

`configs/full.yaml` lists both pancreas and immune. To benchmark **only**
pancreas, make a copy with a single dataset, or run the stages directly. The
simplest path is a one-dataset config:

```bash
# Option A: edit a copy of full.yaml to keep only the `pancreas` dataset entry,
# then run everything in one process (needs the Python AND R envs available):
scbench run -c configs/full.yaml
```

```bash
# Option B: the reproducible, parallel path via Nextflow + Docker:
nextflow run workflow/main.nf -profile docker --config configs/full.yaml
```

Either way the stages are: `download → preprocess → integrate (×7 methods) →
score (×7 metrics) → aggregate → report`.

## Step 3 — the output tree

```
results/
├── pancreas/
│   ├── preprocessed.h5ad
│   ├── unintegrated/  integrated.h5ad  metrics.json
│   ├── harmony/       integrated.h5ad  metrics.json
│   ├── bbknn/         ...
│   ├── scvi/          ...
│   ├── seurat_cca/    ...
│   ├── seurat_rpca/   ...
│   └── seurat_sct/    ...
├── results.csv          # the tidy long table (one row per dataset×method×metric)
├── plots/
│   ├── overall_ranking.png
│   ├── batch_vs_bio.png
│   ├── metric_bars.png
│   ├── metric_box.png
│   └── umap_grid.png
└── report.html          # self-contained; open this
```

Open the report:

```bash
open results/report.html        # macOS;  xdg-open on Linux;  start on Windows
```

## Step 4 — what to expect

- **`unintegrated`** should score **high on bio-conservation** but **low on batch
  correction** — it anchors the "do nothing" corner of the trade-off plot.
- **`harmony`, `scvi`, and the Seurat methods** should pull toward the top-right
  (mixing batches while keeping cell types separable).
- **`bbknn`** is graph-only: its `silhouette` is reported as `—` (NaN) by design;
  judge it on iLISI/kBET/ARI/NMI instead.

The exact numbers depend on the dataset version, parameters, and seed — that's
why scBench reports them rather than hard-coding expectations. See
[recipe 4](04-interpret-the-report.md) for how to read them, and
[what-it-measures.md](../what-it-measures.md) for the caveats.

## Try it now on synthetic data

No downloads, ~1 minute, exercises the identical flow:

```bash
python scripts/make_smoke_data.py                 # data/smoke.h5ad
scbench run -c configs/smoke.yaml --no-download    # -> results_smoke/
open results_smoke/report.html
```

`configs/smoke.yaml` runs the Python methods (`unintegrated`, `harmony`, `bbknn`,
`scvi`) on an 800-cell synthetic dataset with 3 batches and 5 cell types.
