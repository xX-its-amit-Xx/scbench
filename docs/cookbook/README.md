<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# scBench cookbook

Worked, runnable recipes. Every command is real and matches the `scbench` CLI,
the configs, and the scripts in this repo.

| # | Recipe | You'll learn |
|---|--------|--------------|
| 1 | [Benchmark integration methods on the pancreas dataset](01-benchmark-pancreas.md) | run the full benchmark end-to-end and read the outputs |
| 2 | [Add your own method in ~20 lines](02-add-your-own-method.md) | the `@register_method` extension point |
| 3 | [Add your own dataset](03-add-your-own-dataset.md) | the `.h5ad` + config requirements |
| 4 | [Interpret the report](04-interpret-the-report.md) | the CSV, the trade-off plot, the UMAP grid |
| 5 | [Export results back to Scanpy & Seurat](05-export-to-scanpy-and-seurat.md) | plug a winning integration into real workflows |

## Prerequisites

Most recipes assume the Python environment is built and `scbench` is installed:

```bash
micromamba create -f envs/environment-python.yml   # or: pip install -e ".[full]"
```

The Seurat methods additionally need the R environment (see
[`envs/README.md`](../../envs/README.md)). **If you just want to try the flow
without any downloads**, every recipe has a synthetic-data variant using
`configs/smoke.yaml` — start there:

```bash
python scripts/make_smoke_data.py
scbench run -c configs/smoke.yaml --no-download
open results_smoke/report.html
```
