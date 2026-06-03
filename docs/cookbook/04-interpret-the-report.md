<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# 4. Interpret the report

After a run you have `results/report.html` (self-contained) and
`results/results.csv` (the raw numbers). Here's how to read them.

## The tidy CSV

`results.csv` is **long/tidy**: one row per `dataset × method × metric`. Columns
(from `scbench.constants.RESULTS_COLUMNS`):

| column | meaning |
|--------|---------|
| `dataset`, `method`, `ecosystem` | what was run (`ecosystem` is `python` or `r`) |
| `metric`, `value` | the metric and its value, **already oriented so higher = better** |
| `metric_group` | `bio_conservation` or `batch_correction` |
| `runtime_s`, `peak_mem_mb` | wall-clock and peak memory of the *method* step |
| `status` | `ok` / `partial` / `failed` |

Slice it in pandas:

```python
import pandas as pd
df = pd.read_csv("results/results.csv")
df.pivot_table(index="method", columns="metric", values="value")   # wide view
```

## The ranking

The report's leaderboard sorts methods by the **overall** score:

```
overall = 0.6 · mean(bio-conservation) + 0.4 · mean(batch-correction)
```

The rank-1 method per dataset is highlighted. Remember the weighting is a
*choice* — see below for reading the trade-off directly.

## The batch-vs-bio trade-off plot (`batch_vs_bio.png`)

This is the most informative single figure:

- **x-axis = batch correction**, **y-axis = bio conservation**. **Top-right is
  best** (mixed batches *and* preserved cell types).
- The **`unintegrated` baseline** sits **top-left** (high bio, low batch): it
  preserves biology trivially by doing nothing. How far a method moves *right*
  of it, without falling *down*, is its real value-add.
- Points are colored by **ecosystem**, so you can see whether the Python or R
  methods win on *your* data.

Choose by your priority: merging many donors → favour the x-axis; resolving
subtle subtypes → favour the y-axis.

## The UMAP grid (`umap_grid.png`)

One row per method, two panels: colored by **cell type** and by **batch**.

- **Good batch mixing**: in the *batch*-colored panel, colors are intermlingled
  (no batch forms its own island).
- **Good bio conservation**: in the *cell-type*-colored panel, types form
  distinct, coherent clusters.
- A method that mixes batches by **collapsing cell types together** is
  over-correcting — you'll see it here even when a single metric looks fine.

## The per-metric tables and bar/box plots

`metric_bars.png` / `metric_box.png` and the per-metric table let you see *which*
axis a method wins on. A `—` (NaN) means the metric wasn't applicable — e.g.
`silhouette` for the graph-only `bbknn`.

## Choosing a method

1. Shortlist from the trade-off plot's top-right.
2. Confirm visually in the UMAP grid that cell types survive.
3. Check `runtime_s` / `peak_mem_mb` if scale matters.
4. **Validate** the shortlisted winner on your biology — don't stop at the score.
   See [recipe 5](05-export-to-scanpy-and-seurat.md) to push it into a real
   workflow, and [what-it-measures.md](../what-it-measures.md) for why the ranking
   is a starting point, not a verdict.
