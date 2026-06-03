<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Metrics

scBench scores each integrated result on two axes:

- **Batch correction** — did the method remove technical/batch structure so that
  cells mix across batches?
- **Bio conservation** — did it preserve real biology so that cell types stay
  distinct?

These pull in opposite directions; the whole point of the benchmark is to see
where each method lands on that trade-off. Every metric below is
**orientation-normalized so that higher is always better**, and any flip applied
to achieve that is stated explicitly. Implementations prefer
[`scib`](https://github.com/theislab/scib) (the community standard from
Luecken et al. 2022); each scib-backed metric has a transparent in-house fallback
that runs only when scib is unavailable.

All metrics are computed on the standardized slots written by the pipeline
(`obsm["X_emb"]`, `obs["scbench_clusters"]`); see
[architecture.md](architecture.md) §3 and `scbench/metrics.py`.

## Overall score

```
overall = 0.6 · mean(bio-conservation metrics) + 0.4 · mean(batch-correction metrics)
```

This is the scIB weighting (bio is weighted slightly higher because erasing
biology to win at batch mixing is the worse failure). The weights live in
`scbench/constants.py` (`BIO_WEIGHT`, `BATCH_WEIGHT`) — change them if your use
case weights the trade-off differently. NaN metric values are dropped before
averaging.

---

## Bio-conservation metrics

### `ari` — Adjusted Rand Index
Agreement between the integrated **clustering** (`scbench_clusters`, Leiden on the
integrated embedding) and the ground-truth **cell-type labels**, corrected for
chance. Range ≈ [0, 1] (can go slightly negative). Source: scikit-learn
`adjusted_rand_score`. Higher = clustering recovers the known cell types.

### `nmi` — Normalized Mutual Information
Information shared between clustering and labels, normalized to [0, 1]. Source:
scikit-learn `normalized_mutual_info_score`. Complements ARI (NMI is more
forgiving of splitting a type into sub-clusters).

### `silhouette` — Average Silhouette Width (on labels)
How well-separated the cell types are **in the integrated embedding**: each
cell's distance to its own type vs the nearest other type. scib returns it
already rescaled to [0, 1]; the fallback uses sklearn `silhouette_score` rescaled
as `(s + 1) / 2`. This is the one metric that needs coordinate embeddings, so it
returns **NaN for graph-only methods** (BBKNN), whose correction lives in the
graph, not the coordinates.

### `clisi` — Cell-type Local Inverse Simpson's Index
Are a cell's neighbours mostly the **same cell type**? The Local Inverse
Simpson's Index (Korsunsky et al. 2019, *Harmony*) is the effective number of
labels in a neighbourhood. For cLISI we want this *low* (pure neighbourhoods), so
scBench reports it oriented as **higher = better** (scib's `clisi_graph` already
does this; the in-house fallback reports `1 − (LISI−1)/(L−1)`).

---

## Batch-correction metrics

### `ilisi` — Integration Local Inverse Simpson's Index
Same LISI machinery, but over **batch** labels: a well-mixed neighbourhood
contains many batches, so iLISI should be *high*. Reported normalized to [0, 1]
(scib's `ilisi_graph`; fallback `(LISI−1)/(B−1)`). Higher = better mixing.

### `kbet` — k-nearest-neighbour Batch Effect Test
Büttner et al. (2019). For a sample of cells, compare the **batch composition of
each cell's neighbourhood** to the global batch composition with a χ² test; a
cell is "rejected" if its neighbourhood is significantly skewed. scBench reports
**`1 − rejection_rate`** so higher = better mixing. The in-house fallback
implements exactly this χ² test (documented in `scbench/metrics.py`) when scib's
kBET (which can require the original R implementation) is unavailable.

### `graph_connectivity`
For each cell type, what fraction of its cells fall in the **largest connected
component** of that type's kNN subgraph — i.e. are same-type cells from different
batches actually joined up after integration? Averaged over types, range [0, 1].
Source: scib `graph_connectivity`; in-house fallback uses connected components on
the kNN graph.

---

## A note on graph-only methods

BBKNN corrects the neighbour **graph**, not an embedding. scBench flags it
(`uns["scbench_run"]["graph_only"] = True`) and:

- copies the baseline PCA into `X_emb` only so a UMAP can be drawn,
- skips coordinate-embedding metrics (`silhouette`) → NaN,
- still computes the graph-based metrics (LISI, kBET, connectivity, ARI, NMI),
  which legitimately use the corrected graph / resulting clustering.

## References (cite as appropriate)

- Luecken et al., *Benchmarking atlas-level data integration in single-cell
  genomics*, Nature Methods 2022 (scIB).
- Korsunsky et al., *Fast, sensitive and accurate integration of single-cell data
  with Harmony*, Nature Methods 2019 (LISI).
- Büttner et al., *A test metric for assessing single-cell RNA-seq batch
  correction*, Nature Methods 2019 (kBET).
