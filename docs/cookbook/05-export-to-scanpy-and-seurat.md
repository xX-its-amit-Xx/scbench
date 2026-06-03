<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# 5. Export results back to Scanpy & Seurat (bonus)

scBench isn't a dead end: the winning integration is a normal embedding you can
push straight into a real analysis workflow. Each
`results/<dataset>/<method>/integrated.h5ad` already contains the integrated
embedding in `obsm["X_emb"]` (and a UMAP + Leiden clusters).

Below, assume `harmony` won on the pancreas dataset; substitute your winner.

## A. Back into a Scanpy workflow

Use the scBench embedding as the representation for neighbours / UMAP / Leiden /
DE — i.e. continue your standard Scanpy analysis on the *integrated* space:

```python
import scanpy as sc

ad = sc.read_h5ad("results/pancreas/harmony/integrated.h5ad")

# Promote the scBench embedding to a clearly-named slot and build the graph on it.
ad.obsm["X_scbench"] = ad.obsm["X_emb"].copy()
sc.pp.neighbors(ad, use_rep="X_scbench", n_neighbors=15)
sc.tl.umap(ad)
sc.tl.leiden(ad, resolution=1.0, key_added="clusters")

# Now do real downstream work on the integrated representation:
sc.tl.rank_genes_groups(ad, "clusters", method="wilcoxon")
sc.pl.umap(ad, color=["clusters", "tech", "celltype"])   # batch should be mixed
ad.write_h5ad("pancreas_integrated_for_analysis.h5ad")
```

If you only want the embedding matrix (e.g. to attach to a *different* AnnData
with the same cells), it's just:

```python
import numpy as np
emb = ad.obsm["X_emb"]                      # (n_cells, n_dims), rows = ad.obs_names
np.savetxt("harmony_embedding.tsv", emb, delimiter="\t")
```

## B. Into a Seurat object

Convert the integrated `.h5ad` to a Seurat object and attach the scBench
embedding as a `DimReduc`, so it's usable as `reduction = "scbench"` everywhere in
Seurat (`RunUMAP`, `FindNeighbors`, `DimPlot`, …):

```r
library(Seurat)
library(sceasy)

# .h5ad -> Seurat (see docs/bridging.md for conversion notes)
obj <- sceasy::convertFormat("results/pancreas/harmony/integrated.h5ad",
                             from = "anndata", to = "seurat")

# Pull the scBench embedding out of the AnnData obsm. Depending on the sceasy
# version it arrives under obj@reductions or as a meta column; the robust path is
# to read it straight from the .h5ad and build the DimReduc explicitly:
library(anndata)
ad  <- anndata::read_h5ad("results/pancreas/harmony/integrated.h5ad")
emb <- ad$obsm[["X_emb"]]
rownames(emb) <- ad$obs_names
colnames(emb) <- paste0("scbench_", seq_len(ncol(emb)))

obj[["scbench"]] <- CreateDimReducObject(embeddings = emb[colnames(obj), ],
                                         key = "scbench_", assay = DefaultAssay(obj))

# Use it like any other reduction:
obj <- RunUMAP(obj, reduction = "scbench", dims = 1:ncol(emb))
obj <- FindNeighbors(obj, reduction = "scbench", dims = 1:ncol(emb))
DimPlot(obj, group.by = "batch")            # batches should be intermingled
saveRDS(obj, "pancreas_integrated.rds")
```

## Why this matters

The benchmark picks a method *and hands you its output in a usable form*. You
don't re-run the integration — you take scBench's reproducible embedding and
continue in whichever ecosystem your lab works in. That makes scBench a front
door to analysis, not a separate silo.

> Reminder: a good benchmark score is a reason to *try* a method on your data,
> not proof it's correct. Validate the integration against known biology — see
> [what-it-measures.md](../what-it-measures.md).
