#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Seurat RPCA anchor-based integration (reciprocal PCA).
#
# RPCA is faster and more conservative than CCA and scales to many/large
# batches: each batch is projected into the others' PCA space when finding
# anchors. Recommended for large atlases. Same CLI/handshake as seurat_cca.R.
#
# Honoured params: dims (default 30), nfeatures (default 2000).

suppressPackageStartupMessages({
  library(Seurat)
})

.this_dir <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) return(getwd())
  dirname(normalizePath(f))
}
source(file.path(.this_dir(), "_common.R"))

integrate_rpca <- function(batches, params, label_key) {
  dims <- if (!is.null(params$dims)) as.integer(params$dims) else 30L
  nfeatures <- if (!is.null(params$nfeatures)) as.integer(params$nfeatures) else 2000L

  batches <- lapply(batches, function(b) {
    b <- NormalizeData(b, verbose = FALSE)
    b <- FindVariableFeatures(b, selection.method = "vst",
                              nfeatures = nfeatures, verbose = FALSE)
    b
  })

  features <- SelectIntegrationFeatures(object.list = batches, nfeatures = nfeatures)
  # RPCA requires each batch scaled + PCA'd on the shared features first.
  batches <- lapply(batches, function(b) {
    b <- ScaleData(b, features = features, verbose = FALSE)
    b <- RunPCA(b, features = features, npcs = dims, verbose = FALSE)
    b
  })

  anchors <- FindIntegrationAnchors(object.list = batches,
                                    anchor.features = features,
                                    reduction = "rpca",
                                    dims = 1:dims, verbose = FALSE)
  integrated <- IntegrateData(anchorset = anchors, dims = 1:dims, verbose = FALSE)

  DefaultAssay(integrated) <- "integrated"
  integrated <- ScaleData(integrated, verbose = FALSE)
  integrated <- RunPCA(integrated, npcs = dims, verbose = FALSE)
  integrated
}

run_bridge(integrate_rpca)
