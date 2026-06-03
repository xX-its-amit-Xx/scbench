#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Seurat CCA anchor-based integration (Stuart & Butler et al. 2019).
#
# Called by scbench/rbridge.py as:
#   Rscript seurat_cca.R --input in.h5ad --output out.h5ad --params params.json \
#       --batch-key <key> --label-key <key> --seed <int>
#
# Honoured params: dims (default 30), nfeatures (default 2000).

suppressPackageStartupMessages({
  library(Seurat)
})

# Locate and source the shared helpers next to this script.
.this_dir <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) return(getwd())
  dirname(normalizePath(f))
}
source(file.path(.this_dir(), "_common.R"))

integrate_cca <- function(batches, params, label_key) {
  dims <- if (!is.null(params$dims)) as.integer(params$dims) else 30L
  nfeatures <- if (!is.null(params$nfeatures)) as.integer(params$nfeatures) else 2000L

  # Standard log-normalization + variable features per batch.
  batches <- lapply(batches, function(b) {
    b <- NormalizeData(b, verbose = FALSE)
    b <- FindVariableFeatures(b, selection.method = "vst",
                              nfeatures = nfeatures, verbose = FALSE)
    b
  })

  features <- SelectIntegrationFeatures(object.list = batches, nfeatures = nfeatures)
  # Anchors in shared CCA space, then integrate.
  anchors <- FindIntegrationAnchors(object.list = batches,
                                    anchor.features = features,
                                    reduction = "cca",
                                    dims = 1:dims, verbose = FALSE)
  integrated <- IntegrateData(anchorset = anchors, dims = 1:dims, verbose = FALSE)

  DefaultAssay(integrated) <- "integrated"
  integrated <- ScaleData(integrated, verbose = FALSE)
  integrated <- RunPCA(integrated, npcs = dims, verbose = FALSE)
  integrated
}

run_bridge(integrate_cca)
