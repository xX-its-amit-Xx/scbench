#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Seurat SCTransform-based integration (Hafemeister & Satija 2019).
#
# SCTransform replaces NormalizeData/ScaleData/FindVariableFeatures with a
# regularized negative-binomial model, then integration uses the SCT residuals.
# Same CLI/handshake as the other Seurat scripts.
#
# Honoured params: dims (default 30), nfeatures (default 3000).

suppressPackageStartupMessages({
  library(Seurat)
  library(sctransform)
})

.this_dir <- function() {
  a <- commandArgs(FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 0) return(getwd())
  dirname(normalizePath(f))
}
source(file.path(.this_dir(), "_common.R"))

integrate_sct <- function(batches, params, label_key) {
  dims <- if (!is.null(params$dims)) as.integer(params$dims) else 30L
  nfeatures <- if (!is.null(params$nfeatures)) as.integer(params$nfeatures) else 3000L

  # SCTransform each batch independently.
  batches <- lapply(batches, function(b) {
    SCTransform(b, verbose = FALSE)
  })

  features <- SelectIntegrationFeatures(object.list = batches, nfeatures = nfeatures)
  batches <- PrepSCTIntegration(object.list = batches, anchor.features = features,
                                verbose = FALSE)

  anchors <- FindIntegrationAnchors(object.list = batches,
                                    normalization.method = "SCT",
                                    anchor.features = features,
                                    dims = 1:dims, verbose = FALSE)
  integrated <- IntegrateData(anchorset = anchors, normalization.method = "SCT",
                              dims = 1:dims, verbose = FALSE)

  DefaultAssay(integrated) <- "integrated"
  # SCT integrated data is already scaled; go straight to PCA.
  integrated <- RunPCA(integrated, npcs = dims, verbose = FALSE)
  integrated
}

run_bridge(integrate_sct)
