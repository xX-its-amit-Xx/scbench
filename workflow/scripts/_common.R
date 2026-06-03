# SPDX-License-Identifier: GPL-3.0-or-later
#
# Shared helpers for the scBench R (Seurat) bridge scripts.
#
# These are sourced by seurat_cca.R / seurat_rpca.R / seurat_sct.R. They handle:
#   - CLI argument parsing (matching scbench/rbridge.py's argv),
#   - loading an .h5ad written by Python into a Seurat object (via sceasy),
#   - writing the integrated Seurat object back to .h5ad (via sceasy) AND an
#     explicit embedding.csv (the handshake the Python bridge relies on).
#
# Conversion notes / gotchas (see docs/bridging.md):
#   * sceasy::convertFormat(from="anndata", to="seurat") uses reticulate+anndata
#     under the hood. The AnnData .X (log-normalized) lands in the Seurat "data"
#     slot and (where present) layers["counts"] in the "counts" slot. We re-derive
#     normalization explicitly per method to avoid depending on which slot is set.
#   * Cell/gene names may be sanitized (e.g. underscores -> dashes) by Seurat.
#     We therefore key the embedding.csv on the *Seurat* cell names and let the
#     Python side reindex to the original obs_names; sceasy preserves them.
#   * cell-type labels arrive as a column in meta.data named by --label-key.

suppressPackageStartupMessages({
  library(jsonlite)
})

# ---- CLI parsing ---------------------------------------------------------

parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  # Minimal --flag value parser (avoids a hard optparse dependency).
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (startsWith(key, "--")) {
      name <- gsub("^--", "", key)
      name <- gsub("-", "_", name)
      val <- if (i + 1 <= length(args)) args[[i + 1]] else NA
      out[[name]] <- val
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
  required <- c("input", "output", "params", "batch_key", "label_key")
  missing <- setdiff(required, names(out))
  if (length(missing) > 0) {
    stop(sprintf("Missing required args: %s", paste(missing, collapse = ", ")))
  }
  if (is.null(out$seed)) out$seed <- "0"
  out
}

read_params <- function(path) {
  p <- jsonlite::fromJSON(path, simplifyVector = TRUE)
  if (is.null(p$params)) p$params <- list()
  p
}

# Pin reticulate to the conda environment's own Python (which has `anndata`).
# Without this, reticulate auto-discovery can latch onto an unrelated interpreter
# -- e.g. it detects the repo's pyproject.toml and tries a Poetry venv -- which
# lacks anndata and breaks sceasy's AnnData<->Seurat conversion.
configure_reticulate <- function() {
  py <- Sys.getenv("RETICULATE_PYTHON", "")
  if (!nzchar(py)) {
    prefix <- Sys.getenv("CONDA_PREFIX", "")
    if (nzchar(prefix)) {
      cand <- if (.Platform$OS.type == "windows") file.path(prefix, "python.exe")
              else file.path(prefix, "bin", "python")
      if (file.exists(cand)) py <- cand
    }
  }
  if (nzchar(py) && file.exists(py)) {
    Sys.setenv(RETICULATE_PYTHON = py)
    suppressWarnings(try(reticulate::use_python(py, required = TRUE), silent = TRUE))
    message("[scbench-R] reticulate python: ", py)
  }
  if (!reticulate::py_module_available("anndata")) {
    stop("reticulate cannot find the Python 'anndata' module. Set RETICULATE_PYTHON ",
         "to a Python that has anndata (the scbench conda env provides it).")
  }
}

# ---- h5ad <-> Seurat -----------------------------------------------------

load_h5ad_to_seurat <- function(path) {
  suppressPackageStartupMessages(library(sceasy))
  suppressPackageStartupMessages(library(Seurat))
  message("[scbench-R] Converting AnnData -> Seurat: ", path)
  obj <- sceasy::convertFormat(path, from = "anndata", to = "seurat")
  # Rebuild a clean Seurat object from the counts matrix + cell metadata. This
  # avoids "meta.features must have the same features as data" validity errors
  # that arise when sceasy sanitizes feature names (underscores -> dashes) but
  # leaves the assay's meta.features keyed on the original names. The Python side
  # sends RAW counts as .X, so the counts slot holds counts here.
  counts <- tryCatch(SeuratObject::LayerData(obj, layer = "counts"),
                     error = function(e) NULL)
  if (is.null(counts) || nrow(counts) == 0 || sum(counts) == 0) {
    counts <- SeuratObject::LayerData(obj, layer = "data")
  }
  clean <- CreateSeuratObject(counts = counts, meta.data = obj@meta.data)
  clean
}

# Split a Seurat object into a list by the batch metadata column.
split_by_batch <- function(obj, batch_key) {
  if (!batch_key %in% colnames(obj@meta.data)) {
    stop(sprintf("batch_key '%s' not found in meta.data columns: %s",
                 batch_key, paste(colnames(obj@meta.data), collapse = ", ")))
  }
  Seurat::SplitObject(obj, split.by = batch_key)
}

# Write ONLY the integrated cell embedding as a CSV (rows = cell barcodes, cols =
# dims). scbench/rbridge.py merges this into the original AnnData's obsm['X_emb'].
# We deliberately do NOT convert the whole Seurat object back to .h5ad: sceasy's
# seurat->anndata path calls the defunct GetAssayData(slot=) on SeuratObject 5,
# and we don't need the expression matrix back (the Python side already has it).
write_embedding <- function(obj, reduction_name, out_csv) {
  suppressPackageStartupMessages(library(Seurat))
  emb <- Seurat::Embeddings(obj, reduction = reduction_name)
  # First column becomes the index (cell barcode) when read back with index_col=0.
  df <- data.frame(emb, check.names = FALSE)
  utils::write.csv(df, file = out_csv, row.names = TRUE)
  message("[scbench-R] Wrote embedding (", nrow(emb), " x ", ncol(emb), "): ", out_csv)
  invisible(out_csv)
}

# Convenience: end-to-end run wrapper used by each method script. `integrate_fn`
# takes (batch_list, params, label_key) and returns an integrated Seurat object
# whose DefaultAssay + a "pca" reduction hold the integrated embedding.
run_bridge <- function(integrate_fn) {
  args <- parse_args()
  p <- read_params(args$params)
  seed <- as.integer(args$seed)
  set.seed(seed)
  message("[scbench-R] seed=", seed, " batch_key=", args$batch_key,
          " label_key=", args$label_key)

  configure_reticulate()
  obj <- load_h5ad_to_seurat(args$input)
  batches <- split_by_batch(obj, args$batch_key)
  integrated <- integrate_fn(batches, p$params, args$label_key)
  out_csv <- file.path(dirname(args$output), "embedding.csv")
  write_embedding(integrated, reduction_name = "pca", out_csv = out_csv)
  message("[scbench-R] Done.")
}
