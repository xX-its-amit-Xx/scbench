<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# What this benchmark does and does **not** measure

A benchmark is only useful if its scope is honest. Please read this before
quoting a scBench ranking.

## What it measures

scBench measures the **relative** trade-off, for each method, between

- **removing batch effects** (cells mixing across batches), and
- **preserving biological structure** (cell types staying distinct),

**under a single, fixed, shared preprocessing** (the same normalization, HVG
selection, and PCA for every method) on **the specific datasets and parameters
in your config**. Because preprocessing and clustering are held constant, the
differences you see are attributable to the integration step — which is exactly
what we want to compare.

## What it does **not** measure

- **Absolute biological correctness.** High ARI/NMI against the provided labels
  means "agrees with those labels", not "biologically true". The labels are
  themselves the output of someone's earlier analysis and are imperfect.
- **Generalization.** A ranking on pancreas need not hold on tumour or brain
  data. Integration performance is dataset- and batch-structure-dependent.
- **Robustness to hyperparameters.** Each method is run at one set of parameters
  (and one random seed unless you configure more). A method can look better or
  worse with different settings. scBench fixes the seed for reproducibility, not
  to claim seed-invariance.
- **Rare-population recovery.** Global metrics can look great while a small but
  important population is washed out. Inspect the UMAP grid and your markers.
- **Trajectory / lineage preservation.** scBench scores discrete cell-type
  structure, not continuous developmental trajectories.
- **Runtime / memory at scale.** Provenance captures per-step runtime and peak
  memory, but the metrics ranking says nothing about atlas-scale scalability
  unless you specifically compare those numbers.
- **Statistical significance.** A single run gives point estimates. For claims of
  "method A beats method B", run multiple seeds/subsamples and look at the spread.

## The single-number ranking is a simplification

The "overall" score collapses a genuine multi-objective trade-off
(`0.6·bio + 0.4·batch`) into one number. That weighting is a *choice*. If your
priority is maximal batch removal (e.g. merging many donors) or maximal
biological conservation (e.g. preserving subtle subtypes), weight accordingly —
or just read the batch-vs-bio trade-off plot and pick the corner you care about.
The `unintegrated` baseline is included precisely to anchor the
"high-bio / low-batch" corner so you can see how much each method actually moves.

## Responsible use

Treat a scBench report as a **screening tool and a reproducible starting point**,
not a verdict. Shortlist methods here, then validate the winner on *your*
biological questions: known marker genes, expected populations, downstream DE,
and (ideally) multiple seeds. scBench is designed to make that follow-up easy —
see the [export recipe](cookbook/05-export-to-scanpy-and-seurat.md) for feeding a
winning integration straight back into Scanpy or Seurat.

This framing follows the spirit of the scIB benchmark (Luecken et al., Nature
Methods 2022), which emphasizes that no single metric or method is universally
best.
