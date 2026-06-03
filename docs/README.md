<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# scBench documentation

| Doc | What's in it |
|-----|--------------|
| [architecture.md](architecture.md) | The full data contract: pipeline stages, standardized AnnData keys, the method/metric/dataset registry, the results schema, and the file-ownership map. **Start here to extend scBench.** |
| [metrics.md](metrics.md) | Every metric explained — what it measures, the formula/intuition, its range, how scBench orients it (higher = better), and the scib-vs-in-house source. |
| [bridging.md](bridging.md) | The Python↔R bridge: why subprocess + file handoff, the exact protocol, the `sceasy` conversion gotchas, and the `embedding.csv` handshake. |
| [what-it-measures.md](what-it-measures.md) | The honest scope-and-limitations: what a scBench ranking does and does not tell you. |

## Cookbook (worked, runnable recipes)

See [cookbook/](cookbook/):

1. [Benchmark integration methods on the pancreas dataset](cookbook/01-benchmark-pancreas.md)
2. [Add your own method in ~20 lines](cookbook/02-add-your-own-method.md)
3. [Add your own dataset](cookbook/03-add-your-own-dataset.md)
4. [Interpret the report](cookbook/04-interpret-the-report.md)
5. [Export results back to Scanpy & Seurat](cookbook/05-export-to-scanpy-and-seurat.md)
