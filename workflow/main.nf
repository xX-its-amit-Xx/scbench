#!/usr/bin/env nextflow
// SPDX-License-Identifier: GPL-3.0-or-later
//
// scBench pipeline. Each process is a thin wrapper over the `scbench` CLI, which
// implements every stage (see docs/architecture.md). scBench manages its own
// output tree under `output_dir` (from the config), so processes run in the
// project root and pass lightweight `val` signals to enforce ordering rather
// than staging large .h5ad files through channels. This keeps the DAG readable
// and lets `scbench` own resumable, content-addressed outputs on disk.
//
// Run:
//   nextflow run workflow/main.nf -profile test                       # synthetic smoke
//   nextflow run workflow/main.nf -profile docker --config configs/full.yaml
nextflow.enable.dsl = 2

import org.yaml.snakeyaml.Yaml

params.config      = "${projectDir}/../configs/smoke.yaml"
params.projectRoot = "${projectDir}/.."     // where data/ and results/ live
params.outdir      = null                    // optional; informational only

// --- Parse the declarative YAML config to build the work matrix -----------
def cfgFile = file(params.config)
if( !cfgFile.exists() ) { error "Config not found: ${params.config}" }
def cfg          = new Yaml().load(cfgFile.text)
def datasetNames = cfg.datasets.collect { it.name }
def methodNames  = cfg.methods as List
def rMethods     = ['seurat_cca', 'seurat_rpca', 'seurat_sct']

log.info """
=====================================================
 scBench pipeline
 config   : ${params.config}
 datasets : ${datasetNames.join(', ')}
 methods  : ${methodNames.join(', ')}
=====================================================
""".stripIndent()

// ==========================================================================
// Processes
// ==========================================================================

process PREPROCESS {
    tag "${ds}"
    label 'python'

    input:
    val ds

    output:
    val ds, emit: done

    script:
    """
    cd ${params.projectRoot}
    # The synthetic smoke dataset is generated, not downloaded.
    if [ "${ds}" = "smoke" ] && [ ! -f data/smoke.h5ad ]; then
        python scripts/make_smoke_data.py
    fi
    scbench preprocess -c ${params.config} --dataset ${ds}
    """

    stub:
    "echo stub preprocess ${ds}"
}

process INTEGRATE {
    tag "${ds}:${method}"
    label { method in rMethods ? 'r' : 'python' }

    input:
    tuple val(ds), val(method)

    output:
    tuple val(ds), val(method), emit: done

    script:
    """
    cd ${params.projectRoot}
    scbench run-method -c ${params.config} --dataset ${ds} --method ${method}
    """

    stub:
    "echo stub integrate ${ds}:${method}"
}

process SCORE {
    tag "${ds}:${method}"
    label 'python'

    input:
    tuple val(ds), val(method)

    output:
    val ds, emit: done

    script:
    """
    cd ${params.projectRoot}
    scbench run-metrics -c ${params.config} --dataset ${ds} --method ${method}
    """

    stub:
    "echo stub score ${ds}:${method}"
}

process AGGREGATE {
    label 'python'

    input:
    val ready          // collected signal: all SCORE tasks done

    output:
    val true, emit: done

    script:
    """
    cd ${params.projectRoot}
    scbench aggregate -c ${params.config}
    """

    stub:
    "echo stub aggregate"
}

process REPORT {
    label 'python'
    publishDir "${params.projectRoot}/${cfg.output_dir ?: 'results'}", mode: 'copy', overwrite: true, pattern: 'report.html'

    input:
    val ready

    output:
    path 'report.html', optional: true

    script:
    """
    cd ${params.projectRoot}
    scbench report -c ${params.config}
    # Surface the report next to the work dir too (best-effort).
    cp ${cfg.output_dir ?: 'results'}/report.html report.html 2>/dev/null || true
    """

    stub:
    "touch report.html"
}

// ==========================================================================
// Workflow wiring
// ==========================================================================

workflow {
    ds_ch = Channel.fromList(datasetNames)

    PREPROCESS(ds_ch)

    // Expand each preprocessed dataset across all methods.
    integrate_in = PREPROCESS.out.done.flatMap { ds ->
        methodNames.collect { m -> tuple(ds, m) }
    }
    INTEGRATE(integrate_in)
    SCORE(INTEGRATE.out.done)

    // Barrier: aggregate only after every score is written.
    AGGREGATE(SCORE.out.done.collect())
    REPORT(AGGREGATE.out.done)
}
