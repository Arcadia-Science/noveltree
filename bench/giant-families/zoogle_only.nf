#!/usr/bin/env nextflow
/*
    Run only the Zoogle step on pinned per-family inputs from the 218-species
    plant run, so Zoogle's time and memory on large families can be measured
    without rerunning the stages before it. Uses the pipeline's own
    ZOOGLE_ANALYSIS module, container and resource rules unchanged.

        bench/run_bench.sh giant-families
*/
nextflow.enable.dsl = 2

params.families     = "${projectDir}/families.tsv"
params.inputs       = 's3://arcadia-noveltree/bench/inputs/giant-families'
// 'none' matches the plant run, which wrote no reference-specific outputs.
// Name a species (e.g. Arabidopsis-thaliana) to include the permutation tests.
params.ref_species  = 'none'
params.outdir       = null
params.max_memory   = '512.GB'
params.max_cpus     = 64
params.max_time     = '240.h'

include { ZOOGLE_ANALYSIS } from '../../modules/local/zoogle_analysis'

workflow {
    if (!params.outdir) error 'Set --outdir'
    def inputs = params.inputs.toString().replaceAll('/+$', '')
    families = Channel.fromPath(params.families)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def og = row.og
            def meta = [id: og, og: og, n_seq: row.n_seq as long]
            tuple(meta,
                file("${inputs}/${og}/${og}_dated.newick", checkIfExists: true),
                file("${inputs}/${og}/${og}_summary_statistics.csv", checkIfExists: true),
                file("${inputs}/${og}/${og}_orthologs.tsv", checkIfExists: true),
                file("${inputs}/${og}/${og}_paralogs.tsv", checkIfExists: true))
        }
    ZOOGLE_ANALYSIS(families, params.ref_species)
}
