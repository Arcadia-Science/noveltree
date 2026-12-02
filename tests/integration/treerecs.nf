nextflow.enable.dsl=2
include { TREERECS_RECONCILIATION } from '../../subworkflows/local/treerecs_reconciliation'
include { RECONCILIATION_SUMMARIES } from '../../subworkflows/local/reconciliation_summaries'
workflow {
    meta = [og: 'OG1']
    inputs = file(params.inputs)
    TREERECS_RECONCILIATION(
        Channel.value(inputs.resolve('species')),
        Channel.of(tuple(meta, inputs.resolve('tree'), 85)),
        Channel.of(tuple(meta, inputs.resolve('qc'))),
        Channel.of(tuple(meta, inputs.resolve('mapping'))),
        Channel.of(tuple(meta, inputs.resolve('alignment')))
    )
    RECONCILIATION_SUMMARIES(TREERECS_RECONCILIATION.out.species_counts, TREERECS_RECONCILIATION.out.coverage,
        TREERECS_RECONCILIATION.out.nhx, TREERECS_RECONCILIATION.out.labeled_species)
}
