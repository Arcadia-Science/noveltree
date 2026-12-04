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
    TREERECS_RECONCILIATION.out.orthologs.join(TREERECS_RECONCILIATION.out.paralogs, failOnMismatch: true).view { meta, orth, para ->
        "Pair tables ready for ${meta.og}: ${orth.name} and ${para.name}"
    }
    RECONCILIATION_SUMMARIES(TREERECS_RECONCILIATION.out.duplication_count,
        TREERECS_RECONCILIATION.out.loss_count,
        TREERECS_RECONCILIATION.out.speciation_count)
}
