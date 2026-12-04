nextflow.enable.dsl=2
include { PROTEIN_PROPERTIES; eligiblePropertyTables } from '../../modules/local/protein_properties'
include { PREPARE_RECONCILIATION_TREE } from '../../modules/local/prepare_reconciliation_tree'
include { DATE_GENE_FAMILY_TREES; datingInputs } from '../../modules/local/date_gene_family_trees'

workflow {
    families = Channel.fromList(['four', 'three', 'single'])
    PROTEIN_PROPERTIES(families.map { id ->
        tuple([og: id], file("${params.inputs}/original.fa"), file("${params.inputs}/${id}.msa"))
    })
    eligiblePropertyTables(PROTEIN_PROPERTIES.out.summary_stats).map { meta, table -> meta.og }
        .collectFile(name: 'eligible', storeDir: params.outdir)
    datedFamilies = Channel.fromList(['four', 'withoutProperties']).map { id -> [og: id] }
    msas = datedFamilies.map { meta -> tuple(meta, file("${params.inputs}/four.msa")) }
    PREPARE_RECONCILIATION_TREE(msas.map { meta, msa ->
        tuple(meta, file("${params.inputs}/supported.nwk"), file("${params.inputs}/map.link"), msa)
    })
    trees = datedFamilies.map { meta -> tuple(meta, file("${params.inputs}/gf")) }
    inputs = datingInputs(trees, PREPARE_RECONCILIATION_TREE.out.qc, msas)
        .combine(Channel.value(file("${params.inputs}/species")))
    scripts = ['date_gene_family_tree.R', 'dating_bounds.R'].collect { file("${projectDir}/../../bin/zoogle/${it}") }
    DATE_GENE_FAMILY_TREES(inputs, 0.2, [], scripts)
}
