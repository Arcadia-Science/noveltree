nextflow.enable.dsl=2
include { DATE_GENE_FAMILY_TREES; successfullyDatedTrees } from '../../modules/local/date_gene_family_trees'

workflow {
    inputs = Channel.fromList(['one', 'none']).map { id ->
        tuple([og: id], file("${params.inputs}/${id}.nwk"), file("${params.inputs}/msa.fa"),
              file("${params.inputs}/species.nwk"))
    }
    scripts = ['date_gene_family_tree.R', 'dating_bounds.R'].collect {
        file("${projectDir}/../../bin/zoogle/${it}")
    }
    DATE_GENE_FAMILY_TREES(inputs, 0.2, params.bounds ? file(params.bounds) : [], scripts)
    successfullyDatedTrees(DATE_GENE_FAMILY_TREES.out.dated_gft, DATE_GENE_FAMILY_TREES.out.status).map { meta, tree -> meta.og }
        .collectFile(name: 'dated_ids', storeDir: params.outdir)
}
