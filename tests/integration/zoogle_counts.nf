nextflow.enable.dsl=2
include { PROTEIN_PROPERTIES; withFamilyCounts; eligiblePropertyTables } from '../../modules/local/protein_properties'
include { DATE_GENE_FAMILY_TREES } from '../../modules/local/date_gene_family_trees'

workflow {
    families = Channel.fromList(['four', 'three', 'single'])
    PROTEIN_PROPERTIES(families.map { id ->
        tuple([og: id], file("${params.inputs}/original.fa"), file("${params.inputs}/${id}.msa"))
    })
    summaries = withFamilyCounts(PROTEIN_PROPERTIES.out.summary_stats)
    eligiblePropertyTables(summaries).map { meta, table -> meta.og }
        .collectFile(name: 'eligible', storeDir: params.outdir)
    inputs = summaries.filter { meta, table, sites, proteins, species -> meta.og == 'four' }
        .map { meta, table, sites, proteins, species ->
            tuple(meta, file("${params.inputs}/gf"), sites, file("${params.inputs}/species"))
        }
    scripts = ['date_gene_family_tree.R', 'dating_bounds.R'].collect { file("${projectDir}/../../bin/zoogle/${it}") }
    DATE_GENE_FAMILY_TREES(inputs, 0.2, [], scripts)
}
