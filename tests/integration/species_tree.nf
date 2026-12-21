nextflow.enable.dsl=2
include { SPECIES_TREE } from '../../subworkflows/local/species_tree'
include { TREERECS_RECONCILIATION } from '../../subworkflows/local/treerecs_reconciliation'

workflow {
    dir = file(params.inputs)
    trees = Channel.fromPath("${dir}/OG*_iqt.newick").map { p -> tuple([og:p.name.tokenize('_')[0]], p) }
    maps = Channel.fromPath("${dir}/OG*_map.link").map { p -> tuple([og:p.name.tokenize('_')[0]], p) }
    ref = params.reference_time_tree ? file(params.reference_time_tree) : []
    // The SpeciesRax route needs the upstream family-selection audits.
    selection = params.speciesrax_selection ? Channel.value(file(params.speciesrax_selection)) : Channel.empty()
    coverage = params.speciesrax_coverage ? Channel.value(file(params.speciesrax_coverage)) : Channel.empty()
    SPECIES_TREE(Channel.value(['A','B','C','D']), trees, trees, maps, Channel.value(ref),
                 selection, coverage)
    if (!params.species_tree_only) {
        m = [og:'OG0000000']
        TREERECS_RECONCILIATION(SPECIES_TREE.out.tree, Channel.of(tuple(m,dir.resolve('supported'),85)),
            Channel.of(tuple(m,dir.resolve('qc'))), Channel.of(tuple(m,dir.resolve('OG0000000_map.link'))),
            Channel.of(tuple(m,dir.resolve('alignment'))))
    }
}
