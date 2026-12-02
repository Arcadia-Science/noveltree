nextflow.enable.dsl=2
include { TIME_CALIBRATE_SPECIES_TREE } from '../../modules/local/time_calibrate_species_tree'

params.species_tree_cv = false

workflow {
    TIME_CALIBRATE_SPECIES_TREE(["time_calibrate_species_tree.R", "dating_bounds.R"].collect { file("${projectDir}/../../bin/zoogle/${it}") },
                                file(params.target), file(params.reference), params.method, 0.20, params.species_tree_cv)
}
