nextflow.enable.dsl=2
include { TIME_CALIBRATE_SPECIES_TREE } from '../../modules/local/time_calibrate_species_tree'

workflow {
    TIME_CALIBRATE_SPECIES_TREE(file("${projectDir}/../../bin/zoogle/time_calibrate_species_tree.R"),
                                file(params.target), file(params.reference), params.method, 0.20)
}
