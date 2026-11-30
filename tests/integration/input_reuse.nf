include { INPUT_CHECK } from '../../subworkflows/local/input_check'
include { PREPARE_INPUTS } from '../../subworkflows/local/prepare_inputs'
include { ORTHOFINDER_PREP } from '../../modules/local/orthofinder_prep'

workflow {
    INPUT_CHECK(file(params.input))
    PREPARE_INPUTS(INPUT_CHECK.out.remote_prots, INPUT_CHECK.out.local_prots)
    ORTHOFINDER_PREP(PREPARE_INPUTS.out.renamed_prots.collect { it[1] }, 'complete_dataset')
}
