nextflow.enable.dsl=2
include { INFER_ORTHOGROUPS } from '../../subworkflows/local/infer_orthogroups'

workflow {
    inputs = file(params.inputs)
    proteomes = Channel.fromPath("${params.inputs}/*.fa", checkIfExists: true).map { fasta ->
        def subset = fasta.simpleName == 'Alpha' ? 'no' : 'yes'
        tuple([id: fasta.simpleName, include_in_mcl_test: subset, has_uniprot_ids: 'yes'], fasta)
    }
    maps = Channel.fromPath("${params.inputs}/*.protein_map.tsv", checkIfExists: true).collect()
    inflation = params.test_run_mcl ? ['1.5', '2.0'] : ['1.5']
    INFER_ORTHOGROUPS(proteomes, proteomes.collect { it[1] }, inflation, inputs.resolve('samples.csv'), maps)
}
