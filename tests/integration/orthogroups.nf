nextflow.enable.dsl=2
include { INFER_ORTHOGROUPS } from '../../subworkflows/local/infer_orthogroups'

workflow {
    inputs = file(params.inputs)
    proteomes = Channel.fromPath("${inputs}/*.fa").map { fasta -> tuple([id: fasta.simpleName], fasta) }
    maps = Channel.fromPath("${inputs}/*.protein_map.tsv").collect()
    INFER_ORTHOGROUPS(proteomes, proteomes.collect { it[1] }, [1.5], inputs.resolve('samples.csv'), maps)
}
