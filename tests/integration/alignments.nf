include { SUMMARIZE_ALIGNMENT_FALLBACKS } from '../../subworkflows/local/infer_gene_trees'
include { INFER_GENE_TREES as SPECIESTREE_GENE_FAMILIES } from '../../subworkflows/local/infer_gene_trees'
include { INFER_GENE_TREES as REMAINING_GENE_FAMILIES } from '../../subworkflows/local/infer_gene_trees'

workflow {
    families = Channel.fromPath("${params.fixtures}/*.fa", checkIfExists: true).map { fa ->
        tuple([og: fa.baseName, n_seq: fa.baseName.startsWith('Size') ? fa.baseName.substring(4).toInteger() : fa.countFasta()], fa, file("${params.fixtures}/${fa.baseName}.map.link"))
    }
    families.branch {
        species: it[0].og == 'OGbackbone'
        remaining: true
    }.set { tracks }
    SPECIESTREE_GENE_FAMILIES(tracks.species)
    REMAINING_GENE_FAMILIES(tracks.remaining)
    SUMMARIZE_ALIGNMENT_FALLBACKS(SPECIESTREE_GENE_FAMILIES.out.fallback_rows.mix(REMAINING_GENE_FAMILIES.out.fallback_rows))
}
