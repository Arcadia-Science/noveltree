// Start after orthogroup inference with a dated species tree and matched family inputs.
include { INFER_GENE_TREES } from '../../subworkflows/local/infer_gene_trees'
include { TREERECS_RECONCILIATION } from '../../subworkflows/local/treerecs_reconciliation'
include { RECONCILIATION_SUMMARIES } from '../../subworkflows/local/reconciliation_summaries'
include { ZOOGLE } from '../../subworkflows/local/zoogle'

workflow {
    families = Channel.fromPath(params.family_manifest).splitCsv(header: true, sep: '\t').map { row ->
        tuple([og: row.family, n_seq: row.proteins as int, max_len: row.longest as int],
              file(row.fasta), file(row.mapping))
    }
    species = Channel.value(file(params.dated_species_tree))
    INFER_GENE_TREES(families)
    TREERECS_RECONCILIATION(species, INFER_GENE_TREES.out.treerecs_input,
        INFER_GENE_TREES.out.reconciliation_qc, INFER_GENE_TREES.out.map_link, INFER_GENE_TREES.out.cleaned_msas)
    RECONCILIATION_SUMMARIES(TREERECS_RECONCILIATION.out.duplication_count, TREERECS_RECONCILIATION.out.loss_count,
        TREERECS_RECONCILIATION.out.speciation_count)
    if (params.zoogle) {
        ZOOGLE(INFER_GENE_TREES.out.property_tables, INFER_GENE_TREES.out.cleaned_msas,
            TREERECS_RECONCILIATION.out.trees, INFER_GENE_TREES.out.reconciliation_qc, species, Channel.empty(),
            Channel.value('none'), TREERECS_RECONCILIATION.out.orthologs, TREERECS_RECONCILIATION.out.paralogs, Channel.empty())
    }
}
