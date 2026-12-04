workflow RECONCILIATION_SUMMARIES {
    take:
    duplication_count
    loss_count
    speciation_count

    main:
    // Merge per-OG phylo profile outputs.
    // collectFile() concatenates TSVs natively in Nextflow, avoiding the need
    // to stage hundreds/thousands of small files from S3 into a single process.
    duplication_count
        .collectFile(name: 'duplication_count_per_species_per_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true)
    loss_count
        .collectFile(name: 'loss_count_per_per_species_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true)
    speciation_count
        .collectFile(name: 'speciation_count_per_species_per_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true)
}
