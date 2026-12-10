workflow RECONCILIATION_SUMMARIES {
    take:
    duplication_count
    loss_count
    speciation_count

    main:
    // Sort by the family filenames so comparisons never need S3 file metadata.
    duplication_count
        .collectFile(name: 'duplication_count_per_species_per_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true, sort: { path -> path.name })
    loss_count
        .collectFile(name: 'loss_count_per_per_species_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true, sort: { path -> path.name })
    speciation_count
        .collectFile(name: 'speciation_count_per_species_per_gene_family.tsv',
                     storeDir: "${params.outdir}/gene_family_evolution", keepHeader: true, sort: { path -> path.name })
}
