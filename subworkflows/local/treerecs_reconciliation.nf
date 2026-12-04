include { LABEL_SPECIES_TREE; TREERECS; RECONCILIATION_PRODUCTS; REFIT_RECONCILED_LENGTHS; FINALIZE_RECONCILIATION } from '../../modules/local/treerecs'

workflow TREERECS_RECONCILIATION {
    take:
    rooted_tree
    scored_families
    family_qc
    maps
    alignments

    main:
    LABEL_SPECIES_TREE(rooted_tree)
    species = LABEL_SPECIES_TREE.out.tree
    retained = family_qc.map { meta, qc ->
        def (header, row) = qc.readLines()
        def record = [header.split('\t'), row.split('\t')].transpose().collectEntries()
        tuple(meta, record.leaves as int)
    }
    TREERECS(scored_families.join(maps, failOnMismatch: true, failOnDuplicate: true).join(retained, failOnMismatch: true, failOnDuplicate: true).combine(species))
    RECONCILIATION_PRODUCTS(TREERECS.out.reconciliation.join(maps, failOnMismatch: true, failOnDuplicate: true).join(alignments, failOnMismatch: true, failOnDuplicate: true).combine(species))
    // Families without a history intentionally have no topology to fit.
    REFIT_RECONCILED_LENGTHS(RECONCILIATION_PRODUCTS.out.observed.join(alignments))
    FINALIZE_RECONCILIATION(REFIT_RECONCILED_LENGTHS.out.fit.join(RECONCILIATION_PRODUCTS.out.nhx, failOnMismatch: true, failOnDuplicate: true))

    FINALIZE_RECONCILIATION.out.manifest.mix(RECONCILIATION_PRODUCTS.out.missing_manifest)
        .collectFile(name: 'family_manifest.tsv', storeDir: "${params.outdir}/reconciliations/treerecs", keepHeader: true)

    emit:
    duplication_count = RECONCILIATION_PRODUCTS.out.duplication_count
    loss_count = RECONCILIATION_PRODUCTS.out.loss_count
    speciation_count = RECONCILIATION_PRODUCTS.out.speciation_count
    orthologs = RECONCILIATION_PRODUCTS.out.orthologs
    paralogs = RECONCILIATION_PRODUCTS.out.paralogs
    counts = RECONCILIATION_PRODUCTS.out.totals
    species_counts = RECONCILIATION_PRODUCTS.out.species_counts
    coverage = RECONCILIATION_PRODUCTS.out.coverage
    nhx = RECONCILIATION_PRODUCTS.out.nhx
    trees = FINALIZE_RECONCILIATION.out.trees
    labeled_species = species
}
