include { LABEL_SPECIES_TREE; RECONCILE_FAMILY } from '../../modules/local/treerecs'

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
    inputs = scored_families.join(maps, failOnMismatch: true, failOnDuplicate: true)
        .join(retained, failOnMismatch: true, failOnDuplicate: true)
        .join(alignments, failOnMismatch: true, failOnDuplicate: true)
        .combine(species)
    RECONCILE_FAMILY(inputs)
    RECONCILE_FAMILY.out.manifest
        .collectFile(name: 'family_manifest.tsv', storeDir: "${params.outdir}/reconciliations/treerecs", keepHeader: true, sort: { path -> path.name })

    emit:
    duplication_count = RECONCILE_FAMILY.out.duplication_count
    loss_count = RECONCILE_FAMILY.out.loss_count
    speciation_count = RECONCILE_FAMILY.out.speciation_count
    orthologs = RECONCILE_FAMILY.out.orthologs
    paralogs = RECONCILE_FAMILY.out.paralogs
    counts = RECONCILE_FAMILY.out.totals
    species_counts = RECONCILE_FAMILY.out.species_counts
    coverage = RECONCILE_FAMILY.out.coverage
    nhx = RECONCILE_FAMILY.out.nhx
    trees = RECONCILE_FAMILY.out.trees
    labeled_species = species
}
