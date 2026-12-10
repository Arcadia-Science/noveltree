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
    products = RECONCILE_FAMILY.out.family_files.flatMap { meta, files ->
        files.collect { tuple(meta, it) }
    }.branch { meta, product ->
        counts:         product.name == "${meta.og}_eventCounts.txt"
        species_counts: product.name == "${meta.og}_speciesEventCounts.txt"
        coverage:       product.name == "${meta.og}_perSpeciesCoverage.txt"
        nhx:            product.name == "${meta.og}_reconciliated.nhx"
        trees:          product.name == "${meta.og}_reconciled_gft.newick"
    }
    RECONCILE_FAMILY.out.manifest
        .collectFile(name: 'family_manifest.tsv', storeDir: "${params.outdir}/reconciliations/treerecs", keepHeader: true, sort: { path -> path.name })
    pairs = RECONCILE_FAMILY.out.pair_files.flatMap { meta, files ->
        files.collect { tuple(meta, it) }
    }.branch { meta, product ->
        orthologs: product.name == "${meta.og}_orthologs.tsv.gz"
        paralogs:  product.name == "${meta.og}_paralogs.tsv.gz"
    }

    emit:
    duplication_count = RECONCILE_FAMILY.out.duplication_count
    loss_count = RECONCILE_FAMILY.out.loss_count
    speciation_count = RECONCILE_FAMILY.out.speciation_count
    orthologs = pairs.orthologs
    paralogs = pairs.paralogs
    counts = products.counts
    species_counts = products.species_counts
    coverage = products.coverage
    nhx = products.nhx
    trees = products.trees
    labeled_species = species
}
