//
// Zoogle: physicochemical properties, time calibration, dating, and phylo-distance analysis
//

include { eligiblePropertyTables } from '../../modules/local/protein_properties'
include { TIME_CALIBRATE_SPECIES_TREE } from '../../modules/local/time_calibrate_species_tree'
include { DATE_GENE_FAMILY_TREES; successfullyDatedTrees; datingInputs } from '../../modules/local/date_gene_family_trees'
include { ZOOGLE_ANALYSIS; ZOOGLE_ANALYSIS_BUNDLE; zoogleMemoryTier; zoogleStored } from '../../modules/local/zoogle_analysis'

workflow ZOOGLE {
    take:
    alignment_properties
    all_clean_msas         // [ val(meta), path(msa) ]
    reconcile_trees   // [ val(meta), path(tree) ]
    family_qc              // [meta, reconciliation-prep QC]
    species_tree        // path
    species_name_list      // value channel
    ref_species            // string value
    orthologs              // [ val(meta), path(tsv) ]
    paralogs               // [ val(meta), path(tsv) ]
    reference_tree         // same rooted chronogram used for SpeciesRax rooting

    main:
    if (params.dated_species_tree) {
        dated_species = species_tree
        age_bounds = Channel.value([])
    } else {
        TIME_CALIBRATE_SPECIES_TREE(["time_calibrate_species_tree.R", "dating_bounds.R"].collect { file("${moduleDir}/../../bin/zoogle/${it}") },
                                    species_tree, reference_tree, params.time_calibration_method, params.age_bracket, params.species_tree_cv)
        dated_species = TIME_CALIBRATE_SPECIES_TREE.out.calibrated_tree
        age_bounds = TIME_CALIBRATE_SPECIES_TREE.out.bounds.first()
    }

    //
    // DATE_GENE_FAMILY_TREES: time-calibrate gene family trees using
    // reconciliation-filtered (speciation-only) calibrations
    //
    ch_dating_input = datingInputs(reconcile_trees, family_qc, all_clean_msas)
        .combine(dated_species)

    DATE_GENE_FAMILY_TREES(ch_dating_input, params.age_bracket, age_bounds,
        ["date_gene_family_tree.R", "dating_bounds.R"].collect { file("${moduleDir}/../../bin/zoogle/${it}") })

    //
    // ZOOGLE_ANALYSIS: phylogenetic distance analysis with validation filter
    //
    ch_zoogle_input = successfullyDatedTrees(DATE_GENE_FAMILY_TREES.out.dated_gft, DATE_GENE_FAMILY_TREES.out.status)
        .join(eligiblePropertyTables(alignment_properties))

    // Combine relationship files per OG: [og, ortho_file, para_file]
    ch_relationships = orthologs
        .map { meta, f -> [meta.og, f] }
        .join(paralogs.map { meta, f -> [meta.og, f] })

    // Join relationship files with zoogle input by OG. Only the reference
    // analysis reads them, so without a reference species they are not staged.
    ch_zoogle_with_rels = ref_species == 'none'
        ? ch_zoogle_input.map { meta, tree, props -> [meta, tree, props, [], []] }
        : ch_zoogle_input
            .map { meta, tree, props -> [meta.og, meta, tree, props] }
            .join(ch_relationships)
            .map { og, meta, tree, props, ortho, para ->
                [meta, tree, props, ortho, para] }

    ZOOGLE_SCORING(ch_zoogle_with_rels, ref_species)

    emit:
    calibrated_tree = dated_species
}

//
// Score each family with Zoogle. By default every family is its own job. With
// --zoogle_bundle_size N above 1, families of up to --zoogle_bundle_max_proteins
// proteins are scored N at a time in one job, grouped by memory tier; larger
// families, and any family that fails inside a bundle, are scored on their own.
//
workflow ZOOGLE_SCORING {
    take:
    families     // [ val(meta), path(tree), path(props), path(orthologs), path(paralogs) ]
    ref_species  // string value

    main:
    def bundle_size = (params.zoogle_bundle_size ?: 1) as int
    if (bundle_size <= 1) {
        ZOOGLE_ANALYSIS(families, ref_species)
    } else {
        // Bundles publish instead of using storeDir, so skip families that are already scored the same way storeDir would.
        def routed = families
            .filter { meta, tree, props, orthologs, paralogs -> !zoogleStored(meta.og) }
            .branch { meta, tree, props, orthologs, paralogs ->
                bundled: ((meta.n_seq ?: 0) as long) <= ((params.zoogle_bundle_max_proteins ?: 1000) as long)
                alone: true
            }

        bundles = routed.bundled
            .map { meta, tree, props, orthologs, paralogs ->
                [zoogleMemoryTier((meta.n_seq ?: 0) as long), meta, tree, props, orthologs, paralogs] }
            .groupTuple(size: bundle_size, remainder: true)
            .map { tier, metas, trees, props, orthologs, paralogs ->
                ["${metas[0].og}+${metas.size() - 1}", metas, trees, props, orthologs.flatten(), paralogs.flatten()] }

        ZOOGLE_ANALYSIS_BUNDLE(bundles, ref_species)

        failed = ZOOGLE_ANALYSIS_BUNDLE.out.status.flatMap { bundle_id, status ->
            status.readLines().drop(1).collect { it.split('\t') }.findAll { it[1] != '0' }.collect { [it[0]] }
        }
        rescored = routed.bundled
            .map { meta, tree, props, orthologs, paralogs -> [meta.og, meta, tree, props, orthologs, paralogs] }
            .join(failed)
            .map { og, meta, tree, props, orthologs, paralogs -> [meta, tree, props, orthologs, paralogs] }

        ZOOGLE_ANALYSIS(routed.alone.mix(rescored), ref_species)
    }
}
