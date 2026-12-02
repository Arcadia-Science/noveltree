//
// Zoogle: physicochemical properties, time calibration, dating, and phylo-distance analysis
//

include { PROTEIN_PROPERTIES          } from '../../modules/local/protein_properties'
include { TIME_CALIBRATE_SPECIES_TREE } from '../../modules/local/time_calibrate_species_tree'
include { DATE_GENE_FAMILY_TREES; successfullyDatedTrees } from '../../modules/local/date_gene_family_trees'
include { ZOOGLE_ANALYSIS             } from '../../modules/local/zoogle_analysis'

workflow ZOOGLE {
    take:
    spptree_fas            // [ val(meta), path(fasta) ]
    genetree_fas           // [ val(meta), path(fasta) ]
    all_clean_msas         // [ val(meta), path(msa) ]
    reconcile_trees   // [ val(meta), path(tree) ]
    species_tree        // path
    species_name_list      // value channel
    ref_species            // string value
    orthologs              // [ val(meta), path(tsv) ]
    paralogs               // [ val(meta), path(tsv) ]
    reference_tree         // same rooted chronogram used for SpeciesRax rooting

    main:
    //
    // PROTEIN_PROPERTIES: physicochemical properties and AA composition for all gene families
    //
    // Orthogroup routing also carries the authoritative mapping used by the
    // alignment/reconciliation path. Zoogle only needs the original FASTA.
    ch_all_og_original_fas = spptree_fas
        .concat(genetree_fas)
        .map { meta, fasta, family_map -> tuple(meta, fasta) }
    ch_physchem_input = ch_all_og_original_fas.join(all_clean_msas)
    PROTEIN_PROPERTIES(ch_physchem_input)

    //
    if (params.dated_species_tree) {
        dated_species = species_tree
        age_bounds = Channel.value([])
    } else {
        TIME_CALIBRATE_SPECIES_TREE(["time_calibrate_species_tree.R", "dating_bounds.R"].collect { file("${projectDir}/bin/zoogle/${it}") },
                                    species_tree, reference_tree, params.time_calibration_method, params.age_bracket, params.species_tree_cv)
        dated_species = TIME_CALIBRATE_SPECIES_TREE.out.calibrated_tree
        age_bounds = TIME_CALIBRATE_SPECIES_TREE.out.bounds.first()
    }

    //
    // DATE_GENE_FAMILY_TREES: time-calibrate gene family trees using
    // reconciliation-filtered (speciation-only) calibrations
    //
    ch_dating_input = reconcile_trees
        .join(all_clean_msas)
        .combine(dated_species)

    DATE_GENE_FAMILY_TREES(ch_dating_input, params.age_bracket, age_bounds,
        ["date_gene_family_tree.R", "dating_bounds.R"].collect { file("${projectDir}/bin/zoogle/${it}") })

    //
    // ZOOGLE_ANALYSIS: phylogenetic distance analysis with validation filter
    //
    ch_zoogle_input = successfullyDatedTrees(DATE_GENE_FAMILY_TREES.out.dated_gft, DATE_GENE_FAMILY_TREES.out.status)
        .join(PROTEIN_PROPERTIES.out.summary_stats)
        .filter { meta, tree, props_file ->
            // Validate gene family has sufficient proteins for phylo-dist analysis
            // Read CSV and extract protein IDs (first column, skip header)
            def lines = props_file.readLines()
            def proteinIds = lines.drop(1).collect { it.split(',')[0] }

            if (proteinIds.size() < 4) {
                log.info "Skipping ${meta.og}: fewer than 4 proteins"
                return false
            }

            // Count proteins per species (all species, not just non-reference)
            // Protein labels have format: Species_name_ProteinID
            // Species names are extracted by removing the last underscore-delimited segment
            def speciesCounts = proteinIds
                .collect { it.replaceFirst(/_[^_]+$/, '') }
                .countBy { it }

            if (speciesCounts.size() < 2) {
                log.info "Skipping ${meta.og}: fewer than 2 species"
                return false
            }

            return true
        }

    // Combine relationship files per OG: [og, ortho_file, para_file]
    ch_relationships = orthologs
        .map { meta, f -> [meta.og, f] }
        .join(paralogs.map { meta, f -> [meta.og, f] })

    // Join relationship files with zoogle input by OG
    ch_zoogle_with_rels = ch_zoogle_input
        .map { meta, tree, props -> [meta.og, meta, tree, props] }
        .join(ch_relationships)
        .map { og, meta, tree, props, ortho, para ->
            [meta, tree, props, ortho, para] }

    ZOOGLE_ANALYSIS(ch_zoogle_with_rels, ref_species)

    emit:
    calibrated_tree = dated_species
}
