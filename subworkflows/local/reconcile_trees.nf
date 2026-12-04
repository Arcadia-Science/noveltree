//
// Species tree inference + gene-tree/species-tree reconciliation
//

include { PHYLO_PROFILES } from '../../modules/local/phylo_profiles'
include { PARSE_PHYLOHOGS } from '../../modules/local/parse_phylohogs'
include { SPECIES_TREE } from './species_tree'
include { GENERAX_PER_SPECIES } from '../../modules/local/generax_per_species'
if (params.generax_per_family) {
    include { GENERAX_PER_FAMILY } from '../../modules/local/generax_per_family'
}

include { TREERECS_RECONCILIATION } from './treerecs_reconciliation'

workflow RECONCILE_TREES {
    take:
    species_name_list      // value channel: list of species names
    core_gene_trees        // [ val(meta), path(tree) ]
    core_original_trees
    core_map_links         // [ val(meta), path(map_link) ]
    core_clean_msas        // [ val(meta), path(msa) ]
    remaining_gene_trees   // [ val(meta), path(tree) ]
    remaining_map_links    // [ val(meta), path(map_link) ]
    remaining_clean_msas   // [ val(meta), path(msa) ]
    scored_families         // [meta, single-support tree, cutoff]
    family_qc               // [meta, preparation QC with retained tip count]
    reference_chronogram   // optional rooted TimeTree chronogram; empty with explicit outgroups
    speciesrax_selection   // upstream family-selection audit table
    speciesrax_coverage    // upstream per-species selected-family coverage

    main:
    SPECIES_TREE(species_name_list, core_gene_trees, core_original_trees, core_map_links,
                 reference_chronogram, speciesrax_selection, speciesrax_coverage)
    ch_species_tree = SPECIES_TREE.out.tree

    // Merge core + remaining for GeneRax
    ch_all_map_links     = core_map_links.concat(remaining_map_links)
    ch_all_gene_trees    = core_gene_trees.concat(remaining_gene_trees)
    ch_all_og_clean_msas = core_clean_msas.concat(remaining_clean_msas)

    // Join so each gene family is processed asynchronously, combined with species tree
    ch_generax_input = ch_all_map_links
        .join(ch_all_gene_trees)
        .join(ch_all_og_clean_msas)
        .combine(ch_species_tree)

    // GENERAX_PER_FAMILY: full mode only
    if (params.generax_per_family) {
        GENERAX_PER_FAMILY(ch_generax_input)
    }

    if (params.reconciliation_method == 'generax') {
        GENERAX_PER_SPECIES(ch_generax_input)
        counts = GENERAX_PER_SPECIES.out.event_counts
        species_counts = GENERAX_PER_SPECIES.out.species_event_counts
        coverage = GENERAX_PER_SPECIES.out.species_coverage
        nhx = GENERAX_PER_SPECIES.out.generax_nhx
        species = GENERAX_PER_SPECIES.out.labeled_species_tree
        PHYLO_PROFILES(species_counts.join(coverage))
        duplication_rows = PHYLO_PROFILES.out.duplication_count
        loss_rows = PHYLO_PROFILES.out.loss_count
        speciation_rows = PHYLO_PROFILES.out.speciation_count
        PARSE_PHYLOHOGS(nhx, species.first())
        orthologs = PARSE_PHYLOHOGS.out.orthologs
        paralogs = PARSE_PHYLOHOGS.out.paralogs
        trees = GENERAX_PER_SPECIES.out.generax_per_spp_gfts
    } else {
        TREERECS_RECONCILIATION(ch_species_tree, scored_families, family_qc, ch_all_map_links, ch_all_og_clean_msas)
        orthologs = TREERECS_RECONCILIATION.out.orthologs
        paralogs = TREERECS_RECONCILIATION.out.paralogs
        duplication_rows = TREERECS_RECONCILIATION.out.duplication_count
        loss_rows = TREERECS_RECONCILIATION.out.loss_count
        speciation_rows = TREERECS_RECONCILIATION.out.speciation_count
        counts = TREERECS_RECONCILIATION.out.counts
        species_counts = TREERECS_RECONCILIATION.out.species_counts
        coverage = TREERECS_RECONCILIATION.out.coverage
        nhx = TREERECS_RECONCILIATION.out.nhx
        trees = TREERECS_RECONCILIATION.out.trees
        species = TREERECS_RECONCILIATION.out.labeled_species
    }

    emit:
    duplication_count = duplication_rows
    loss_count = loss_rows
    speciation_count = speciation_rows
    orthologs = orthologs
    paralogs = paralogs
    species_tree = ch_species_tree
    event_counts = counts
    species_event_counts = species_counts
    species_coverage = coverage
    reconcile_nhx = nhx
    labeled_species_tree = species
    reconcile_trees = trees
    all_clean_msas = ch_all_og_clean_msas
}
