include { ASTRAL_PRO3; PREPARE_SPECIES_TREE; PREPARE_SPECIES_TREE as VALIDATE_DATED_TREE; ROOT_ASTRAL_TREE } from '../../modules/local/astral_pro3'
include { SPECIESRAX          } from '../../modules/local/speciesrax'
include { BUNDLE_SPECIESRAX_INPUTS } from '../../modules/local/bundle_speciesrax_inputs'

workflow SPECIES_TREE {
    take:
    species_name_list
    core_gene_trees
    core_original_trees
    core_map_links
    reference_chronogram
    speciesrax_selection
    speciesrax_coverage

    main:
    if (params.dated_species_tree) {
        VALIDATE_DATED_TREE(file(params.dated_species_tree, checkIfExists: true), species_name_list, true)
        rooted = VALIDATE_DATED_TREE.out.tree
    } else {
        ch_speciesrax_family_inputs = core_map_links
            .join(params.species_tree_method == 'astral-pro3' ? core_original_trees : core_gene_trees,
                  failOnMismatch: true, failOnDuplicate: true)

        def speciesrax_bundle_size = params.speciesrax_bundle_size as int
        ch_speciesrax_bundle_inputs = ch_speciesrax_family_inputs
            .map { meta, map_link, gene_tree ->
                def matcher = meta.og =~ /^OG(\d+)$/
                if (!matcher.matches()) {
                    throw new IllegalArgumentException("Unexpected orthogroup identifier: ${meta.og}")
                }
                def shard_number = (matcher[0][1] as long).intdiv(speciesrax_bundle_size)
                tuple(String.format('%08d', shard_number), meta, map_link, gene_tree)
            }
            .groupTuple()
            .map { shard_id, metas, map_links, gene_trees ->
                def families = (0..<metas.size()).collect { index ->
                    [metas[index], map_links[index], gene_trees[index]]
                }
                def ordered = families.sort { left, right -> left[0].og <=> right[0].og }
                tuple(
                    shard_id,
                    ordered.collect { it[1] },
                    ordered.collect { it[2] },
                )
            }

        BUNDLE_SPECIESRAX_INPUTS(ch_speciesrax_bundle_inputs)
        archives = BUNDLE_SPECIESRAX_INPUTS.out.archive.collect()
        if (params.species_tree_method == 'astral-pro3') {
            ASTRAL_PRO3(archives)
            PREPARE_SPECIES_TREE(ASTRAL_PRO3.out.tree, species_name_list, false)
            root_inputs = reference_chronogram.map { ref -> [reference: ref] }
                .combine(archives.map { files -> [archives: files] })
                .map { source, bundle -> tuple(source.reference, params.outgroups == 'none' && !source.reference ? bundle.archives : []) }
            ROOT_ASTRAL_TREE(PREPARE_SPECIES_TREE.out.tree, root_inputs, params.outgroups)
            rooted = ROOT_ASTRAL_TREE.out.tree
        } else {
            SPECIESRAX(archives, reference_chronogram, species_name_list, params.outgroups, speciesrax_selection, speciesrax_coverage)
            rooted = SPECIESRAX.out.speciesrax_tree
        }
    }
    emit:
    tree = rooted
}
