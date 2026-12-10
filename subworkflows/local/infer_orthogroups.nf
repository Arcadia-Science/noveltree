include { DIAMOND_SEARCH_BUNDLES as DIAMOND_BUNDLES_ALL } from './diamond_search_bundles'
//
// Orthogroup inference: MCL inflation selection, OrthoFinder prep, DIAMOND, MCL clustering
//

if (params.test_run_mcl) {
    include { MCL_INFLATION_SELECTION } from './mcl_inflation_selection'
}
include { ORTHOFINDER_PREP as ORTHOFINDER_PREP_ALL } from '../../modules/local/orthofinder_prep'
include { ORTHOFINDER_MCL as ORTHOFINDER_MCL_ALL   } from '../../modules/local/orthofinder_mcl'

workflow INFER_ORTHOGROUPS {
    take:
    renamed_prots        // [ val(meta), path(fasta) ]
    complete_prots_list  // value: collected list of fasta paths
    mcl_inflation        // list of inflation values
    complete_samplesheet // path: validated samplesheet
    canonical_maps       // value: collected per-proteome canonical ID mappings

    main:
    //
    // MCL inflation parameter selection (opt-in via --test_run_mcl)
    //
    if (params.test_run_mcl) {
        // Ensure multiple inflation values are provided when testing
        if (mcl_inflation.size() < 2) {
            exit 1, '--test_run_mcl requires multiple --mcl_inflation values (e.g. --mcl_inflation "1.1,1.3,1.5,2.0,3.0")'
        }
        // Derive MCL test and annotation subsets from renamed files
        ch_renamed_mcl_test = renamed_prots.filter { it[0].include_in_mcl_test == 'yes' }
        ch_renamed_annotation = ch_renamed_mcl_test.filter { it[0].has_uniprot_ids == 'yes' }

        MCL_INFLATION_SELECTION(
            ch_renamed_mcl_test,
            ch_renamed_annotation,
            mcl_inflation
        )
        ch_best_inflation = MCL_INFLATION_SELECTION.out.best_inflation
    } else {
        ch_best_inflation = Channel.of(mcl_inflation.first())
    }

    //
    // Prepare directory structure and fasta files according to
    // OrthoFinder's preferred format for downstream MCL clustering
    //
    ORTHOFINDER_PREP_ALL(complete_prots_list, "complete_dataset")

    DIAMOND_BUNDLES_ALL(ORTHOFINDER_PREP_ALL.out.prepared, 'complete')

    // Using the best-performing inflation parameter, infer orthogroups for
    // all samples and apply the ordinary orthogroup filters once.
    ORTHOFINDER_MCL_ALL(
        ch_best_inflation,
        DIAMOND_BUNDLES_ALL.out.archives,
        DIAMOND_BUNDLES_ALL.out.numbered_fastas,
        ORTHOFINDER_PREP_ALL.out.prepared.map { it.resolve('SpeciesIDs.txt') },
        ORTHOFINDER_PREP_ALL.out.prepared.map { it.resolve('SequenceIDs.txt') },
        "complete_dataset",
        complete_samplesheet,
        params.min_num_seq_per_og,
        params.min_num_spp_per_og,
        params.min_prop_spp_for_spptree,
        params.max_copy_num_spp_tree,
        canonical_maps
    )

    // List each output directory once. Verify the complete manifest before
    // releasing families, including after an interrupted storeDir upload.
    families = ORTHOFINDER_MCL_ALL.out.og_metadata
        .ifEmpty { error "Missing og_fasta_metadata.tsv in stored OrthoFinder results. Restore the manifest or move orthofinder/mcl aside and resume." }
        .flatMap { manifest ->
            def root = manifest.parent
            def directories = [species_tree: 'species_tree_og_fas', gene_tree: 'gene_tree_og_fas']
            def entries = [:].withDefault { dir ->
                def path = root.resolve(dir)
                if (!path.exists()) return [:]
                java.nio.file.Files.newDirectoryStream(path).withCloseable { files ->
                    // The S3 paths from a listing carry the metadata used to hash task inputs.
                    files.collectEntries { [(it.name): it] }
                }
            }
            manifest.splitCsv(header: true, sep: '\t').collect { row ->
                def og = row.orthogroup
                def dir = directories[row.family_set]
                if (!dir) throw new IllegalArgumentException("Unknown family set for ${og}: ${row.family_set}")
                def fasta = "${og}.fa".toString()
                def mapping = "${og}_map.link".toString()
                def sequenceFile = entries[dir][fasta]
                def mapFile = entries.family_maps[mapping]
                if (!sequenceFile || !mapFile) {
                    throw new IllegalStateException("Incomplete OrthoFinder output for ${og} under ${root}. Restore the missing file or move orthofinder/mcl aside and resume to rebuild from the DIAMOND bundles.")
                }
                def meta = [og: og, n_seq: row.n_seq as int, max_len: row.max_len as int, n_species: row.n_species as int]
                tuple(row.family_set, meta, sequenceFile, mapFile)
            }
        }
        .branch {
            species: it[0] == 'species_tree'
            gene:    it[0] == 'gene_tree'
        }
    ch_spptree_fas = families.species.map { familySet, meta, fasta, mapping -> tuple(meta, fasta, mapping) }
    ch_genetree_fas = families.gene.map { familySet, meta, fasta, mapping -> tuple(meta, fasta, mapping) }

    // --test mode: keep only gene families that contain ALL species in the dataset.
    // This dramatically reduces the number of OGs for quick end-to-end smoke tests.
    if (params.test_run) {
        ch_total_species = renamed_prots.collect { it[0].id }
            .map { ids -> ids.unique().size() }

        ch_spptree_fas = ch_spptree_fas
            .combine(ch_total_species)
            .filter { meta, fasta, mapping, n_spp ->
                meta.n_species >= n_spp
            }
            .map { meta, fasta, mapping, n_spp -> [meta, fasta, mapping] }

        ch_genetree_fas = ch_genetree_fas
            .combine(ch_total_species)
            .filter { meta, fasta, mapping, n_spp ->
                meta.n_species >= n_spp
            }
            .map { meta, fasta, mapping, n_spp -> [meta, fasta, mapping] }
    }

    emit:
    spptree_fas   = ch_spptree_fas
    genetree_fas  = ch_genetree_fas
    inflation_dir = ORTHOFINDER_MCL_ALL.out.inflation_dir
    speciesrax_selection = ORTHOFINDER_MCL_ALL.out.speciesrax_selection
    speciesrax_coverage = ORTHOFINDER_MCL_ALL.out.speciesrax_coverage
}
