include { DIAMOND_SEARCH_BUNDLES as DIAMOND_BUNDLES_TEST } from './diamond_search_bundles'
include { ANNOTATE_UNIPROT                          } from '../../modules/local/annotate_uniprot'
include { COGEQC                                    } from '../../modules/local/cogeqc'
include { ORTHOFINDER_MCL as ORTHOFINDER_MCL_TEST   } from '../../modules/local/orthofinder_mcl'
include { ORTHOFINDER_PREP as ORTHOFINDER_PREP_TEST } from '../../modules/local/orthofinder_prep'
include { SELECT_INFLATION                          } from '../../modules/local/select_inflation'

workflow MCL_INFLATION_SELECTION {
    take:
    mcl_test_prots
    annotation_prots
    mcl_inflation

    main:
        versions = Channel.empty()
        ch_inflation = Channel.fromList(mcl_inflation)
        mcl_test_prots_list = mcl_test_prots.collect { it[1] }

        annotation_prots.ifEmpty {
            exit 1, 'Samplesheet must include samples with has_uniprot_ids=yes and include_in_mcl_test=yes when performing MCL parameter selection.'
        }

        //
        // MODULE: Annotate UniProt Proteins
        //
        ANNOTATE_UNIPROT(annotation_prots)
            .cogeqc_annotations
            .collect()
            .set { ch_annotations }
        versions = versions.mix(ANNOTATE_UNIPROT.out.versions)

        ORTHOFINDER_PREP_TEST(mcl_test_prots_list, "mcl_test_dataset")

        DIAMOND_BUNDLES_TEST(ORTHOFINDER_PREP_TEST.out.fastas, ORTHOFINDER_PREP_TEST.out.diamonds, ORTHOFINDER_PREP_TEST.out.sppIDs, 'mcl_test')

        // First determine the optimal MCL inflation parameter, and then
        // subsequently use this for full orthogroup inference.
        ORTHOFINDER_MCL_TEST(
            ch_inflation,
            DIAMOND_BUNDLES_TEST.out.archives,
            ORTHOFINDER_PREP_TEST.out.fastas,
            ORTHOFINDER_PREP_TEST.out.diamonds,
            ORTHOFINDER_PREP_TEST.out.sppIDs,
            ORTHOFINDER_PREP_TEST.out.seqIDs,
            "mcl_test_dataset",
            [],   // samplesheet — not used for mcl_test_dataset
            0,    // min_num_seqs — not used for mcl_test_dataset
            0,    // min_num_spp — not used for mcl_test_dataset
            0,    // min_prop_spp_for_spptree — not used for mcl_test_dataset
            0,    // max_copy_num — not used for mcl_test_dataset
            []    // canonical maps — not used for mcl_test_dataset
        )

        COGEQC(
            ORTHOFINDER_MCL_TEST.out.inflation_dir,
            params.min_num_spp_per_og,
            ch_annotations
        )
        ch_cogeqc_summary = COGEQC.out.cogeqc_summary.collect()
        versions = versions.mix(COGEQC.out.versions)

        // Now, from these orthogroup summaries, select the best inflation parameter
        best_inflation = SELECT_INFLATION(ch_cogeqc_summary, params.min_num_spp_per_og)
            .best_inflation.map { selected -> selected.text.trim() }
        versions = versions.mix(SELECT_INFLATION.out.versions)

    emit:
    best_inflation
    versions
}
