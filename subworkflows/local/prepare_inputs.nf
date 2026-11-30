//
// Download, preprocess, and rename proteome FASTA files
//

include { DOWNLOAD_INPUT } from '../../modules/local/download_input'
include { DOWNLOAD_NCBI; TRANSLATE_NCBI_CDS } from '../../modules/local/download_ncbi'
include { RENAME_FASTAS  } from '../../modules/local/rename_fastas'

include { preparedFiles } from './input_snapshot'

if (params.preprocess) {
    include { PREPROCESS_PROTEOMES } from './preprocess_proteomes'
}

workflow PREPARE_INPUTS {
    take:
    remote_prots    // [ val(meta), val(source_string) ]
    local_prots     // [ val(meta), path(fasta) ]

    main:
    // Download any remote inputs (URLs, NCBI accessions, UniProt IDs), then merge with local files
    def results = file(params.outdir)
    local_prots.mix(remote_prots).branch {
        prepared: preparedFiles(results, it[0].id).every { p -> java.nio.file.Files.isRegularFile(p) }
        ncbi: it[0].source_type == 'ncbi_refseq'
        remote: it[0].needs_download
        local: true
    }.set { routes }
    ch_prepared = routes.prepared.map { meta, source -> tuple(meta, *preparedFiles(results, meta.id)) }
    DOWNLOAD_INPUT(routes.remote)
    DOWNLOAD_NCBI(routes.ncbi.map { meta, source ->
        tuple(meta, source, meta.annotation_gff3 ? file(meta.annotation_gff3, checkIfExists: true) : [])
    })
    TRANSLATE_NCBI_CDS(DOWNLOAD_NCBI.out.missing_proteins.map { meta, source, pkg ->
        tuple(meta, source, pkg, meta.annotation_gff3 ? file(meta.annotation_gff3, checkIfExists: true) : [])
    })
    ch_complete_prots = routes.local.mix(DOWNLOAD_INPUT.out.downloaded, DOWNLOAD_NCBI.out.downloaded, TRANSLATE_NCBI_CDS.out.downloaded)

    // Optional proteome preprocessing (TransDecoder, isoform filtering, quality cleanup)
    if (params.preprocess) {
        ch_annotations = ch_complete_prots
            .filter { meta, fasta -> !!meta.annotation_gff3 }
            .map { meta, fasta -> tuple(meta.id, file(meta.annotation_gff3, checkIfExists: true)) }
            .mix(DOWNLOAD_NCBI.out.annotation, TRANSLATE_NCBI_CDS.out.annotation)
        PREPROCESS_PROTEOMES(ch_complete_prots, params.min_protein_length, ch_annotations)
        ch_to_rename = PREPROCESS_PROTEOMES.out.preprocessed
    } else {
        ch_to_rename = ch_complete_prots
    }

    // Rename FASTA files so filenames match normalized species names.
    // OrthoFinder uses filenames as species identifiers, so this ensures
    // all downstream tip labels use hyphens (e.g. Homo-sapiens_ProteinID).
    RENAME_FASTAS(ch_to_rename)

    emit:
    renamed_prots = RENAME_FASTAS.out.renamed.mix(ch_prepared.map { meta, fa, ids, qc -> tuple(meta, fa) })
    protein_maps = RENAME_FASTAS.out.protein_map.mix(ch_prepared.map { meta, fa, ids, qc -> tuple(meta, ids) })
    normalization_qc = RENAME_FASTAS.out.normalization_qc.mix(ch_prepared.map { meta, fa, ids, qc -> tuple(meta, qc) })
}
