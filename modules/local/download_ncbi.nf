// Keep ordinary NCBI downloads on the published preprocessing image. Only
// assemblies without distributed proteins enter the Biopython task.
process DOWNLOAD_NCBI {
    tag "${meta.id}"
    label 'process_single'
    // Keep large intermediate genomes and annotations in work storage.
    storeDir {
        def outputUri = file(params.outdir).toUri().normalize().toString().replaceFirst('/+$', '')
        def runDirectory = UUID.nameUUIDFromBytes(outputUri.getBytes('UTF-8')).toString()
        workflow.workDir.resolve('ncbi-downloads').resolve(runDirectory).resolve(meta.id)
    }
    container 'arcadiascience/preprocess_proteomes:1.1.0@sha256:6038cb58a7bc07286e666b94fc24a94a5361bff64c3c7485e2eb68c64151cfa2'
    publishDir "${params.outdir}/downloads", mode: params.publish_dir_mode, saveAs: { name -> name.endsWith('.gff3') || name in ['fallback_data', 'download.complete'] ? null : name }, overwrite: true

    input:
    tuple val(meta), val(source), path(override_gff, stageAs: 'override.gff3')
    output:
    path 'download.complete'
    tuple val(meta), path("${meta.id}_downloaded.fasta"), emit: downloaded, optional: true
    tuple val(meta.id), path("${meta.id}_annotation.gff3"), emit: annotation, optional: true
    path "${meta.id}_download_metadata.json", optional: true
    tuple val(meta), val(source), path("fallback_data"), emit: missing_proteins, optional: true

    script:
    def paired = params.preprocess && !meta.annotation_gff3
    def override = override_gff ? "--annotation-override override.gff3" : ""
    def annotation = paired ? "--annotation-output '${meta.id}_annotation.gff3'" : ''
    """
    datasets download genome accession '${source}' --include protein,gff3 --filename data.zip
    unzip -q data.zip -d ncbi_data
    if [ -n "\$(find ncbi_data -name protein.faa -type f -size +0c -print -quit)" ]; then
        extract_ncbi_proteome.py --directory ncbi_data --accession '${source}' \\
            --protein-output '${meta.id}_downloaded.fasta' ${annotation} ${override} \\
            --metadata-output '${meta.id}_download_metadata.json'
    else
        datasets download genome accession '${source}' --include genome,gff3 --filename genome.zip
        unzip -q genome.zip -d fallback_data
    fi
    echo '${source}' > download.complete
    """
}

process TRANSLATE_NCBI_CDS {
    tag "${meta.id}"
    label 'process_single'
    container params.ncbi_translation_container
    publishDir "${params.outdir}/downloads", mode: params.publish_dir_mode, saveAs: { name -> name.endsWith('.gff3') ? null : name }, overwrite: true
    input:
    tuple val(meta), val(source), path(package_dir), path(override_gff, stageAs: 'override.gff3')
    output:
    tuple val(meta), path("${meta.id}_downloaded.fasta"), emit: downloaded
    tuple val(meta.id), path("${meta.id}_annotation.gff3"), emit: annotation, optional: true
    path "${meta.id}_*.json"

    script:
    def paired = params.preprocess && !meta.annotation_gff3
    def override = override_gff ? "--annotation-override override.gff3" : ""
    def annotation = paired ? "--annotation-output '${meta.id}_annotation.gff3'" : ''
    """
    extract_ncbi_proteome.py --directory '${package_dir}' --accession '${source}' \\
        --protein-output '${meta.id}_downloaded.fasta' ${annotation} ${override} \\
        --metadata-output '${meta.id}_download_metadata.json'
    """
}
