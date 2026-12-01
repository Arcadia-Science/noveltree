process MAFFT_TIER1 {
    tag "$meta.og"

    conda (params.enable_conda ? "bioconda::mafft=7.490" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mafft:7.490--h779adbc_0':
        'quay.io/biocontainers/mafft:7.490--h779adbc_0' }"

    storeDir "${params.outdir}/alignments/original"

    input:
    tuple val(meta), path(fasta), path(family_map)

    output:
    tuple val(meta), path("${fasta.baseName}_${params.mafft_mode}.fa"), emit: msas
    tuple val(meta), path("species_protein_maps/${fasta.baseName}_map.link"), emit: map_link, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    def mafft_mode  = params.mafft_mode ?: 'linsi'
    def mafft_args  = mafft_mode == 'linsi' ?
        '--localpair --maxiterate 1000 --anysymbol' :
        '--genafpair --maxiterate 1000 --ep 0 --anysymbol'
    def prefix = fasta.baseName
    """
    mafft \\
        --thread ${task.cpus} \\
        ${mafft_args} \\
        ${fasta} > ${prefix}_${mafft_mode}.fa

    mkdir species_protein_maps
    cp ${family_map} species_protein_maps/${prefix}_map.link

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mafft: \$(mafft --version 2>&1 | sed 's/^v//' | sed 's/ (.*)//')
    END_VERSIONS
    """
}
