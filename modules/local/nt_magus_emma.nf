process NT_MAGUS_EMMA {
    tag "${meta.og}"
    label 'process_high'
    container params.nt_magus_emma_container
    storeDir "${params.outdir}/alignments/original"
    input:
    tuple val(meta), path(fasta), path(family_map)
    output:
    tuple val(meta), path("${fasta.baseName}_emma.fa"), emit: msas
    tuple val(meta), path("species_protein_maps/${fasta.baseName}_map.link"), emit: map_link
    path "${fasta.baseName}_emma.json"
    script:
    """
    light_emma.py --workdir alignment-work -i '${fasta}' -o '${fasta.baseName}_emma.fa' -t ${task.cpus} \
        --prefilter on --insertions remove --report '${fasta.baseName}_emma.json'
    rm -rf alignment-work
    mkdir species_protein_maps
    cp '${family_map}' 'species_protein_maps/${fasta.baseName}_map.link'
    """
}
