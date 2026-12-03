process NT_MAGUS_EMMA {
    tag "${meta.og}"
    container params.nt_magus_emma_container
    storeDir "${params.outdir}/alignments/original"
    input:
    tuple val(meta), path(fasta), path(family_map)
    output:
    tuple val(meta), path("${fasta.baseName}_emma.fa"), emit: msas
    tuple val(meta), path("species_protein_maps/${fasta.baseName}_map.link"), emit: map_link
    path "${fasta.baseName}_emma.json"
    path "${fasta.baseName}_emma_full.fa.gz", optional: true
    script:
    """
    light_emma.py --workdir alignment-work -i '${fasta}' -o alignment-work/full.fa -t ${task.cpus} \
        --prefilter auto --insertions lowercase --report '${fasta.baseName}_emma.json'
    prepare_emma_alignment.py alignment-work/full.fa '${fasta.baseName}_emma.fa' '${fasta.baseName}_emma_full.fa.gz' '${fasta.baseName}_emma.json' ${task.cpus}
    rm -rf alignment-work
    mkdir species_protein_maps
    cp '${family_map}' 'species_protein_maps/${fasta.baseName}_map.link'
    """
}
