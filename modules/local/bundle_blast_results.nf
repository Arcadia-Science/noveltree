process BUNDLE_BLAST_RESULTS {
    tag "$bundle_id"
    label 'process_bundle'

    storeDir "${params.outdir}/blast_bundles"

    container 'arcadiascience/orthofinder_2.5.4:1.0.0'

    input:
    tuple val(bundle_id), path(blast_files)
    val context

    output:
    tuple val(bundle_id), path("BlastBundle_${bundle_id}.tar"), path("BlastBundle_${bundle_id}.ready"), emit: archive

    script:
    def query = bundle_id.tokenize('_').last()
    def prefix = bundle_id.startsWith('mcl_test_') ? 'TestBlast' : 'Blast'
    def members = context.names.keySet().collect { target -> "${prefix}${query}_${target}.txt.gz".toString() }.sort()
    if (blast_files.collect { it.name }.sort() != members) {
        throw new IllegalArgumentException("Wrong DIAMOND targets for ${bundle_id}")
    }
    """
    set -o pipefail
    printf '%s\\n' ${members.join(' ')} > expected
    tar -chf BlastBundle_${bundle_id}.tar -T expected
    tar -tf BlastBundle_${bundle_id}.tar | cmp - expected
    echo "${context.signature} ${bundle_id} \$(stat -c %s BlastBundle_${bundle_id}.tar)" > BlastBundle_${bundle_id}.ready
    """
}
