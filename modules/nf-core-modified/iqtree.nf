def fastSearchCpus(long proteins) {
    if (proteins <= 500) return 1
    if (proteins <= 1000) return 2
    if (proteins <= 2000) return 4
    if (proteins <= 10000) return 8
    return 12
}

process IQTREE {
    label 'iqtree_likelihood'
    tag "${meta.og}"

    cpus { Math.min(dimensions ? fastSearchCpus(dimensions[0]) : 12, params.max_cpus as int) }
    memory {
        if (dimensions) {
            long proteins = dimensions[0]
            long columns = dimensions[1]
            long bytes = 896L * proteins * columns + 32L * proteins * proteins
            long gib = 1L + (Math.ceil(bytes / 1073741824.0d) as long)
            return [Math.max(2L, gib).GB * task.attempt, params.max_memory as nextflow.util.MemoryUnit].min()
        }
        def n = (meta?.n_seq ?: 50) as long
        def L = (meta?.max_len ?: 500) as long
        def clv_bytes = n * L * 640L
        def estimated_gb = Math.max(16L, (long)(clv_bytes * 1.5 / (1024L * 1024L * 1024L)) + 2L)
        def capped_gb = (int) Math.min(estimated_gb, 128L)
        def requested = capped_gb.GB * task.attempt
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container 'docker.io/arcadiascience/family_tree@sha256:1ef600cb990384906144ea369aafcbff524dc8c1432b17650e4addb7502bc0a0'

    publishDir "${params.outdir}/gene_family_trees", mode: params.publish_dir_mode

    input:
    tuple val(meta), path(alignment), path(mapping), path(topology, stageAs: "fixed/*"), val(dimensions)
    val model

    output:
    tuple val(meta), path("original/${alignment.baseName}_${topology ? "ft" : "iqt"}.newick"), emit: phylogeny
    path("original/reports/${alignment.baseName}_${topology ? "ft" : "iqt"}.iqtree"), emit: reports

    tuple val(meta), path("reconciliation_ready/${meta.og}_reconciliation_ready.newick"), emit: tree
    tuple val(meta), path("reconciliation_ready/${meta.og}_treerecs_${params.treerecs_support}_t${cutoff}.newick"), val(cutoff), emit: treerecs
    tuple val(meta), path("reconciliation_ready/${meta.og}_reconciliation_qc.tsv"), emit: qc

    when:
    task.ext.when == null || task.ext.when

    script:
    cutoff = params.treerecs_support == 'abayes' ? 85 : 80
    def args     = task.ext.args ?: ''
    def fast = dimensions ? '--fast' : ''
    def threads = dimensions ? "-nt ${task.cpus}" : "-nt AUTO -ntmax ${task.cpus}"
    // IQ-TREE appends its scores to any existing internal labels.
    def prepare = topology ? "sed -E 's/[)][0-9.eE+-]+:/):/g' '${topology}' > fixed.nwk" : ''
    def search = topology ? '-te fixed.nwk' : fast
    def method = topology ? "ft" : "iqt"
    def prefix = alignment.baseName
    """
    ${prepare}
    iqtree3 ${search} -st AA -keep-ident -alrt 1000 -abayes -seed 20261029 \\
        -s '${alignment}' -m '${model}' \\
        ${threads} -mem ${task.memory.toMega()}M \\
        -pre inferred ${args}

    if grep -Fq 'Tree is multifurcating and such test is not applicable' inferred.log; then
        echo 'IQ-TREE could not calculate branch support on this multifurcating topology.' >&2
        exit 1
    fi

    # Validation and output errors must never select FastTree.
    trap 'exit 65' ERR
    mkdir -p original/reports reconciliation_ready
    mv inferred.treefile 'original/${prefix}_${method}.newick'
    mv inferred.iqtree 'original/reports/${prefix}_${method}.iqtree'
    time prepare_reconciliation_tree.py --orthogroup '${meta.og}' --tree 'original/${prefix}_${method}.newick' \\
        --mapping '${mapping}' --alignment '${alignment}' --treerecs-support '${params.treerecs_support}' \\
        --treerecs-tree 'reconciliation_ready/${meta.og}_treerecs_${params.treerecs_support}_t${cutoff}.newick' \\
        --output 'reconciliation_ready/${meta.og}_reconciliation_ready.newick' --qc 'reconciliation_ready/${meta.og}_reconciliation_qc.tsv'
    """
}
