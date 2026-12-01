process IQTREE {
    label 'iqtree_likelihood'
    tag "${meta.og}"

    cpus { Math.min( 12, params.max_cpus as int ) }
    memory {
        def n = (meta?.n_seq ?: 50) as long
        def L = (meta?.max_len ?: 500) as long
        def clv_bytes = n * L * 640L
        def estimated_gb = Math.max(16L, (long)(clv_bytes * 1.5 / (1024L * 1024L * 1024L)) + 2L)
        def capped_gb = (int) Math.min(estimated_gb, 128L)
        def requested = capped_gb.GB * task.attempt
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container 'quay.io/biocontainers/iqtree:3.1.4--h8471819_0@sha256:6e5792be5219238604dcf8b7b8ba6677c49b7764e410475dd00cbc691594fc63'


    input:
    tuple val(meta), path(alignment), path(topology, stageAs: "fixed/*")
    val model

    output:
    tuple val(meta), path("${alignment.baseName}_${topology ? "ft" : "iqt"}.newick") , emit: phylogeny
    path("reports/${alignment.baseName}_${topology ? "ft" : "iqt"}.iqtree"), emit: reports

    when:
    task.ext.when == null || task.ext.when

    script:
    def args     = task.ext.args ?: ''
    def fast = params.tree_search == 'full' || (params.tree_search == 'adaptive' && meta.n_seq <= 200) ? '' : '--fast'
    // IQ-TREE appends its scores to any existing internal labels.
    def prepare = topology ? "sed -E 's/[)][0-9.eE+-]+:/):/g' '${topology}' > fixed.nwk" : ''
    def search = topology ? '-te fixed.nwk' : fast
    def method = topology ? "ft" : "iqt"
    def prefix = alignment.baseName
    """
    ${prepare}
    iqtree3 ${search} -st AA -keep-ident -alrt 1000 -abayes -seed 20261029 \\
        -s '${alignment}' -m '${model}' \\
        -nt AUTO -ntmax ${task.cpus} -mem ${task.memory.toMega()}M \\
        -pre inferred ${args}

    if grep -Fq 'Tree is multifurcating and such test is not applicable' inferred.log; then
        echo 'IQ-TREE could not calculate branch support on this multifurcating topology.' >&2
        exit 1
    fi

    mv inferred.treefile '${prefix}_${method}.newick'
    mkdir -p reports
    mv inferred.iqtree 'reports/${prefix}_${method}.iqtree'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iqtree: \$(iqtree3 -version | head -n1)
    END_VERSIONS
    """
}
