process DATE_GENE_FAMILY_TREES {
    tag "$meta.og"

    cpus 1
    // Biological fit failures have a status file. A failed task retries.
    time { 12.h * task.attempt }
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3
    memory {
        def n = (meta?.n_seq ?: 200) as long
        def estimated_gb = Math.max(4L, (long)(n * 4L / 1000L) + 1L)
        def capped_gb = (int) Math.min(estimated_gb, 24L)
        def requested = capped_gb.GB * task.attempt
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container 'arcadiascience/zoogle:1.2.0'

    storeDir "${params.outdir}/gene_family_trees/time_calibrated"

    input:
    tuple val(meta), path(reconciled_tree), val(alignment_columns), path(legacy_alignment), path(species_tree)
    val age_bracket
    path age_bounds
    path dating_scripts

    output:
    tuple val(meta), path("${meta.og}_dated.newick")      , emit: dated_gft, optional: true
    tuple val(meta), path("${meta.og}_calibrations.csv"), emit: calibrations
    tuple val(meta), path("${meta.og}_dating_status.tsv"), emit: status

    when:
    task.ext.when == null || task.ext.when

    script:
    def sites = alignment_columns ? "--numsites=${alignment_columns}" : legacy_alignment
    """
    Rscript date_gene_family_tree.R \
        ${reconciled_tree} ${species_tree} '${sites}' \
        ${meta.og} ${age_bracket} \
        ${meta.og}_dated.newick ${meta.og}_calibrations.csv ${age_bounds ?: ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$( R --version | head -n1 | sed 's/R version //g' | cut -d' ' -f1 )
        ape: \$( Rscript -e "cat(as.character(packageVersion('ape')))" )
        phytools: \$( Rscript -e "cat(as.character(packageVersion('phytools')))" )
        phangorn: \$( Rscript -e "cat(as.character(packageVersion('phangorn')))" )
    END_VERSIONS
    """
}

// A legacy storeDir can contain a dated filename even when the current fit was skipped.
def successfullyDatedTrees(trees, statuses) {
    def dated = statuses.filter { meta, report ->
        def fields = report.readLines()[1].split('\t', -1)
        if (fields.size() != 4 || fields[0] != meta.og || !(fields[2] in ['dated', 'skipped'])) {
            throw new IllegalStateException("Invalid dating status for ${meta.og}: ${report}")
        }
        fields[2] == 'dated'
    }
    return trees.join(dated).map { meta, tree, report -> tuple(meta, tree) }
}

// Only a legacy QC row needs the cleaned alignment staged for dating.
def datingInputs(trees, qc, alignments) {
    trees.join(qc).join(alignments).map { meta, tree, report, alignment ->
        def (header, row) = report.readLines()
        def index = header.split('\t').toList().indexOf('alignment_columns')
        if (index < 0) return tuple(meta, tree, 0, alignment)
        def columns = row.split('\t')[index].toInteger()
        if (columns < 1) throw new IllegalStateException("Invalid alignment width for ${meta.og}: ${columns}")
        tuple(meta, tree, columns, [])
    }
}
