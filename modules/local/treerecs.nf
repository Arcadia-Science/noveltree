def treerecsThreads(int proteins, int ceiling) {
    if (proteins < 1 || ceiling < 1) throw new IllegalArgumentException("Expected a positive family size and CPU ceiling")
    int threads = proteins <= 1000 ? 1 : proteins < 2500 ? 2 : proteins < 5000 ? 4 : proteins <= 10000 ? 8 : 16
    return Math.min(threads, ceiling)
}

process LABEL_SPECIES_TREE {
    label 'process_single'
    container 'quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
    publishDir "${params.outdir}/reconciliations/treerecs", mode: params.publish_dir_mode
    input:
    path tree
    output:
    path "reconcile_species_tree.newick"
    script:
    """
    treerecs_products.py label '${tree}' reconcile_species_tree.newick
    """
}

process TREERECS {
    tag "${meta.og}"
    cpus { treerecsThreads(retained as int, params.max_cpus as int) }
    memory { [Math.min(64, Math.max(4, (retained as int).intdiv(250) + 2)).GB, params.max_memory as nextflow.util.MemoryUnit].min() }
    container 'quay.io/biocontainers/treerecs:1.2--h9f5acd7_3@sha256:5124bfda9d4b484ad41ba826d4edd985899ca4a2b3b9629de81d83edbbaaad29'
    input:
    tuple val(meta), path(support), val(cutoff), path(mapping), val(retained), path(species)
    output:
    tuple val(meta), path('native/*.xml'), emit: reconciliation
    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OMP_THREAD_LIMIT=${task.cpus} OMP_DYNAMIC=FALSE
    treerecs -g '${support}' -s '${species}' -S '${mapping}' -r -t ${cutoff} -n 1 \
        -d 2 -l 1 --number-of-threads ${task.cpus} -O recphyloxml \
        -o native --output-without-description --seed 20261029
    """
}

process RECONCILIATION_PRODUCTS {
    tag "${meta.og}"
    label 'process_single'
    container 'quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
    publishDir "${params.outdir}/reconciliations/treerecs", mode: params.publish_dir_mode
    input:
    tuple val(meta), path(xml), path(mapping), path(alignment), path(species)
    output:
    tuple val(meta), path("${meta.og}/${meta.og}_observed.newick"), optional: true, emit: observed
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.nhx"), optional: true, emit: nhx
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.xml"), optional: true, emit: xml
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_speciesEventCounts.txt"), optional: true, emit: species_counts
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_perSpeciesCoverage.txt"), optional: true, emit: coverage
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_eventCounts.txt"), optional: true, emit: totals
    path "${meta.og}/${meta.og}_reconciliation.tsv"
    script:
    """
    treerecs_products.py convert '${xml}' '${species}' '${mapping}' '${alignment}' '${meta.og}'
    """
}

process REFIT_RECONCILED_LENGTHS {
    tag "${meta.og}"
    cpus { Math.min(4, params.max_cpus as int) }
    memory {
        long sites = ((meta.n_seq ?: 50) as long) * ((meta.max_len ?: 500) as long)
        def estimate = (4L + (sites * 256L).intdiv(1073741824L)).GB * task.attempt
        [estimate, params.max_memory as nextflow.util.MemoryUnit].min()
    }
    container 'quay.io/biocontainers/raxml-ng:2.0.4--h870a6a7_0@sha256:dc216765d5a314eaee8be32c34d325f54deb009965e6b1dc87c4509985a2329c'
    input:
    tuple val(meta), path(tree), path(alignment)
    output:
    tuple val(meta), path('fit_result'), emit: fit
    script:
    """
    mkdir fit_result
    if raxml-ng --evaluate --msa '${alignment}' --tree '${tree}' --model '${params.tree_model}' \
        --threads ${task.cpus} --workers 1 --seed 42 --prefix fit --force msa > fit_result/refit.log 2>&1; then
        mv fit.raxml.bestTree fit_result/tree
    else
        code=\$?
        if [ "\$code" -ge 128 ]; then exit "\$code"; fi
        echo "RAxML-NG exited with status \$code" >> fit_result/refit.log
    fi
    """
}

process FINALIZE_RECONCILIATION {
    tag "${meta.og}"
    label 'process_single'
    container 'quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
    publishDir "${params.outdir}/reconciliations/treerecs", mode: params.publish_dir_mode
    publishDir "${params.outdir}/gene_family_trees/reconciled", mode: params.publish_dir_mode,
        pattern: '*/*_reconciled_gft.newick', saveAs: { fn -> fn.tokenize('/').last() }
    input:
    tuple val(meta), path(fit), path(nhx)
    output:
    tuple val(meta), path("${meta.og}/${meta.og}_fitted.nhx"), emit: fitted_nhx, optional: true
    tuple val(meta), path("${meta.og}/${meta.og}_reconciled_gft.newick"), emit: trees, optional: true
    tuple val(meta), path("${meta.og}/${meta.og}_refit.tsv"), emit: qc
    path "${meta.og}/${meta.og}_refit.log"
    path "${meta.og}/${meta.og}_manifest.tsv", emit: manifest
    script:
    """
    mkdir -p '${meta.og}'
    status=fit_failed
    cp '${fit}/refit.log' '${meta.og}/${meta.og}_refit.log'
    if [ -s '${fit}/tree' ]; then
        restore_reconciliation_lengths.py '${nhx}' '${fit}/tree' fitted.tmp '${meta.og}/${meta.og}_fitted.nhx'
        mv fitted.tmp '${meta.og}/${meta.og}_reconciled_gft.newick'
        status=ok
    fi
    printf 'family\tstatus\troot_length_allocation\n%s\t%s\tequal_halves\n' '${meta.og}' "\$status" > '${meta.og}/${meta.og}_refit.tsv'
    base='reconciliations/treerecs/${meta.og}/${meta.og}'
    fitted=''
    if [ "\$status" = ok ]; then fitted="\${base}_reconciled_gft.newick"; fi
    counts='reconciliations/treerecs/${meta.og}/_intermediate/${meta.og}'
    printf 'family\tbackend\tstatus\tgene_tree\tnhx\txml\tsupport\tcount_basis\tschema_version\tevent_counts\tspecies_event_counts\tcoverage\tqc\n%s\ttreerecs\t%s\t%s\t%s_reconciliated.nhx\t%s_reconciliated.xml\t%s\tsingle_DL_reconciliation\t2\t%s_eventCounts.txt\t%s_speciesEventCounts.txt\t%s_perSpeciesCoverage.txt\t%s_refit.tsv\n' \
        '${meta.og}' "\$status" "\$fitted" "\$base" "\$base" '${params.treerecs_support}' "\$counts" "\$counts" "\$counts" "\$base" > '${meta.og}/${meta.og}_manifest.tsv'
    """
}
