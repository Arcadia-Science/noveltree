def treerecsThreads(int proteins, int ceiling) {
    if (proteins < 1 || ceiling < 1) throw new IllegalArgumentException("Expected a positive family size and CPU ceiling")
    int threads = proteins <= 1000 ? 1 : proteins < 2500 ? 2 : proteins < 5000 ? 4 : proteins <= 10000 ? 8 : 16
    return Math.min(threads, ceiling)
}

process LABEL_SPECIES_TREE {
    label 'process_single'
    container 'quay.io/biocontainers/biopython@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
    publishDir "${params.outdir}/reconciliations/treerecs", pattern: "reconcile_species_tree.newick", mode: params.publish_dir_mode
    publishDir "${params.outdir}/orthology", pattern: "spp_tree_node_lookup.tsv", mode: params.publish_dir_mode
    input:
    path tree
    output:
    path "reconcile_species_tree.newick", emit: tree
    path "spp_tree_node_lookup.tsv", emit: lookup
    script:
    """
    treerecs_products.py label '${tree}' reconcile_species_tree.newick
    extract_relationships_from_nhx.py --node-lookup reconcile_species_tree.newick
    """
}

process RECONCILE_FAMILY {
    tag "${meta.og}"
    cpus { treerecsThreads(retained as int, params.max_cpus as int) }
    memory {
        long n = meta.n_seq ?: retained
        long sites = n * ((meta.max_len ?: 500) as long)
        long products = Math.min(64L, n.intdiv(200L) + 4L)
        long fit = 4L + (sites * 256L).intdiv(1073741824L)
        [Math.max(products, fit).GB * task.attempt, params.max_memory as nextflow.util.MemoryUnit].min()
    }
    container 'docker.io/arcadiascience/family_reconciliation@sha256:fc43b08836fcc5797bfc8290e7f68bcda3ebfd7825d0315902932abe2a2e1de2'
    publishDir "${params.outdir}", mode: params.publish_dir_mode,
        saveAs: { name ->
            if (!name.contains('/')) return null  // Profile rows are collected into run-wide tables.
            name.startsWith('orthology/') ? name : "reconciliations/treerecs/${name}"
        }
    publishDir "${params.outdir}/gene_family_trees/reconciled", mode: params.publish_dir_mode,
        pattern: '*/*_reconciled_gft.newick', saveAs: { fn -> fn.tokenize('/').last() }
    input:
    tuple val(meta), path(support), val(cutoff), path(mapping), val(retained), path(alignment), path(species)
    output:
    tuple val(meta), path("${meta.og}/${meta.og}_observed.newick"), optional: true, emit: observed
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.nhx"), optional: true, emit: nhx
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.xml"), optional: true, emit: xml
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_speciesEventCounts.txt"), optional: true, emit: species_counts
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_perSpeciesCoverage.txt"), optional: true, emit: coverage
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_eventCounts.txt"), optional: true, emit: totals
    path "${meta.og}/${meta.og}_manifest.tsv", emit: manifest
    path "${meta.og}/${meta.og}_reconciliation.tsv"
    path "${meta.og}_duplication_count.tsv", optional: true, emit: duplication_count
    path "${meta.og}_loss_count.tsv", optional: true, emit: loss_count
    path "${meta.og}_speciation_count.tsv", optional: true, emit: speciation_count
    tuple val(meta), path("orthology/${meta.og}/${meta.og}_orthologs.tsv.gz"), optional: true, emit: orthologs
    tuple val(meta), path("orthology/${meta.og}/${meta.og}_paralogs.tsv.gz"), optional: true, emit: paralogs
    path "orthology/${meta.og}/${meta.og}_hog_membership.tsv", optional: true
    tuple val(meta), path("${meta.og}/${meta.og}_fitted.nhx"), emit: fitted_nhx, optional: true
    tuple val(meta), path("${meta.og}/${meta.og}_reconciled_gft.newick"), emit: trees, optional: true
    tuple val(meta), path("${meta.og}/${meta.og}_refit.tsv"), emit: qc, optional: true
    path "${meta.og}/${meta.og}_refit.log", optional: true
    script:
    """
    export OMP_NUM_THREADS=${task.cpus} OMP_THREAD_LIMIT=${task.cpus} OMP_DYNAMIC=FALSE
    time treerecs -g '${support}' -s '${species}' -S '${mapping}' -r -t ${cutoff} -n 1 \
        -d 2 -l 1 --number-of-threads ${task.cpus} -O recphyloxml \
        -o native --output-without-description --seed 20261029
    time treerecs_products.py convert native/*.xml '${species}' '${mapping}' '${alignment}' '${meta.og}' '${params.treerecs_support}'
    if [[ -f '${meta.og}/${meta.og}_reconciliated.nhx' ]]; then
        mkdir -p 'orthology/${meta.og}'
        time extract_relationships_from_nhx.py '${meta.og}/${meta.og}_reconciliated.nhx' '${species}' '${meta.og}' 'orthology/${meta.og}/${meta.og}' ${Math.min(task.cpus, 4)}
    else
        exit 0  # No history. The converter has written the manifest.
    fi
    log="${meta.og}/${meta.og}_refit.log"
    status=fit_failed
    if time raxml-ng --evaluate --msa '${alignment}' --tree '${meta.og}/${meta.og}_observed.newick' --model '${params.tree_model}' \
        --threads ${Math.min(task.cpus, 4)} --workers 1 --seed 42 --prefix fit --force msa > "\$log" 2>&1; then
        time restore_reconciliation_lengths.py '${meta.og}/${meta.og}_reconciliated.nhx' fit.raxml.bestTree fitted.tmp '${meta.og}/${meta.og}_fitted.nhx'
        mv fitted.tmp '${meta.og}/${meta.og}_reconciled_gft.newick'
        status=ok
    else
        code=\$?
        if [ "\$code" -ge 128 ]; then exit "\$code"; fi
        echo "RAxML-NG exited with status \$code" >> "\$log"
    fi
    printf 'family\tstatus\troot_length_allocation\n%s\t%s\tequal_halves\n' '${meta.og}' "\$status" > '${meta.og}/${meta.og}_refit.tsv'
    treerecs_products.py manifest '${meta.og}' "\$status" '${params.treerecs_support}'
    """
}
