def treerecsThreads(int proteins, int ceiling) {
    if (proteins < 1 || ceiling < 1) throw new IllegalArgumentException("Expected a positive family size and CPU ceiling")
    int threads = proteins <= 1000 ? 1 : proteins < 2500 ? 2 : proteins < 5000 ? 4 : proteins <= 10000 ? 8 : 16
    return Math.min(threads, ceiling)
}

process LABEL_SPECIES_TREE {
    label 'process_single'
    container 'quay.io/biocontainers/biopython:1.84@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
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
    cpus {
        def proteins = (meta.n_seq ?: 0) as long
        Math.min(proteins >= 5000 ? 4 : 1, params.max_cpus as int)
    }
    time { 4.h * task.attempt }
    memory {
        def n = (meta?.n_seq ?: 100) as long
        // Tree traversal is O(n); pair output is O(n²) but streamed to disk
        def base_gb = Math.max(4L, (long)(n / 200L) + 4L)
        def capped_gb = (int) Math.min(base_gb, 64L)
        def requested = capped_gb.GB * task.attempt
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container 'arcadiascience/reconciliation_products@sha256:4aaa583a97c179179044572ba01be42606669eca27bc9cd2861853699cdff1c1'
    publishDir "${params.outdir}", mode: params.publish_dir_mode,
        saveAs: { name ->
            if (!name.contains('/')) return null  // Profile rows are collected into run-wide tables.
            name.startsWith('orthology/') ? name : "reconciliations/treerecs/${name}"
        }
    input:
    tuple val(meta), path(xml), path(mapping), path(alignment), path(species)
    output:
    tuple val(meta), path("${meta.og}/${meta.og}_observed.newick"), optional: true, emit: observed
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.nhx"), optional: true, emit: nhx
    tuple val(meta), path("${meta.og}/${meta.og}_reconciliated.xml"), optional: true, emit: xml
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_speciesEventCounts.txt"), optional: true, emit: species_counts
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_perSpeciesCoverage.txt"), optional: true, emit: coverage
    tuple val(meta), path("${meta.og}/_intermediate/${meta.og}_eventCounts.txt"), optional: true, emit: totals
    path "${meta.og}/${meta.og}_manifest.tsv", optional: true, emit: missing_manifest
    path "${meta.og}/${meta.og}_reconciliation.tsv"
    path "${meta.og}_duplication_count.tsv", optional: true, emit: duplication_count
    path "${meta.og}_loss_count.tsv", optional: true, emit: loss_count
    path "${meta.og}_speciation_count.tsv", optional: true, emit: speciation_count
    tuple val(meta), path("orthology/${meta.og}/${meta.og}_orthologs.tsv.gz"), optional: true, emit: orthologs
    tuple val(meta), path("orthology/${meta.og}/${meta.og}_paralogs.tsv.gz"), optional: true, emit: paralogs
    path "orthology/${meta.og}/${meta.og}_hog_membership.tsv", optional: true
    script:
    """
    treerecs_products.py convert '${xml}' '${species}' '${mapping}' '${alignment}' '${meta.og}' '${params.treerecs_support}'
    if [[ -f '${meta.og}/${meta.og}_reconciliated.nhx' ]]; then
        mkdir -p 'orthology/${meta.og}'
        extract_relationships_from_nhx.py '${meta.og}/${meta.og}_reconciliated.nhx' '${species}' '${meta.og}' 'orthology/${meta.og}/${meta.og}' ${task.cpus}
    fi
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
    treerecs_products.py manifest '${meta.og}' "\$status" '${params.treerecs_support}'
    """
}
