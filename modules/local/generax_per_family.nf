process GENERAX_PER_FAMILY {
    tag "$meta.og"
    label 'process_generax'
    stageInMode 'copy' // Must stage in as copy, or OpenMPI will try to contantly read from S3 which causes problems.

    // Exit code 10 = "no valid families" (e.g. invalid starting tree).
    // Skip the OG gracefully rather than crashing the pipeline.
    errorStrategy { task.exitStatus == 10 ? 'ignore' : (task.attempt <= 5 ? 'retry' : 'terminate') }
    maxRetries 5

    container 'arcadiascience/generax_56f3ed0:1.1.3-pigz2.8@sha256:337e8a859f17f7adcd2e2daf32ad4d0c0c267de50e48ee2416d44a261b7b7a9e'

    storeDir "${params.outdir}/reconciliations/generax_per_family"
    publishDir(
        path: "${params.outdir}/gene_family_trees/reconciled",
        mode: params.publish_dir_mode,
        pattern: "*/*_reconciled_gft.newick",
        saveAs: { fn -> fn.split('/')[-1].replace('_reconciled_gft', '_gpf_reconciled') },
    )

    input: // Input is a single large tuple with paths to map-links, tree files, alignments, and the species tree
    tuple val(meta), file(map_link), file(gene_tree), file(alignment), file(species_tree)

    output:
    tuple val(meta), path("${meta.og}/${meta.og}_reconciled_gft.newick")                       , emit: generax_per_fam_gfts
    path "${meta.og}/${meta.og}_full_output.tar.gz"                                            , emit: archive
    path "${meta.og}/_intermediate/${meta.og}_eventCounts.txt"
    path "${meta.og}/_intermediate/${meta.og}_speciesEventCounts.txt"

    when:
    task.ext.when == null || task.ext.when

    // always gets set as the file itself, excluding the path
    script:
    def args = task.ext.args ?: ''
    def og      = "${meta.og}"
    """
    # Populate the family file for this gene family for the
    # analysis with GeneRax
    # We will be using LG+G4+F for all gene families
    echo "[FAMILIES]" > ${og}.family
    echo "- ${og}" >> ${og}.family
    echo "starting_gene_tree = ${gene_tree}" >> ${og}.family
    echo "mapping = ${map_link}" >> ${og}.family
    echo "alignment = $alignment" >> ${og}.family
    echo "subst_model = LG+G4+F" >> ${og}.family

    mpiexec \\
        -np ${task.cpus} \\
        --allow-run-as-root \\
        --use-hwthread-cpus \\
        generax \\
        --species-tree $species_tree \\
        --families ${og}.family \\
        --per-family-rates \\
        --prefix $og \\
        --prune-species-tree \\
        --reconciliation-samples 100 \\
        $args

    # Clean up
    rm -r $og/gene_optimization_*

    # Rename the inferred reconciled gene trees to be named after their corresponding orthogroup
    mv $og/results/$og/geneTree.newick $og/results/$og/${og}_reconciled_gft.newick

    # Extract key files to working directory
    cp $og/results/$og/${og}_reconciled_gft.newick .
    cp $og/reconciliations/${og}_eventCounts.txt .
    cp $og/reconciliations/${og}_speciesEventCounts.txt .

    # Archive full GeneRax output, then replace with clean structure
    set -o pipefail
    tar -cf - $og/ | pigz -p ${task.cpus} -c > ${og}_full_output.tar.gz
    rm -rf $og/
    mkdir -p $og/_intermediate
    mv ${og}_reconciled_gft.newick $og/
    mv ${og}_full_output.tar.gz $og/
    mv ${og}_eventCounts.txt $og/_intermediate/
    mv ${og}_speciesEventCounts.txt $og/_intermediate/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        generax: \$(generax --version | head -n1 | sed 's/.*GeneRax //')
    END_VERSIONS
    """
}
