process ASTRAL_PRO3 {
    label 'process_high'
    container 'quay.io/biocontainers/aster@sha256:c96919ae0193de31eb43e158e3ad383729679febf42448593199ac955680a23f'
    publishDir "${params.outdir}/species_trees/astral-pro3", mode: params.publish_dir_mode
    input:
    path bundles
    output:
    path 'astral_quartets.newick', emit: tree
    path 'astral.log'
    script:
    """
    for archive in speciesrax_inputs_*.tar; do tar -xf "\$archive"; done
    awk -F '\t' 'FNR > 1 {print \$2,\$3}' speciesrax_inputs_*.tsv | sort > staged.txt
    cut -d ' ' -f1 staged.txt | xargs awk '1' > families.nwk
    cut -d ' ' -f2 staged.txt | xargs awk '1' > families.map
    astral-pro3 -t ${task.cpus} -u 2 --length SULength -a families.map -o astral_quartets.newick families.nwk 2> astral.log
    """
}

process PREPARE_SPECIES_TREE {
    label 'process_single'
    container 'quay.io/biocontainers/biopython@sha256:3d7918f3263e7ee3f379ce926c09b9e569d21109c342db59def27c4be6e06904'
    publishDir "${params.outdir}/species_trees/time_calibrated", mode: params.publish_dir_mode,
        pattern: 'time_calibrated_species_tree.newick'
    input:
    path source, stageAs: 'input_species_tree'
    val names
    val supplied
    output:
    path output_name, emit: tree
    script:
    output_name = supplied ? 'time_calibrated_species_tree.newick' : 'astral.newick'
    """
    prepare_species_tree.py ${supplied ? '--supplied' : ''} '${source}' '${output_name}' ${names.collect { "'${it}'" }.join(' ')}
    """
}

process ROOT_ASTRAL_TREE {
    cpus { bundles ? Math.min(16, params.max_cpus as int) : 1 }
    memory { [bundles ? 32.GB * task.attempt : 2.GB, params.max_memory as nextflow.util.MemoryUnit].min() }
    container 'arcadiascience/generax_56f3ed0:1.1.4'
    publishDir "${params.outdir}/species_trees/astral-pro3", mode: params.publish_dir_mode
    input:
    path tree
    tuple path(reference), path(bundles)
    val outgroups
    output:
    path 'inferred_species_tree.newick', emit: tree
    path 'species_tree_root_qc.tsv'
    script:
    if (outgroups != 'none') {
        return "root_species_tree_from_outgroups.py --species-tree '${tree}' --outgroups '${outgroups}' --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv"
    }
    if (reference) {
        return "root_species_tree_from_reference.py --species-tree '${tree}' --reference-chronogram '${reference}' --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv"
    }
    """
    for archive in speciesrax_inputs_*.tar; do tar -xf "\$archive"; done
    awk -F '\t' 'BEGIN{print "[FAMILIES]"} FNR>1 {print "- " \$1 "\\nstarting_gene_tree = " \$2 "\\nmapping = " \$3}' speciesrax_inputs_*.tsv > families.txt
    mpiexec --allow-run-as-root --use-hwthread-cpus -np ${task.cpus} generax \
        --species-tree '${tree}' --families families.txt --strategy SKIP --rec-model UndatedDTL \
        --si-strategy REROOT --do-not-reconcile --prefix rooted
    side=\$(python3 -c 'from Bio import Phylo; print(",".join(n.name for n in Phylo.read("rooted/species_trees/inferred_species_tree.newick","newick").root.clades[0].get_terminals()))')
    root_species_tree_from_outgroups.py --species-tree '${tree}' \
        --outgroups "\$side" \
        --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv
    printf 'root_source\tSpeciesRax\n' >> species_tree_root_qc.tsv
    """
}

// --species_tree_fast: ASTRAL_PRO3 with a CPU request sized to its input. It runs the same
// number of threads as ASTRAL_PRO3 (task.ext.threads, set in conf/modules.config), so the tree
// is the same: ASTER deals gene trees to threads by their order and adds the threads' scores in
// thread order, so its result depends on the thread count, not on the CPUs it gets.
process ASTRAL_PRO3_SIZED {
    label 'process_high'
    container 'quay.io/biocontainers/aster@sha256:c96919ae0193de31eb43e158e3ad383729679febf42448593199ac955680a23f'
    publishDir "${params.outdir}/species_trees/astral-pro3", mode: params.publish_dir_mode
    input:
    path bundles
    output:
    path 'astral_quartets.newick', emit: tree
    path 'astral.log'
    script:
    def threads = task.ext.threads ?: task.cpus
    """
    for archive in speciesrax_inputs_*.tar; do tar -xf "\$archive"; done
    awk -F '\t' 'FNR > 1 {print \$2,\$3}' speciesrax_inputs_*.tsv | sort > staged.txt
    cut -d ' ' -f1 staged.txt | xargs awk '1' > families.nwk
    cut -d ' ' -f2 staged.txt | xargs awk '1' > families.map
    astral-pro3 -t ${threads} -u 2 --length SULength -a families.map -o astral_quartets.newick families.nwk 2> astral.log
    """
}

// --species_tree_fast: PREPARE_SPECIES_TREE and ROOT_ASTRAL_TREE in one job, with the same
// scripts, file names and requests. It uses ROOT_ASTRAL_TREE's image; its Biopython 1.83 reads
// and writes Newick as the 1.84 in PREPARE_SPECIES_TREE's image does (1.84 changed no Newick code).
process PREPARE_AND_ROOT_ASTRAL_TREE {
    cpus { bundles ? Math.min(16, params.max_cpus as int) : 1 }
    memory { [bundles ? 32.GB * task.attempt : 2.GB * task.attempt, params.max_memory as nextflow.util.MemoryUnit].min() }
    container 'arcadiascience/generax_56f3ed0:1.1.4'
    publishDir "${params.outdir}/species_trees/astral-pro3", mode: params.publish_dir_mode
    input:
    path source, stageAs: 'input_species_tree'
    val names
    tuple path(reference), path(bundles)
    val outgroups
    output:
    path 'inferred_species_tree.newick', emit: tree
    path 'species_tree_root_qc.tsv'
    script:
    def tree = 'astral.newick'
    def prepare = "prepare_species_tree.py '${source}' '${tree}' ${names.collect { "'${it}'" }.join(' ')}"
    if (outgroups != 'none') {
        return "${prepare}\nroot_species_tree_from_outgroups.py --species-tree '${tree}' --outgroups '${outgroups}' --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv"
    }
    if (reference) {
        return "${prepare}\nroot_species_tree_from_reference.py --species-tree '${tree}' --reference-chronogram '${reference}' --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv"
    }
    """
    ${prepare}
    for archive in speciesrax_inputs_*.tar; do tar -xf "\$archive"; done
    awk -F '\t' 'BEGIN{print "[FAMILIES]"} FNR>1 {print "- " \$1 "\\nstarting_gene_tree = " \$2 "\\nmapping = " \$3}' speciesrax_inputs_*.tsv > families.txt
    mpiexec --allow-run-as-root --use-hwthread-cpus -np ${task.cpus} generax \
        --species-tree '${tree}' --families families.txt --strategy SKIP --rec-model UndatedDTL \
        --si-strategy REROOT --do-not-reconcile --prefix rooted
    side=\$(python3 -c 'from Bio import Phylo; print(",".join(n.name for n in Phylo.read("rooted/species_trees/inferred_species_tree.newick","newick").root.clades[0].get_terminals()))')
    root_species_tree_from_outgroups.py --species-tree '${tree}' \
        --outgroups "\$side" \
        --output inferred_species_tree.newick --qc-output species_tree_root_qc.tsv
    printf 'root_source\tSpeciesRax\n' >> species_tree_root_qc.tsv
    """
}
