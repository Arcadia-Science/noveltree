def speciesPairName(query, database, speciesNames) {
    def queryName = speciesNames[query.simpleName - 'Species'] ?: query.simpleName
    def targetName = speciesNames[database.simpleName - 'diamondDBSpecies'] ?: database.simpleName
    return "${queryName}_vs_${targetName}"
}

process DIAMOND_BLASTP {
    // Modified from nf-core to flexibly handle application to both complete and mcl-test datasets

    tag { speciesPairName(fasta, db, species_context.names) }
    label 'process_diamond'

    storeDir {
        def root = dataset == 'mcl_test' ? "${params.outdir}/mcl_test" : params.outdir
        if (!keep_pairs) return "${root}/diamond_pending/${species_context.signature}/${dataset}_${fasta.simpleName - 'Species'}"
        "${root}/blast/${speciesPairName(fasta, db, species_context.names)}"
    }

    conda (params.enable_conda ? "bioconda::diamond=2.0.15" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/diamond:2.0.15--hb97b32f_0' :
        'quay.io/biocontainers/diamond:2.0.15--hb97b32f_0' }"

    input:
    file(fasta)
    each file(db)
    val dataset
    val species_context
    val keep_pairs

    output:
    path(result_name), emit: txt
    path "versions.yml", optional: true, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args ?: ''
    def query = fasta.simpleName - 'Species'
    def target = db.simpleName - 'diamondDBSpecies'
    def prefix = dataset == 'mcl_test' ? 'TestBlast' : 'Blast'
    def out_name = "${prefix}${query}_${target}.txt"
    result_name = "${out_name}.gz"
    """
    diamond \\
        blastp \\
        --out $out_name \\
        --outfmt 6 \\
        --threads ${task.cpus} \\
        --query $fasta \\
        --compress 1 \\
        --db $db \\
        $args

    if [[ "${keep_pairs}" == true ]]; then
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: \$(diamond --version 2>&1 | tail -n 1 | sed 's/^diamond version //')
    END_VERSIONS
    fi
    """
}

// Search one query against several target databases in one job, one DIAMOND
// command per pair exactly as DIAMOND_BLASTP runs it. Each result is published
// to the same per-query checkpoint folder DIAMOND_BLASTP uses, so a plain
// relaunch reuses finished pairs whichever process wrote them.
process DIAMOND_BLASTP_GROUP {
    tag "${species_context.names[query] ?: query} x${[dbs].flatten().size()}"
    label 'process_diamond'

    conda (params.enable_conda ? "bioconda::diamond=2.0.15" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/diamond:2.0.15--hb97b32f_0' :
        'quay.io/biocontainers/diamond:2.0.15--hb97b32f_0' }"

    input:
    tuple val(query), path(fasta), path(dbs)
    val dataset
    val species_context

    output:
    path("${prefix}${query}_*.txt.gz"), emit: txt

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = dataset == 'mcl_test' ? 'TestBlast' : 'Blast'
    def searches = [dbs].flatten().collect { db ->
        def target = db.simpleName - 'diamondDBSpecies'
        def out_name = "${prefix}${query}_${target}.txt"
        """
        diamond \\
            blastp \\
            --out ${out_name} \\
            --outfmt 6 \\
            --threads ${task.cpus} \\
            --query ${fasta} \\
            --compress 1 \\
            --db ${db} \\
            ${args}
        """.stripIndent()
    }
    searches.join('\n')
}
