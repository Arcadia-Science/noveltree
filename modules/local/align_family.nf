process ALIGN_FAMILY {
    tag "${meta.og}"
    cpus { Math.min( 36 * task.attempt, params.max_cpus as int ) }
    time { [[12.h * task.attempt, task.ext.trim_time ?: 0.h].max(), params.max_time as nextflow.util.Duration].min() }
    memory {
        def n = (meta?.n_seq ?: 5000) as long
        def L = (meta?.max_len ?: 500) as long
        def L_aln = L * 3L
        def nCpus = task.cpus as long
        // Progressive alignment: profiles + parallel DP matrices (one per concurrent merge)
        def profile_bytes = n * L_aln * 96L          // 24 symbols × 4 bytes
        def dp_bytes = L_aln * L_aln * 16L
        def parallel_merges = (long) Math.min(nCpus, Math.max(1L, (long) Math.sqrt(n as double)))
        def estimated_gb = Math.max(32L, (long)((profile_bytes + dp_bytes * parallel_merges) / (1024L * 1024L * 1024L)) + 2L)
        def capped_gb = (int) Math.min(estimated_gb, 256L)
        def requested = [capped_gb.GB * task.attempt, task.ext.trim_memory ?: 0.GB].max()
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container { method == "emma" ? params.nt_magus_emma_container : params.family_alignment_container }
    publishDir "${params.outdir}", mode: params.publish_dir_mode
    input:
    tuple val(meta), path(fasta), path(mapping)
    val method

    output:
    tuple val(meta), path("alignments/original/${prefix}_${method}.fa"), emit: msas
    tuple val(meta), env(ALIGNMENT_DIMENSIONS), emit: dimensions
    tuple val(meta), path("alignments/original/species_protein_maps/${prefix}_map.link"), emit: original_map
    tuple val(meta), path("alignments/trimmed/${prefix}_${method}_${params.msa_trimmer}.fa"), optional: true, emit: trimmed
    tuple val(meta), path("alignments/trimmed/species_protein_maps/${prefix}_${method}_map.link"), optional: true, emit: trimmed_map
    path({ method == 'emma' ? "alignments/original/${prefix}_emma.json" : [] }), optional: true
    path({ method == 'emma' ? "alignments/original/${prefix}_emma_full.fa.gz" : [] }), optional: true
    path({ params.msa_trimmer == 'cialign' ? "alignments/trimmed/removed_sites/*" : [] }), optional: true
    path({ params.msa_trimmer == 'cialign' ? "alignments/trimmed/log_files/*" : [] }), optional: true
    tuple val(meta), path("protein_properties/aa-summary-stats/per-family-summaries/aa-physical-properties/${meta.og}_summary_statistics.csv"),
        path("protein_properties/family-counts/${meta.og}.tsv"), optional: true, emit: summary_stats
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-physical-property-sds/${meta.og}_summary_statistics_sd.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-physical-property-autocorr/${meta.og}_summary_statistics_autocorr.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-counts/${meta.og}_aa_composition_counts.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-proportions/${meta.og}_aa_composition_percentages.csv", optional: true

    script:
    prefix = fasta.baseName
    def args = method == 'famsa' ? (task.ext.args ?: '') : ''
    """
    align_family.sh '${method}' '${meta.og}' '${fasta}' '${mapping}' ${task.cpus} \\
        '${params.msa_trimmer}' ${params.min_ungapped_length} ${params.min_num_seq_per_og} ${params.min_num_spp_per_og} ${params.zoogle ?: false} ${args}
    read -r ALIGNMENT_DIMENSIONS < alignment_dimensions.tsv
    export ALIGNMENT_DIMENSIONS
    """
}

// ALIGN_FAMILY with --immediate_fallback: the primary aligners' last attempt reports a failure
// as an output instead of failing, so the family reaches FAMSA without waiting for the rest of
// its tier. A separate process, because Nextflow's task cache key includes the text of the
// script block: editing ALIGN_FAMILY would make runs started without the setting align every
// family again on -resume. Directives and outputs match ALIGN_FAMILY apart from the reporting
// (tests/test_align_family_processes.py checks this).
process ALIGN_FAMILY_REPORTING {
    tag "${meta.og}"
    cpus { Math.min( 36 * task.attempt, params.max_cpus as int ) }
    time { [[12.h * task.attempt, task.ext.trim_time ?: 0.h].max(), params.max_time as nextflow.util.Duration].min() }
    memory {
        def n = (meta?.n_seq ?: 5000) as long
        def L = (meta?.max_len ?: 500) as long
        def L_aln = L * 3L
        def nCpus = task.cpus as long
        // Progressive alignment: profiles + parallel DP matrices (one per concurrent merge)
        def profile_bytes = n * L_aln * 96L          // 24 symbols × 4 bytes
        def dp_bytes = L_aln * L_aln * 16L
        def parallel_merges = (long) Math.min(nCpus, Math.max(1L, (long) Math.sqrt(n as double)))
        def estimated_gb = Math.max(32L, (long)((profile_bytes + dp_bytes * parallel_merges) / (1024L * 1024L * 1024L)) + 2L)
        def capped_gb = (int) Math.min(estimated_gb, 256L)
        def requested = [capped_gb.GB * task.attempt, task.ext.trim_memory ?: 0.GB].max()
        def max_mem = params.max_memory as nextflow.util.MemoryUnit
        requested.compareTo(max_mem) > 0 ? max_mem : requested
    }

    container { method == "emma" ? params.nt_magus_emma_container : params.family_alignment_container }
    publishDir "${params.outdir}", mode: params.publish_dir_mode
    input:
    tuple val(meta), path(fasta), path(mapping)
    val method

    output:
    // Optional only for a reported primary failure; otherwise the script stops if any is missing.
    tuple val(meta), path("alignments/original/${prefix}_${method}.fa"), optional: true, emit: msas
    tuple val(meta), env(ALIGNMENT_DIMENSIONS), optional: true, emit: dimensions
    tuple val(meta), path("alignments/original/species_protein_maps/${prefix}_map.link"), optional: true, emit: original_map
    tuple val(meta), path("alignments/fallback_events/${meta.og}.tsv"), optional: true, emit: primary_failed
    tuple val(meta), path("alignments/trimmed/${prefix}_${method}_${params.msa_trimmer}.fa"), optional: true, emit: trimmed
    tuple val(meta), path("alignments/trimmed/species_protein_maps/${prefix}_${method}_map.link"), optional: true, emit: trimmed_map
    path({ method == 'emma' ? "alignments/original/${prefix}_emma.json" : [] }), optional: true
    path({ method == 'emma' ? "alignments/original/${prefix}_emma_full.fa.gz" : [] }), optional: true
    path({ params.msa_trimmer == 'cialign' ? "alignments/trimmed/removed_sites/*" : [] }), optional: true
    path({ params.msa_trimmer == 'cialign' ? "alignments/trimmed/log_files/*" : [] }), optional: true
    tuple val(meta), path("protein_properties/aa-summary-stats/per-family-summaries/aa-physical-properties/${meta.og}_summary_statistics.csv"),
        path("protein_properties/family-counts/${meta.og}.tsv"), optional: true, emit: summary_stats
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-physical-property-sds/${meta.og}_summary_statistics_sd.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-physical-property-autocorr/${meta.og}_summary_statistics_autocorr.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-counts/${meta.og}_aa_composition_counts.csv", optional: true
    path "protein_properties/aa-summary-stats/per-family-summaries/aa-proportions/${meta.og}_aa_composition_percentages.csv", optional: true

    script:
    prefix = fasta.baseName
    def args = method == 'famsa' ? (task.ext.args ?: '') : ''
    // The last attempt of a primary aligner reports a failure as an output instead of failing.
    def report = method != 'famsa' && task.attempt > (task.maxRetries ?: 0)
    def reportSetup = report ? "export PRIMARY_FAILURE_REPORT=1 PRIMARY_FAILURE_ATTEMPT=${task.attempt} PRIMARY_FAILURE_ALIGNER='${method == 'emma' ? 'NT-MAGUS-EMMA' : 'MAFFT'}'\n    " : ''
    // A reported failure leaves ALIGNMENT_DIMENSIONS empty. The script must still reach its end,
    // where Nextflow records environment outputs in .command.env.
    def reportCheck = report ? "[[ -e alignments/fallback_events/${meta.og}.tsv ]] || " : ''
    """
    ${reportSetup}align_family.sh '${method}' '${meta.og}' '${fasta}' '${mapping}' ${task.cpus} \\
        '${params.msa_trimmer}' ${params.min_ungapped_length} ${params.min_num_seq_per_og} ${params.min_num_spp_per_og} ${params.zoogle ?: false} ${args}
    ${reportCheck}read -r ALIGNMENT_DIMENSIONS < alignment_dimensions.tsv
    export ALIGNMENT_DIMENSIONS
    """
}
