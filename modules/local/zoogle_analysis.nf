// Memory for scoring one family of n proteins. Dense distance and covariance
// matrices grow with the square of family size, so requests rise in tiers.
// Zoogle 1.3.1 scoring image, unless --zoogle_scoring_container names another.
def zoogleScoringImage() {
    params.zoogle_scoring_container ?: 'arcadiascience/zoogle@sha256:bab3850ff7aa60e8ac1b7305468bf932aedbd249180a96765f966fe1177e3efc'
}

def zoogleMemory(long n, int attempt, limit) {
    def gib
    if (n <= 0)           gib = 8
    else if (n <= 500)    gib = 4
    else if (n <= 1000)   gib = 8
    else if (n <= 2500)   gib = 24
    else if (n <= 5000)   gib = 64
    else if (n <= 10000)  gib = 192
    else {
        def scale = n / 10000.0d
        gib = Math.ceil(192 * scale * scale)
        if (gib > limit.toGiga()) return limit
    }
    def requested = (gib as long).GB * attempt
    requested.compareTo(limit) > 0 ? limit : requested
}

// Families in one memory tier share a bundle, so a bundle requests no more than its largest family needs.
def zoogleMemoryTier(long n) {
    [0, 500, 1000, 2500, 5000, 10000].findIndexOf { n <= it }
}

// A retry after an out-of-memory exit doubles the previous request; other retries keep it.
def zoogleRetryMemory(task, long n, limit) {
    if (task.attempt > 1 && workflow.nextflow.version.matches('>=24.10.0')) {
        def previous = new nextflow.util.MemoryUnit(task.previousTrace.memory as long)
        def requested = task.previousTrace.exit == 137 ? previous * 2 : previous
        return requested.compareTo(limit) > 0 ? limit : requested
    }
    // Releases before 24.10 lack the previous task trace; retain their per-attempt scaling.
    zoogleMemory(n, task.attempt, limit)
}

// The universal outputs every scored family has. A family with all of them in the
// results folder is complete; storeDir uses the same rule for single-family jobs.
def zoogleRequiredOutputs(String og) {
    ["phylo-corrected-data/${og}_phylo_corr_dat.tsv", "protein-dist-mats/${og}_protein_dists.tsv",
     "protein-phylo-dist-mats/${og}_phylo_dists.tsv", "centroid-dists/${og}_centroid_dists.tsv",
     "centroid-summary-tables/${og}_centroid_summary_table.tsv"]
}

def zoogleStored(String og) {
    zoogleRequiredOutputs(og).every { file("${params.outdir}/zoogle/${it}").exists() }
}

// R code that scores one family whose inputs are in the working directory.
def zoogleRScript(String og, String gene_tree, String orthologs_file, String paralogs_file, ref_species, int cpus, String process) {
    """\
    library(zoogleKernels)
    options(mc.cores = ${cpus})

    # Enable error tracing
    options(error = function() {
        allocation_failed <- grepl("cannot allocate|std::bad_alloc|vector memory exhausted|out of memory", geterrmessage(), ignore.case = TRUE)
        # A fork that disappears may have been killed under memory pressure.
        worker_lost <- grepl("Distance worker exited without a result", geterrmessage(), fixed = TRUE)
        traceback(2)
        quit(status = if (allocation_failed || worker_lost) 137L else 1L)
    })

    # Save the work directory path where input files are staged
    work_dir <- getwd()
    cat("Work directory:", work_dir, "\\n")

    # The scoring scripts source their R dependencies relative to /opt/zoogle.
    setwd("/opt/zoogle")
    cat("Sourcing R scripts from /opt/zoogle...\\n")
    source("phylo_multivariate_distance_functions.R")
    source("protein_dist_permutation_tests.R")
    source("simple_protein_dist_signif_tests.R")
    source("protein_distance_calculation_functions.R")
    cat("Scripts sourced successfully\\n")

    # Change back to work directory where input files are
    setwd(work_dir)
    cat("Changed back to work directory\\n")

    # Prepare gene family info as named vector
    gene_family <- c(
        family = "${og}",
        gft = "${gene_tree}"
    )

    # Call the main function
    # Note: gene_family["family"] is the OG name, script expects aa_stat_basedir/OG_summary_statistics.csv
    # We need to point to current dir since Nextflow stages the file here
    genefam_aa_conservation(
        gene_family = gene_family,
        ref_spp = "${ref_species}",
        aa_stat_basedir = "",
        keep_stats = c("molecular_weight", "aromaticity", "instability", "flexibility",
                       "gravy_bm", "isoelectric_point", "charge_at_pH_7", "helix_fract",
                       "sheet_fract", "molar_ext_coef_cysteines"),
        out_dir = ".",
        orthologs_path = "${orthologs_file}",
        paralogs_path  = "${paralogs_file}"
    )

    # Create versions file
    writeLines(
        c(
            '"${process}":',
            paste0('    R: "', R.version.string, '"'),
            paste0('    Rcpp: "', packageVersion("Rcpp"), '"'),
            paste0('    RcppArmadillo: "', packageVersion("RcppArmadillo"), '"'),
            paste0('    ape: "', packageVersion("ape"), '"'),
            paste0('    phytools: "', packageVersion("phytools"), '"'),
            paste0('    geiger: "', packageVersion("geiger"), '"')
        ),
        "versions.yml"
    )
    """.stripIndent()
}

process ZOOGLE_ANALYSIS {
    tag "${meta.og}"

    cpus { Math.min(2, params.max_cpus as int) }
    time { 6.h * task.attempt }
    memory { zoogleRetryMemory(task, (meta.n_seq ?: 0) as long, params.max_memory as nextflow.util.MemoryUnit) }
    maxForks params.zoogle_max_forks ?: 0

    container { zoogleScoringImage() }

    storeDir "${params.outdir}/zoogle"

    input:
    tuple val(meta), path(gene_tree), path(phys_props_file),
          path(orthologs_file), path(paralogs_file)
    val ref_species

    output:
    // Universal outputs (always produced)
    path "phylo-corrected-data/${meta.og}_phylo_corr_dat.tsv"           , emit: phylo_corrected_data
    path "protein-dist-mats/${meta.og}_protein_dists.tsv"               , emit: protein_dist_mat
    path "protein-phylo-dist-mats/${meta.og}_phylo_dists.tsv"           , emit: prot_phylo_dists
    path "centroid-dists/${meta.og}_centroid_dists.tsv"                  , emit: centroid_dists
    path "centroid-summary-tables/${meta.og}_centroid_summary_table.tsv" , emit: centroid_summary
    // Reference-specific outputs (only when ref species is present in family)
    path "protein-dists-to-reference/${meta.og}_protein_dists.tsv"      , emit: prot_dists_to_ref, optional: true
    path "species-dists-to-reference/${meta.og}_species_dists.tsv"      , emit: spp_dists_to_ref, optional: true
    path "protein-pvals/${meta.og}_protein_reference_dist_pvals.tsv"    , emit: protein_pvals, optional: true
    path "species-pvals/${meta.og}_species_reference_dist_pvals.tsv"    , emit: species_pvals, optional: true
    path "pairwise-protein-dist-perm-test/${meta.og}_protein_protein_dist_permutation_test.tsv" , emit: per_protein_dist_res, optional: true
    path "final_protein_pair_summary_tables/${meta.og}_final_summary_table.tsv" , emit: final_summary_table, optional: true

    when:
    task.ext.when == null || task.ext.when

    script:
    "#!/usr/bin/env -S OPENBLAS_NUM_THREADS=${task.cpus} Rscript\n" +
        zoogleRScript(meta.og, gene_tree.name, orthologs_file ? orthologs_file.name : '', paralogs_file ? paralogs_file.name : '', ref_species, task.cpus, task.process)
}

// Scores several small families in one container, one R process per family, so
// each family pays no container start-up or scheduling of its own. A family that
// fails here leaves no outputs and is listed in bundle_status.tsv with its exit
// status; the ZOOGLE subworkflow then scores it alone with ZOOGLE_ANALYSIS, which
// keeps that family's retries and memory increases.
process ZOOGLE_ANALYSIS_BUNDLE {
    tag "${bundle_id}"

    cpus { Math.min(2, params.max_cpus as int) }
    time { 6.h * task.attempt }
    memory { zoogleRetryMemory(task, metas.collect { (it.n_seq ?: 0) as long }.max(), params.max_memory as nextflow.util.MemoryUnit) }
    maxForks params.zoogle_max_forks ?: 0

    container { zoogleScoringImage() }

    // Same layout as the single-family storeDir: <outdir>/zoogle/<output type>/<family>_*.tsv
    publishDir "${params.outdir}/zoogle", mode: params.publish_dir_mode, saveAs: { it.contains('/') ? it : null }

    input:
    tuple val(bundle_id), val(metas), path(gene_trees), path(phys_props_files),
          path(orthologs_files), path(paralogs_files)
    val ref_species

    output:
    path "phylo-corrected-data/*"             , optional: true
    path "protein-dist-mats/*"                , optional: true
    path "protein-phylo-dist-mats/*"          , optional: true
    path "centroid-dists/*"                   , optional: true
    path "centroid-summary-tables/*"          , optional: true
    path "protein-dists-to-reference/*"       , optional: true
    path "species-dists-to-reference/*"       , optional: true
    path "protein-pvals/*"                    , optional: true
    path "species-pvals/*"                    , optional: true
    path "pairwise-protein-dist-perm-test/*"  , optional: true
    path "final_protein_pair_summary_tables/*", optional: true
    tuple val(bundle_id), path("bundle_status.tsv"), emit: status

    when:
    task.ext.when == null || task.ext.when

    script:
    def trees = [gene_trees].flatten()
    def orthologs = [orthologs_files].flatten()
    def paralogs = [paralogs_files].flatten()
    def scoring = metas.withIndex().collect { meta, i ->
        [
            "cat > 'score_${meta.og}.R' <<'ZOOGLE_R_SCRIPT'",
            zoogleRScript(meta.og, trees[i].name, orthologs[i]?.name ?: '', paralogs[i]?.name ?: '', ref_species, task.cpus, task.process).trim(),
            "ZOOGLE_R_SCRIPT",
            "score_family '${meta.og}'",
        ].join('\n')
    }.join('\n\n')
    [
        "outputs='phylo-corrected-data protein-dist-mats protein-phylo-dist-mats centroid-dists centroid-summary-tables protein-dists-to-reference species-dists-to-reference protein-pvals species-pvals pairwise-protein-dist-perm-test final_protein_pair_summary_tables'",
        "printf 'family\\texit_status\\n' > bundle_status.tsv",
        "score_family() {",
        "    local og=\$1 status=0",
        "    echo \"Scoring \$og\"",
        "    OPENBLAS_NUM_THREADS=${task.cpus} Rscript \"score_\$og.R\" > \"\$og.log\" 2>&1 || status=\$?",
        "    cat \"\$og.log\"",
        "    if [ \"\$status\" -ne 0 ]; then",
        "        # Leave nothing half-written; the family is scored again on its own.",
        "        for output in \$outputs; do rm -f \"\$output/\${og}_\"*; done",
        "        echo \"Scoring \$og failed with exit status \$status; it will be scored again on its own.\" >&2",
        "    fi",
        "    printf '%s\\t%s\\n' \"\$og\" \"\$status\" >> bundle_status.tsv",
        "}",
        "",
        scoring,
        "",
    ].join('\n')
}
