process ZOOGLE_ANALYSIS {
    tag "${meta.og}"

    cpus { Math.min(2, params.max_cpus as int) }
    time { 6.h * task.attempt }
    memory {
        def limit = params.max_memory as nextflow.util.MemoryUnit
        if (task.attempt > 1 && workflow.nextflow.version.matches('>=24.10.0')) {
            def previous = new nextflow.util.MemoryUnit(task.previousTrace.memory as long)
            def requested = task.previousTrace.exit == 137 ? previous * 2 : previous
            return requested.compareTo(limit) > 0 ? limit : requested
        }
        def n = (meta.n_seq ?: 0) as long
        def gib
        if (n <= 0)           gib = 8
        else if (n <= 500)    gib = 4
        else if (n <= 1000)   gib = 8
        else if (n <= 2500)   gib = 24
        else if (n <= 5000)   gib = 64
        else if (n <= 10000)  gib = 192
        else {
            // Dense distance and covariance matrices grow with the square of family size.
            def scale = n / 10000.0d
            gib = Math.ceil(192 * scale * scale)
            if (gib > limit.toGiga()) return limit
        }
        // Releases before 24.10 lack the previous task trace; retain their per-attempt scaling.
        def requested = (gib as long).GB * task.attempt
        requested.compareTo(limit) > 0 ? limit : requested
    }

    container 'arcadiascience/zoogle@sha256:bab3850ff7aa60e8ac1b7305468bf932aedbd249180a96765f966fe1177e3efc'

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
    """
    #!/usr/bin/env -S OPENBLAS_NUM_THREADS=${task.cpus} Rscript
    library(zoogleKernels)
    options(mc.cores = ${task.cpus})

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
        family = "${meta.og}",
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
            '"${task.process}":',
            paste0('    R: "', R.version.string, '"'),
            paste0('    Rcpp: "', packageVersion("Rcpp"), '"'),
            paste0('    RcppArmadillo: "', packageVersion("RcppArmadillo"), '"'),
            paste0('    ape: "', packageVersion("ape"), '"'),
            paste0('    phytools: "', packageVersion("phytools"), '"'),
            paste0('    geiger: "', packageVersion("geiger"), '"')
        ),
        "versions.yml"
    )
    """
}
