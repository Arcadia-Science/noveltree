# Load the necessary libraries
require(dplyr)
require(phytools)
if (!require(zoogleKernels, quietly = TRUE)) {
  Rcpp::sourceCpp("calculate_dist_stats.cpp")
}
source("centroid_distance_functions.R")

# build_relationship_lookup:
# Read ortholog/paralog TSV files and build a lookup table
# keyed by gene1|||gene2 pairs (both orderings) for fast matching.
# With `keep_genes`, only rows naming at least one of those genes are kept,
# in their original order. The files are read a block of rows at a time, so a
# giant family's full list of pairs is never held in memory.
build_relationship_lookup <- function(orthologs_path, paralogs_path,
                                      keep_genes = NULL, rows_per_read = 1000000L) {
  read_rel <- function(path, label) {
    con <- file(path, "r")
    on.exit(close(con))
    header <- make.names(strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1]], unique = TRUE)
    kept <- list()
    repeat {
      df <- tryCatch(
        read.delim(con, header = FALSE, col.names = header, nrows = rows_per_read,
                   colClasses = "character"),
        error = function(e) if (grepl("no lines available", conditionMessage(e))) NULL else stop(e))
      if (is.null(df) || nrow(df) == 0) break
      df <- df[, c("gene1", "gene2"), drop = FALSE]
      if (!is.null(keep_genes)) {
        df <- df[df$gene1 %in% keep_genes | df$gene2 %in% keep_genes, , drop = FALSE]
      }
      kept[[length(kept) + 1L]] <- df
    }
    df <- do.call(rbind, c(list(data.frame(gene1 = character(0), gene2 = character(0))), kept))
    if (nrow(df) == 0) return(data.frame(key = character(0), relationship = character(0)))
    data.frame(
      key = c(paste(df$gene1, df$gene2, sep = "|||"),
              paste(df$gene2, df$gene1, sep = "|||")),
      relationship = label,
      stringsAsFactors = FALSE
    )
  }
  rbind(
    read_rel(orthologs_path, "ortholog"),
    read_rel(paralogs_path, "paralog")
  )
}

# calc_universal_dists:
# Compute phylo-GLS transformed data, pairwise Mahalanobis distances,
# inverse covariance, centroid distances, and cophenetic distances.
# Runs on ALL gene families regardless of reference species.
calc_universal_dists <-
  function(gene_family, gf_stats_path, keep_stats, out_dir) {
    # Prep output directories for universal outputs
    dir.create(paste0(out_dir, "/protein-dist-mats/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/protein-phylo-dist-mats/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/phylo-corrected-data/"),
               recursive = TRUE, showWarnings = FALSE)

    # Read in the gene family protein stats and tree
    gf_stats <- as.matrix(read.csv(gf_stats_path, row.names = 1))
    gf_tree <- ape::read.tree(gene_family["gft"])

    # Make sure that the sequences in each match
    gf_stats <-
      gf_stats[which(rownames(gf_stats) %in% gf_tree$tip.label), keep_stats]
    gf_stats <-
      gf_stats[match(gf_tree$tip.label, rownames(gf_stats)), ]

    # Scale the data
    gf_stats <- apply(gf_stats, 2, scale)
    rownames(gf_stats) <- gf_tree$tip.label

    # Check if any columns have been replaced with NaN's due to all
    # values in the original matrix being zero, and replace these with 0.
    gf_stats[, which(colSums(!is.finite(gf_stats)) == nrow(gf_stats))] <- 0
    gf_stats <- na.omit(gf_stats)
    gf_tree <- ape::keep.tip(gf_tree, rownames(gf_stats))

    # And add a small value to the tree edge lengths to ensure it plays
    # nicely in the case that there are any zero-branch lengths. This
    # number is based on the smallest branch lengths typically inferred
    # by phylogenetic software.
    if (min(gf_tree$edge.length) == 0) {
      gf_tree$edge.length <- gf_tree$edge.length + 1e-6
    }

    # Now calculate the pairwise mahalanobis distances between proteins,
    # using a phylogenetic GLS transformation of the protein features,
    # effectively giving us the residual trait variation after removing
    # the variance explained by phylogeny (evolutionary history) alone.
    transf_data <-
      phylo_gls_transform(gf_stats, gf_tree) # nolint

    # Note that when calculating the mahalanobis distances, the traits
    # should be stored in columns
    dist_mat <-
      pairwise_mahalanobis(transf_data) # nolint

    # Compute inverse covariance for centroid distance calculation
    inv_cov <- compute_inverse_covariance(transf_data) # nolint

    # Compute centroid distances for all proteins
    centroid_results <- calc_centroid_dists(transf_data, inv_cov, gf_tree)

    # Get the phylogenetic distance matrix
    prot_phylo_dists <- ape::cophenetic.phylo(gf_tree)

    return(list(
      transf_data = transf_data,
      dist_mat = dist_mat,
      prot_phylo_dists = prot_phylo_dists,
      inv_cov = inv_cov,
      centroid_results = centroid_results,
      gf_tree = gf_tree
    ))
  }

# calc_ref_dists:
# Compute reference-specific distances, permutation tests, z-scores,
# Wilcoxon tests, and final summary table. Only called when the
# reference species has proteins in the gene family.
calc_ref_dists <-
  function(universal_results, ref_spp, gene_family, out_dir,
           orthologs_path = NULL, paralogs_path = NULL) {
    # Prep output directories for reference-specific outputs
    dir.create(paste0(out_dir, "/protein-dists-to-reference/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/species-dists-to-reference/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/protein-pvals/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/species-pvals/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/pairwise-protein-dist-perm-test/"),
               recursive = TRUE, showWarnings = FALSE)
    dir.create(paste0(out_dir, "/final_protein_pair_summary_tables/"),
               recursive = TRUE, showWarnings = FALSE)

    dist_mat <- universal_results$dist_mat
    prot_phylo_dists <- universal_results$prot_phylo_dists

    # Pull out the distances between each species and our reference species
    focal_dists_idx <- which(grepl(ref_spp, rownames(dist_mat)))
    focal_dists <- dist_mat[-focal_dists_idx, focal_dists_idx, drop = FALSE]
    focal_prots <- rownames(focal_dists)

    # Conduct permutation tests to assess whether individual non-reference
    # species / reference species protein pairs are significantly less
    # dissimilar than expected.
    per_prot_dist_res <-
      dist_permute_test(dist_mat, focal_dists, n_permutations = 10000) # nolint

    # For each gene family, obtain the mean, median, and SD of the
    # distances to reference proteins
    stats_list <-
      calculate_dist_stats(focal_dists) # nolint
    focal_stats <- do.call(cbind, stats_list)
    dimnames(focal_stats) <-
      list(focal_prots, paste0(names(stats_list), "_dist_to_ref"))
    focal_dist_prot_res <-
      data.frame(protein = focal_prots, focal_stats, row.names = NULL)
    focal_dist_spp_res <-
      data.frame(species = gsub("_[^_]+$", "", focal_prots),
                 focal_stats, row.names = NULL)

    # Summarize the data getting the mean of each stat for each species
    obs_spp_dists <-
      data.frame(cbind(n_proteins =
                         summary(as.factor(focal_dist_spp_res$species)),
                       aggregate(focal_dist_spp_res[, -1],
                                 by = list(species =
                                             focal_dist_spp_res$species),
                                 mean))[c(2, 1, 3:6)],
                 row.names = NULL)

    # Test how significantly similar proteins are to reference versions
    # (needs >= 3 non-ref proteins for meaningful z-scores):
    per_prot_signif <- if (nrow(focal_dist_prot_res) >= 3) {
      get_prot_zscore_pvals(focal_dist_prot_res) # nolint
    } else {
      NULL
    }

    # Test the extent to which species are unusually similar to reference
    # (needs >= 2 non-ref species with >= 2 proteins each for Wilcoxon):
    nonref_spp_counts <- table(focal_dist_spp_res$species)
    per_spp_signif <- if (sum(nonref_spp_counts >= 2) >= 2) {
      per_spp_wilcox(focal_dist_spp_res) # nolint
    } else {
      NULL
    }

    # Identify the non-reference species for each protein pair
    nonref_spp <-
      gsub("_[^_]+$", "", per_prot_dist_res$observation)

    # Extract protein IDs
    nonref_prot <-
      gsub(".*\\_", "", per_prot_dist_res$observation) |>
      gsub(pattern = "\\|\\.p", replacement = "\\.p") |>
      gsub(pattern = "^[^|]*\\|", replacement = "") |>
      gsub(pattern = "\\|.*", replacement = "")
    ref_prot <-
      gsub(pattern = "^[^|]*\\|", replacement = "",
           per_prot_dist_res$reference) |>
      gsub(pattern = "\\|.*", replacement = "")

    # Get pairwise phylogenetic distances among proteins, looking up all
    # pairs at once by row and column position
    phylo_index <- cbind(match(per_prot_dist_res$observation, rownames(prot_phylo_dists)),
                         match(per_prot_dist_res$reference, colnames(prot_phylo_dists)))
    if (anyNA(phylo_index)) stop("Protein missing from the phylogenetic distance matrix", call. = FALSE)
    phyl_dists <- prot_phylo_dists[phylo_index]

    # Look up evolutionary relationship for each protein pair. Only pairs
    # with a reference protein can match, so only those rows are kept.
    if (!is.null(orthologs_path) && !is.null(paralogs_path)) {
      rel_lookup <- build_relationship_lookup(orthologs_path, paralogs_path,
                                              keep_genes = unique(per_prot_dist_res$reference))
      pair_keys <- paste(per_prot_dist_res$observation, per_prot_dist_res$reference, sep = "|||")
      relationship <- rel_lookup$relationship[match(pair_keys, rel_lookup$key)]
      relationship[is.na(relationship)] <- "unknown"
    } else {
      relationship <- rep("unknown", nrow(per_prot_dist_res))
    }

    # Assemble into a combined summary table
    final_summary_table <-
      data.frame(
        gene_family = gene_family["family"],
        nonref_species = nonref_spp,
        nonref_protein = nonref_prot,
        ref_protein = ref_prot,
        relationship = relationship,
        phylo_dist = phyl_dists,
        trait_dist = per_prot_dist_res$distance,
        rank_trait_dist = per_prot_dist_res$rank_distance,
        pvalue_rowwise = per_prot_dist_res$pvalue_across_nonref,
        pvalue_colwise = per_prot_dist_res$pvalue_within_nonref
      )

    return(list(
      prot_dists_to_ref = focal_dist_prot_res,
      spp_dists_to_ref = obs_spp_dists,
      protein_pvals = per_prot_signif,
      species_pvals = per_spp_signif,
      per_protein_dist_res = per_prot_dist_res,
      final_summary_table = final_summary_table
    ))
  }

# genefam_aa_conservation:
# Main wrapper function for a single gene family.
# Always runs universal + centroid analysis on all families.
# Conditionally runs reference-specific analysis when ref_spp is present.
genefam_aa_conservation <-
  function(gene_family, ref_spp = ref_spp, aa_stat_basedir = aa_stat_basedir,
           keep_stats =
           c("molecular_weight", "aromaticity", "instability", "flexibility",
             "gravy_bm", "isoelectric_point", "charge_at_pH_7", "helix_fract",
             "sheet_fract", "molar_ext_coef_cysteines"),
           out_dir = "gf-aa-multivar-distances",
           orthologs_path = NULL, paralogs_path = NULL) {

    # --- Tier 1: Universal analysis (all gene families) ---
    universal_res <-
      calc_universal_dists(
        gene_family = gene_family,
        gf_stats_path = paste0(aa_stat_basedir,
                               gene_family["family"],
                               "_summary_statistics.csv"),
        keep_stats = keep_stats,
        out_dir = out_dir
      )

    # Write universal outputs
    write.table(universal_res$transf_data, sep = "\t",
                file = paste0(out_dir, "/phylo-corrected-data/",
                              gene_family["family"],
                              "_phylo_corr_dat.tsv"),
                quote = FALSE, row.names = TRUE, col.names = TRUE)
    write.table(universal_res$dist_mat, sep = "\t",
                file = paste0(out_dir, "/protein-dist-mats/",
                              gene_family["family"],
                              "_protein_dists.tsv"),
                quote = FALSE, row.names = TRUE, col.names = TRUE)
    write.table(universal_res$prot_phylo_dists, sep = "\t",
                file = paste0(out_dir, "/protein-phylo-dist-mats/",
                              gene_family["family"],
                              "_phylo_dists.tsv"),
                quote = FALSE, row.names = TRUE, col.names = TRUE)

    # Write centroid outputs (always)
    write_centroid_outputs(universal_res$centroid_results,
                          gene_family, out_dir)

    # --- Tier 2: Reference-specific analysis (conditional) ---
    # Requires ref species present and at least 1 non-ref protein
    if (ref_spp != "none" &&
        any(grepl(ref_spp, rownames(universal_res$dist_mat))) &&
        sum(!grepl(ref_spp, rownames(universal_res$dist_mat))) >= 1) {
      ref_res <-
        calc_ref_dists(
          universal_results = universal_res,
          ref_spp = ref_spp,
          gene_family = gene_family,
          out_dir = out_dir,
          orthologs_path = orthologs_path,
          paralogs_path = paralogs_path
        )

      write.table(ref_res$prot_dists_to_ref, sep = "\t",
                  file = paste0(out_dir, "/protein-dists-to-reference/",
                                gene_family["family"],
                                "_protein_dists.tsv"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE)
      write.table(ref_res$spp_dists_to_ref, sep = "\t",
                  file = paste0(out_dir, "/species-dists-to-reference/",
                                gene_family["family"],
                                "_species_dists.tsv"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE)
      if (!is.null(ref_res$protein_pvals)) {
        write.table(ref_res$protein_pvals, sep = "\t",
                    file = paste0(out_dir, "/protein-pvals/",
                                  gene_family["family"],
                                  "_protein_reference_dist_pvals.tsv"),
                    quote = FALSE, row.names = FALSE, col.names = TRUE)
      }
      if (!is.null(ref_res$species_pvals)) {
        write.table(ref_res$species_pvals, sep = "\t",
                    file = paste0(out_dir, "/species-pvals/",
                                  gene_family["family"],
                                  "_species_reference_dist_pvals.tsv"),
                    quote = FALSE, row.names = FALSE, col.names = TRUE)
      }
      write.table(ref_res$per_protein_dist_res, sep = "\t",
                  file = paste0(out_dir, "/pairwise-protein-dist-perm-test/",
                                gene_family["family"],
                                "_protein_protein_dist_permutation_test.tsv"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE)
      write.table(ref_res$final_summary_table, sep = "\t",
                  file = paste0(out_dir, "/final_protein_pair_summary_tables/",
                                gene_family["family"],
                                "_final_summary_table.tsv"),
                  quote = FALSE, row.names = FALSE, col.names = TRUE)
    }
  }
