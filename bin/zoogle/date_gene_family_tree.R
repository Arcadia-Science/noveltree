#!/usr/bin/env Rscript

# date_gene_family_tree.R
# Time-calibrate gene family trees using reconciliation-filtered calibrations.
# Only speciation (S) nodes from reconciled trees are used as calibration
# points. Duplication (D) and transfer (T, TL) nodes are excluded.
#
# Usage:
#   Rscript date_gene_family_tree.R <reconciled_tree> <species_tree> \
#     <alignment|--numsites=N> <og_name> <age_bracket> \
#     <out_dated_tree> <out_calibrations_csv> [species_calibrations.tsv]

suppressPackageStartupMessages({
  library(ape)
  library(phytools)
  library(phangorn)
})

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(script_file), "dating_bounds.R"))
args <- commandArgs(trailingOnly = TRUE)
if (!(length(args) %in% c(7, 8))) {
  stop("Usage: Rscript date_gene_family_tree.R <reconciled_tree> ",
       "<species_tree> <alignment|--numsites=N> <og_name> <age_bracket> ",
       "<out_dated_tree> <out_calibrations_csv> [species_calibrations.tsv]")
}

tree_path       <- args[1]
spp_tree_path   <- args[2]
alignment_arg  <- args[3]
og_name         <- args[4]
age_bracket     <- as.numeric(args[5])
if (!is.finite(age_bracket) || age_bracket < 0 || age_bracket >= 1)
  stop("age_bracket must be at least zero and less than one")

out_tree_path   <- args[6]
out_csv_path    <- args[7]

cat("=== date_gene_family_tree.R ===\n")
cat("OG:", og_name, "\n")
cat("Reconciled tree:", tree_path, "\n")
cat("Species tree:", spp_tree_path, "\n")
cat("Alignment input:", alignment_arg, "\n")
cat("Age bracket:", age_bracket, "\n")

# ============================================================================
# Step 0: Read inputs
# ============================================================================

# Read the reconciled gene family tree — has both ML branch lengths and
# S/D/T internal node labels from GeneRax reconciliation
gf_tree <- read.tree(tree_path)

# Read the time-calibrated species tree
spp_tree <- read.tree(spp_tree_path)

# ============================================================================
# Step 1: Parse event annotations from reconciled tree node labels
# ============================================================================

# The reconciled tree includes internal node labels indicating event types:
# S (speciation), D (duplication), T@donor@recipient (transfer).
# ape::read.tree() parses these directly as $node.label.

# Extract per-internal-node event types from node labels
# Node labels may include transfer info like "T@donor@recipient"
node_events <- gf_tree$node.label
node_events <- sub("@.*", "", node_events)  # strip transfer details

n_tips_ev <- length(gf_tree$tip.label)
n_internal <- gf_tree$Nnode

# Classify: S -> speciation (usable for calibration); D, T -> excluded
is_speciation <- node_events == "S"
n_spec <- sum(is_speciation, na.rm = TRUE)
n_dup <- sum(node_events == "D", na.rm = TRUE)
n_trans <- sum(node_events == "T", na.rm = TRUE)
cat("  Events found: S =", n_spec, ", D =", n_dup,
    ", T =", n_trans, "\n")

# ============================================================================
# Step 2: Extract speciation-only calibrations
# ============================================================================

# Collect descendant tips reachable only through S (speciation) and D
# (duplication) events.  Traversal stops at T (transfer) nodes so that
# species introduced by horizontal transfer do not inflate the MRCA age
# used for calibration.
get_native_tips <- function(tree, start_node, node_events, n_tips) {
  tips  <- character(0)
  queue <- start_node
  while (length(queue) > 0) {
    node  <- queue[1]
    queue <- queue[-1]
    if (node <= n_tips) {
      tips <- c(tips, tree$tip.label[node])
    } else {
      ev <- node_events[node - n_tips]
      # Stop traversal at transfer nodes (but always enter start_node itself)
      if (!is.na(ev) && ev == "T" && node != start_node) next
      children <- tree$edge[tree$edge[, 1] == node, 2]
      queue <- c(queue, children)
    }
  }
  tips
}

extract_speciation_calibrations <- function(gf_tree, spp_tree,
                                            is_speciation, node_events) {
  n_tips <- length(gf_tree$tip.label)

  # Get species tree node depths for age calculation
  spp_depths <- node.depth.edgelength(spp_tree)
  spp_root_depth <- max(spp_depths)

  calibrations <- data.frame(
    spp_mrca = integer(0), gf_mrca = integer(0),
    age_mya = numeric(0),
    tipA = character(0),
    tipB = character(0),
    n_desc_tips = integer(0),
    events_node = integer(0),
    stringsAsFactors = FALSE
  )

  spec_nodes <- which(is_speciation)
  if (length(spec_nodes) == 0) return(calibrations)

  for (idx in spec_nodes) {
    ev_node <- n_tips + idx

    # Get descendant tips reachable through S/D only (stop at T nodes)
    native_tips <- get_native_tips(gf_tree, ev_node, node_events, n_tips)
    if (length(native_tips) < 2) next

    # Map to species names (remove protein ID after last underscore)
    desc_species <- unique(sub("_[^_]+$", "", native_tips))

    # Find species shared with the species tree
    shared_spp <- intersect(desc_species, spp_tree$tip.label)
    if (length(shared_spp) < 2) next

    # Get MRCA age from species tree
    spp_mrca <- getMRCA(spp_tree, shared_spp)
    if (is.null(spp_mrca)) next
    age_mya <- spp_root_depth - spp_depths[spp_mrca]

    if (is.na(age_mya) || age_mya <= 0) next

    # The calibration only makes sense if the S node's two children each
    # contribute at least one native tip (otherwise, all tips are from one
    # daughter lineage and the calibration would duplicate a descendant node).
    children <- gf_tree$edge[gf_tree$edge[, 1] == ev_node, 2]
    left_tips  <- intersect(native_tips, gf_tree$tip.label[unlist(
      Descendants(gf_tree, children[1], type = "tips"))])
    right_tips <- intersect(native_tips, gf_tree$tip.label[unlist(
      Descendants(gf_tree, children[2], type = "tips"))])
    if (length(left_tips) == 0 || length(right_tips) == 0) next

    # gf_mrca must be ev_node since tips span both children
    gf_mrca <- ev_node

    # Pick one representative tip from each child for treePL mrca specification
    tipA <- left_tips[1]
    tipB <- right_tips[1]

    calibrations <- rbind(calibrations, data.frame(
      spp_mrca = spp_mrca, gf_mrca = gf_mrca,
      age_mya = age_mya,
      tipA = tipA,
      tipB = tipB,
      n_desc_tips = length(native_tips),
      events_node = ev_node,
      stringsAsFactors = FALSE
    ))
  }

  calibrations
}

calibrations <- extract_speciation_calibrations(
  gf_tree, spp_tree, is_speciation, node_events
)
cat("  Raw speciation calibrations:", nrow(calibrations), "\n")

# ============================================================================
# Step 3: Deduplicate and resolve conflicts
# ============================================================================

if (nrow(calibrations) > 0) {
  # One calibration per gene-tree MRCA node (keep entry with most descendant tips)
  calibrations <- calibrations[order(-calibrations$n_desc_tips), ]
  calibrations <- calibrations[!duplicated(calibrations$gf_mrca), ]

  # Remove parent-child age conflicts:
  # Sort by node depth (root-to-tip), drop calibrations where child age > parent age
  gf_depths <- node.depth.edgelength(gf_tree)
  calibrations$node_depth <- gf_depths[calibrations$gf_mrca]
  calibrations <- calibrations[order(calibrations$node_depth), ]

  # Walk each lineage once. Only earlier, retained calibrations can
  # constrain a node, including when zero-length edges tie node depths.
  parent <- integer(length(gf_depths))
  parent[gf_tree$edge[, 2]] <- gf_tree$edge[, 1]
  retained_age <- rep(Inf, length(parent))
  keep <- rep(TRUE, nrow(calibrations))
  for (i in seq_len(nrow(calibrations))) {
    node <- calibrations$gf_mrca[i]
    age <- calibrations$age_mya[i]
    ancestor <- parent[node]
    while (ancestor > 0L) {
      if (age > retained_age[ancestor]) {
        cat("  Dropping conflicting calibration: node", node,
            "(age", age, ") > ancestor node", ancestor,
            "(age", retained_age[ancestor], ")\n")
        keep[i] <- FALSE
        break
      }
      ancestor <- parent[ancestor]
    }
    if (keep[i]) retained_age[node] <- age
  }
  calibrations <- calibrations[keep, ]
  calibrations$node_depth <- NULL
}

cat("  Final calibrations after dedup/conflict resolution:", nrow(calibrations), "\n")

# ============================================================================
# Step 4: Set calibration brackets
# ============================================================================
# Use each directly calibrated species node’s original bounds. Other nodes
# get a single bracket around their fitted or supplied species age.

calibrations$min_mya <- calibrations$age_mya * (1 - age_bracket)
calibrations$max_mya <- calibrations$age_mya * (1 + age_bracket)
if (nrow(calibrations) && length(args) == 8) {
  bounds <- read.delim(args[8])
  nodes <- vapply(seq_len(nrow(bounds)), function(i)
    getMRCA(spp_tree, c(bounds$tipA[i], bounds$tipB[i])), integer(1))
  if (anyDuplicated(nodes)) stop("Duplicate species calibration node")
  matched <- match(calibrations$spp_mrca, nodes)
  use <- !is.na(matched)
  calibrations$min_mya[use] <- bounds$min_mya[matched[use]]
  calibrations$max_mya[use] <- bounds$max_mya[matched[use]]
}

# ============================================================================
# Step 5: Count alignment columns (numsites for treePL/PATHd8)
# ============================================================================

count_alignment_columns <- function(fasta_path) {
  lines <- readLines(fasta_path, warn = FALSE)
  # Concatenate all lines of the first sequence (until next header)
  first_header <- which(grepl("^>", lines))[1]
  if (is.na(first_header)) return(0)
  second_header <- which(grepl("^>", lines))[2]
  end <- if (is.na(second_header)) length(lines) else second_header - 1
  seq_lines <- lines[(first_header + 1):end]
  nchar(paste(seq_lines, collapse = ""))
}

if (startsWith(alignment_arg, "--numsites=")) {
  value <- sub("^--numsites=", "", alignment_arg)
  numsites <- suppressWarnings(as.integer(value))
  if (!grepl("^[0-9]+$", value) || is.na(numsites) || numsites < 1L)
    stop("Expected a positive alignment column count: ", alignment_arg)
} else {
  numsites <- count_alignment_columns(alignment_arg)
}
cat("  Alignment columns (numsites):", numsites, "\n")

# ============================================================================
# Step 6: Run dating
# ============================================================================

n_cal <- nrow(calibrations)
n_tips <- length(gf_tree$tip.label)
cat("  Number of calibrations:", n_cal, "\n")
cat("  Number of tips:", n_tips, "\n")

unlink(out_tree_path)
write.csv(calibrations, out_csv_path, row.names = FALSE)
write_report <- function(data, suffix) {
  write.table(data, paste0(og_name, "_dating_", suffix, ".tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
write_report(data.frame(seed = integer(), objective = numeric(), selected = logical(),
                        reason = character()), "fits")
write_report(data.frame(node = integer(), valid_fits = integer(), mean_mya = numeric(),
                        sd_mya = numeric(), min_mya = numeric(), max_mya = numeric()), "nodes")
fit_gene_tree <- function() {
  if (n_cal >= 2) {
    # --- treePL with fixed smooth=10 ---
    # Fixed smoothing avoids CV instability (hanging, optimizer failures) on
    # large gene family trees.  smooth=10 allows sufficient rate heterogeneity
    # for post-duplication rate asymmetry while still regularizing uncalibrated
    # subtrees.  PATHd8 is not used — it produces Inf branches on gene family
    # trees due to extreme rate heterogeneity between paralogs.
    cat("  Using treePL for dating (smooth=10)...\n")

    # Write gene tree for treePL — strip internal node labels (S/D)
    tree_file <- paste0(og_name, "_for_treepl.newick")
    gf_tree_for_treepl <- gf_tree
    gf_tree_for_treepl$node.label <- NULL
    write.tree(gf_tree_for_treepl, file = tree_file)

    # Build calibration lines
    cal_lines <- c()
    for (i in 1:n_cal) {
      cal_name <- paste0("cal", i)
      cal_lines <- c(cal_lines,
        paste("mrca =", cal_name, calibrations$tipA[i], calibrations$tipB[i]),
        paste("min =", cal_name, calibrations$min_mya[i]),
        paste("max =", cal_name, calibrations$max_mya[i])
      )
    }

    run_seed <- function(seed) {
      prefix <- paste0(og_name, "_seed_", seed)
      config <- paste0(prefix, ".config")
      output <- paste0(prefix, ".newick")
      log <- paste0(prefix, ".log")
      unlink(output)
      writeLines(c(paste("treefile =", tree_file), paste("numsites =", numsites),
                   "smooth = 10", cal_lines, paste("outfile =", output),
                   "opt = 1", "optad = 1", paste("seed =", seed)), config)
      code <- system2("/opt/conda/bin/treePL", config, stdout = log, stderr = log)
      list(code = code, output = output, log = log)
    }

    workers <- as.integer(Sys.getenv("DATING_CPUS", "1"))
    seeds <- 31:46
    runs <- parallel::mclapply(seeds, run_seed, mc.cores = min(workers, length(seeds)),
                              mc.preschedule = FALSE)
    if (any(vapply(runs, is.null, logical(1)))) quit(status = 137)
    if (any(vapply(runs, inherits, logical(1), "try-error"))) quit(status = 1)
    codes <- vapply(runs, function(run) as.integer(run$code), integer(1))
    if (any(codes == 137)) quit(status = 137)
    # Shell launch errors (126/127) and signals invalidate the task.
    if (any(codes >= 126)) quit(status = max(codes))

    fits <- data.frame(seed = seeds, objective = NA_real_, selected = FALSE, reason = "")
    best <- NULL
    best_score <- Inf
    ages <- matrix(NA_real_, gf_tree$Nnode, length(seeds))
    for (i in seq_along(runs)) {
      run <- runs[[i]]
      if (run$code != 0 || !file.exists(run$output)) {
        fits$reason[i] <- paste("treePL failed to produce a dated tree, exit", run$code)
        next
      }
      candidate <- tryCatch({
        tree <- read.tree(run$output)
        validate_dated_tree(tree, gf_tree, calibrations)
        tree
      }, error = identity)
      if (inherits(candidate, "error")) {
        fits$reason[i] <- conditionMessage(candidate)
        next
      }
      lines <- grep("^after opt calc:", readLines(run$log, warn = FALSE), value = TRUE)
      score <- suppressWarnings(as.numeric(sub("^after opt calc:", "", tail(lines, 1))))
      if (length(score) != 1 || !is.finite(score)) {
        fits$reason[i] <- "Missing finite treePL objective"
        next
      }
      # Align internal nodes to the input even if treePL reordered children.
      nodes <- Ntip(gf_tree) + seq_len(gf_tree$Nnode)
      if (!identical(candidate$edge, gf_tree$edge) ||
          !identical(candidate$tip.label, gf_tree$tip.label)) {
        nodes <- vapply(nodes, function(node) {
          tips <- gf_tree$tip.label[Descendants(gf_tree, node, type = "tips")[[1]]]
          getMRCA(candidate, tips)
        }, integer(1))
      }
      depths <- node.depth.edgelength(candidate)
      ages[, i] <- max(depths) - depths[nodes]
      fits$objective[i] <- score
      if (score < best_score) {
        best_score <- score
        best <- candidate
      }
    }
    valid <- is.finite(fits$objective)
    if (any(valid)) fits$selected[which.min(fits$objective)] <- TRUE
    write_report(fits, "fits")
    if (!any(valid)) stop(fits$reason[1])
    ages <- ages[, valid, drop = FALSE]
    summary <- data.frame(node = Ntip(gf_tree) + seq_len(gf_tree$Nnode),
                          valid_fits = ncol(ages), mean_mya = rowMeans(ages),
                          sd_mya = apply(ages, 1, sd), min_mya = apply(ages, 1, min),
                          max_mya = apply(ages, 1, max))
    write_report(summary, "nodes")
    best
  } else if (n_cal == 1) {
    # A single interval cannot identify both the absolute timescale and the
    # clock rate. Anchor the fit at the species estimate within that interval.
    calib <- makeChronosCalib(gf_tree, node = calibrations$gf_mrca[1],
                              age.min = calibrations$age_mya[1],
                              age.max = calibrations$age_mya[1])
    fit <- chronos(gf_tree, model = "clock", calibration = calib)
    if (!isTRUE(attr(fit, "convergence"))) stop("Clock fit did not converge")
    fit
  } else {
    stop("No speciation calibration")
  }
}

result <- tryCatch({
  fit <- fit_gene_tree()
  validate_dated_tree(fit, gf_tree, calibrations)
  fit
}, error = identity)
reason <- if (inherits(result, "error")) conditionMessage(result) else NULL
if (is.null(reason)) write.tree(result, file = out_tree_path, digits = 15)
status <- data.frame(family = og_name, calibrations = n_cal,
                     status = if (is.null(reason)) "dated" else "skipped",
                     reason = if (is.null(reason)) "" else gsub("[\t\r\n]+", " ", reason))
write.table(status, paste0(og_name, "_dating_status.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(status)
