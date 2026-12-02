# Both dating stages validate the same biological constraints on the fitted tree.
validate_dated_tree <- function(tree, original, calibrations) {
  if (!inherits(tree, "phylo") || is.null(tree$edge.length) ||
      any(!is.finite(tree$edge.length)) || any(tree$edge.length < 0))
    stop("Missing or invalid dated branch lengths")
  same_layout <- identical(tree$tip.label, original$tip.label) && identical(tree$edge, original$edge)
  if (!same_layout && (!setequal(tree$tip.label, original$tip.label) ||
                       phangorn::RF.dist(tree, original, rooted = TRUE) != 0))
    stop("Fitted topology or tip set differs from input")

  depths <- node.depth.edgelength(tree)
  tip_depths <- depths[seq_along(tree$tip.label)]
  # treePL writes six decimal places per edge. Allow accumulated rounding
  # along the longest path and floating-point arithmetic on deep timescales.
  unit_tree <- tree
  unit_tree$edge.length[] <- 1
  edge_counts <- node.depth.edgelength(unit_tree)
  tolerance <- 1e-6 * max(edge_counts) + 1e-10 * max(tip_depths)
  if (min(tip_depths) <= 0 || diff(range(tip_depths)) > tolerance)
    stop("Fitted tree has inconsistent root-to-tip times")

  original_nodes <- if ("gf_mrca" %in% names(calibrations)) calibrations$gf_mrca else calibrations$spp_mrca
  for (i in seq_len(nrow(calibrations))) {
    node <- if (same_layout) original_nodes[i] else getMRCA(tree, c(calibrations$tipA[i], calibrations$tipB[i]))
    age <- max(tip_depths) - depths[node]
    if (age < calibrations$min_mya[i] - tolerance ||
        age > calibrations$max_mya[i] + tolerance)
      stop(sprintf("Fitted age %g outside [%g, %g] for %s and %s", age,
                   calibrations$min_mya[i], calibrations$max_mya[i],
                   calibrations$tipA[i], calibrations$tipB[i]))
  }
  invisible(tree)
}
