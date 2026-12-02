#!/usr/bin/env python3
"""Transfer fitted unrooted edge lengths onto a rooted, event-labelled topology."""

import math
import sys
from collections import Counter
from Bio import Phylo


def edge_splits(tree, rank):
    n = len(rank)
    bounds = {}
    result = {}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            children = [bounds[c] for c in node.clades]
            lo, hi, size = (
                min(c[0] for c in children),
                max(c[1] for c in children),
                sum(c[2] for c in children),
            )
        else:
            lo = hi = rank[node.name]
            size = 1
        bounds[node] = lo, hi, size
        if node != tree.root:
            # Assign the same key to complementary sides. An edge spanning
            # the anchor is keyed by the extrema of its complement below.
            result[node] = (lo, hi, size)
    # Propagate complement extrema, including when the fitted tree is rerooted.
    outside = {tree.root: (n, -1)}
    for parent in tree.find_clades(order="preorder"):
        for child in parent.clades:
            others = [bounds[c] for c in parent.clades if c != child]
            left = min([outside[parent][0]] + [s[0] for s in others])
            right = max([outside[parent][1]] + [s[1] for s in others])
            outside[child] = left, right
            lo, hi, size = bounds[child]
            if lo == 0:
                lo, hi, size = left, right, n - size
            if hi - lo + 1 != size:
                raise ValueError("Fitting changed the unrooted topology")
            result[child] = lo, hi
    return result


def restore(original, fitted, output, nhx_output=None):
    template = Phylo.read(original, "newick")
    fit = Phylo.read(fitted, "newick")
    names = [n.name for n in template.get_terminals()]
    if len(set(names)) != len(names) or Counter(names) != Counter(
        n.name for n in fit.get_terminals()
    ):
        raise ValueError(
            "Fitted and reconciled trees have different or duplicate proteins"
        )
    # DFS leaf intervals in the template permit exact split matching in linear space.
    rank = {name: i for i, name in enumerate(names)}
    edges = {}
    for node, key in edge_splits(fit, rank).items():
        if (
            node.branch_length is None
            or not math.isfinite(node.branch_length)
            or node.branch_length < 0
        ):
            raise ValueError("Invalid fitted branch length")
        edges[key] = edges.get(key, 0) + node.branch_length
    target = edge_splits(template, rank)
    if len(template.root.clades) != 2 or set(target.values()) != set(edges):
        raise ValueError("Fitting changed the reconciled splits")
    for node, key in target.items():
        node.branch_length = edges[key] / (2 if node in template.root.clades else 1)
    if nhx_output:
        Phylo.write(template, nhx_output, "newick", format_branch_length="%1.15g")
    for node in template.find_clades():
        node.comment = None
    Phylo.write(template, output, "newick", format_branch_length="%1.15g")


if __name__ == "__main__":
    sys.setrecursionlimit(200000)
    restore(*sys.argv[1:])
