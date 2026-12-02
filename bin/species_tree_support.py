"""Reroot a Bio.Phylo tree while retaining numeric support on its unrooted splits."""

from restore_reconciliation_lengths import edge_splits


def root_with_support(tree, targets):
    # Both root children describe the same split, so there can be at most one
    # distinct support value there. Reroot on the edge without losing its length.
    ranks = {tip.name: i for i, tip in enumerate(tree.get_terminals())}
    supports = {}
    for node, split in edge_splits(tree, ranks).items():
        if node.confidence is None:
            continue
        if split in supports and supports[split] != node.confidence:
            raise ValueError("Conflicting support values on the two sides of the root")
        supports[split] = node.confidence
        node.confidence = None

    tree.root_with_outgroup(targets, outgroup_branch_length=0.0)
    tree.rooted = True
    tree.root.confidence = None
    # The two edges incident to the new root represent one unrooted split.
    # Annotate it once, as ASTRAL does, without assigning support to the root.
    for node, split in edge_splits(tree, ranks).items():
        if node.clades and split in supports:
            node.confidence = supports.pop(split)
    if supports:
        raise ValueError("Rerooting lost a supported species split")
