#!/usr/bin/env python3
"""Validate the species tree and prepare a rooted chronogram or CASTLES-Pro topology."""
import argparse
from collections import Counter
import math
from pathlib import Path
import re
from io import StringIO

from Bio import Phylo
from Bio.Nexus.Nexus import Nexus
from root_species_tree_from_reference import assert_reference_chronogram, canonical_taxon


def prepare(source, output, species, supplied):
    if supplied:
        text = source.read_text()
        if re.search(r"\[&U\]|^\s*utree\s", text, re.IGNORECASE | re.MULTILINE):
            raise ValueError("Supplied chronogram is explicitly marked unrooted")
        if text.lstrip().upper().startswith("#NEXUS"):
            # NexusIO silently assigns zero to absent branch lengths. Parse the
            # tree statement as Newick to distinguish a missing length from zero.
            nexus = Nexus(StringIO(text))
            statements = [cmd.options for block in nexus.structured if block.title == "trees"
                          for cmd in block.commandlines if cmd.command == "tree"]
            if len(statements) != 1:
                raise ValueError("Supply exactly one dated species tree")
            tree = Phylo.read(StringIO(statements[0].partition("=")[2]), "newick")
            if nexus.translate:
                for tip in tree.get_terminals():
                    tip.name = nexus.translate[int(tip.name)]
        else:
            tree = Phylo.read(StringIO(text), "newick")
    else:
        # Keep ASTER's detailed, split-specific quartet annotations in its original
        # output. For downstream Newick readers expose localPP as a numeric label.
        def local_support(match):
            fields = dict(item.split("=", 1) for item in match[1].split(";"))
            return fields.get("localPP", "")
        text = re.sub(r"'\[([^\]]+)\]'", local_support, source.read_text())
        tree = Phylo.read(StringIO(text), "newick")
    if supplied:
        for tip in tree.get_terminals():
            if not tip.name:
                raise ValueError("Supplied chronogram contains an unnamed tip")
            tip.name = canonical_taxon(tip.name)
    tips = Counter(t.name for t in tree.get_terminals())
    expected = Counter(species)
    if tips != expected:
        missing = sorted((expected - tips).elements())
        extra = sorted((tips - expected).elements())
        raise ValueError(f"Species mismatch: missing {missing}, extra or duplicate {extra}")
    for node in tree.find_clades():
        if supplied:
            node.comment = None  # Treerecs cannot read BEAST node annotations.
        if node.clades and len(node.clades) != 2:
            raise ValueError("Expected a bifurcating species tree with a two-child root")
        length = node.branch_length
        if node is not tree.root or length is not None:
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError(f"Missing or invalid branch length at {node.name}")
    if supplied:
        _, height = assert_reference_chronogram(tree, 1e-6)
        if height <= 0:
            raise ValueError("Dated tree must have positive root age")
    Phylo.write(tree, output, "newick", format_branch_length="%1.17g", format_confidence="%s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("species", nargs="+")
    parser.add_argument("--supplied", action="store_true")
    args = parser.parse_args()
    prepare(args.source, args.output, args.species, args.supplied)
