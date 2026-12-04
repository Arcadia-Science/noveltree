#!/usr/bin/env python3
"""Translate a single Treerecs DL history into NovelTree's family products."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import csv
import sys
from xml.etree import ElementTree as ET

from Bio import Phylo
from Bio.Phylo.BaseTree import Clade, Tree

from prepare_reconciliation_tree import fasta_labels, mapping_labels


def label_species(source, output):
    tree = Phylo.read(source, "newick")
    used = {leaf.name for leaf in tree.get_terminals()}
    for index, node in enumerate(tree.get_nonterminals(order="postorder")):
        node.name = f"Node_{index}"
        node.confidence = None
        if node.name in used:
            raise ValueError(f"Species name collides with internal label {node.name}")
    Phylo.write(tree, output, "newick", format_branch_length="%1.15g")


def write_manifest(family, status, support):
    prefix = f"reconciliations/treerecs/{family}/{family}"
    counts = f"reconciliations/treerecs/{family}/_intermediate/{family}"
    history = status != "no_reconciliation"
    row = {
        "family": family, "backend": "treerecs", "status": status,
        "gene_tree": f"{prefix}_reconciled_gft.newick" if status == "ok" else "",
        "fitted_nhx": f"{prefix}_fitted.nhx" if status == "ok" else "",
        "event_nhx": f"{prefix}_reconciliated.nhx" if history else "",
        "xml": f"{prefix}_reconciliated.xml" if history else "",
        "support": support, "count_basis": "single_DL_reconciliation", "schema_version": 3,
        "event_counts": f"{counts}_eventCounts.txt" if history else "",
        "species_event_counts": f"{counts}_speciesEventCounts.txt" if history else "",
        "coverage": f"{counts}_perSpeciesCoverage.txt" if history else "",
        "qc": f"{prefix}_refit.tsv" if history else f"{prefix}_reconciliation.tsv",
    }
    with (Path(family) / f"{family}_manifest.tsv").open("w", newline="") as handle:
        table = csv.DictWriter(handle, fieldnames=row, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerow(row)


def convert(xml, species_path, mapping_path, alignment, family, support):
    root = ET.parse(xml).getroot()
    for element in root.iter():
        element.tag = element.tag.rsplit("}", 1)[-1]
    species_tree = Phylo.read(species_path, "newick")
    species_children = {
        n.name: [c.name for c in n.clades] for n in species_tree.find_clades()
    }
    species_leaves = {n.name for n in species_tree.get_terminals()}
    # Treerecs can rename internal species nodes. Match clades by their child labels.
    by_children = {frozenset(cs): key for key, cs in species_children.items() if cs}
    xml_labels = {}

    def translate_species(node):
        cs = [translate_species(c) for c in node.findall("clade")]
        key = by_children[frozenset(cs)] if cs else node.findtext("name")
        if key not in species_children:
            raise ValueError(f"Unknown species {key}")
        xml_labels[node.findtext("name")] = key
        return key

    if translate_species(root.find("spTree/phylogeny/clade")) != species_tree.root.name:
        raise ValueError("Treerecs species root differs from the input tree")
    mapped = dict(
        line.split() for line in mapping_path.read_text().splitlines() if line.strip()
    )
    if mapping_labels(mapping_path) != fasta_labels(alignment):
        raise ValueError("Alignment and protein-to-species map disagree")
    rows = defaultdict(Counter)
    totals = Counter()
    # Preorder intervals identify the surviving species lineage in constant time.
    first = {}
    last = {}
    for i, node in enumerate(species_tree.find_clades(order="preorder")):
        first[node.name] = i
    for node in species_tree.find_clades(order="postorder"):
        last[node.name] = max((last[c.name] for c in node.clades), default=first[node.name])

    def visit(clade):
        events = list(clade.find("eventsRec"))
        for i, event in enumerate(events):
            loc = xml_labels[event.attrib["speciesLocation"]]
            event.tag = event.tag.rsplit("}", 1)[-1]
            kind = event.tag
            if kind == "speciationLoss":
                next_loc = xml_labels[events[i + 1].attrib["speciesLocation"]]
                (lost,) = (
                    c for c in species_children[loc] if not first[c] <= first[next_loc] <= last[c]
                )
                rows[lost]["losses"] += 1
                rows[loc]["speciations"] += 1
                totals["SL"] += 1
            elif kind in ("speciation", "duplication", "leaf", "loss"):
                key = {
                    "speciation": "S",
                    "duplication": "D",
                    "leaf": "Leaf",
                    "loss": "L",
                }[kind]
                totals[key] += 1
                column = {
                    "speciation": "speciations",
                    "duplication": "duplications",
                    "leaf": "speciations",
                    "loss": "losses",
                }[kind]
                rows[loc][column] += 1
            else:
                raise ValueError(f"Unsupported Treerecs event {kind}")
            if kind in ("speciation", "speciationLoss", "leaf"):
                rows[loc]["presence"] = 1
        children = [
            child for c in clade.findall("clade") if (child := visit(c)) is not None
        ]
        if kind == "loss":
            return None
        if kind == "leaf":
            gene = event.get("geneName") or clade.findtext("name")
            if mapped.get(gene) != loc:
                raise ValueError(f"Unexpected leaf or mapping {gene} at {loc}")
            result = Clade(name=gene)
        elif len(children) == 1:
            return children[0]
        elif len(children) == 2:
            result = Clade(name=key, clades=children)
        else:
            raise ValueError(f"Unexpected observed descendants at {loc}")
        result.comment = f"&&NHX:S={loc}:D={'Y' if kind == 'duplication' else 'N'}"
        return result

    out = Path(family)
    out.mkdir(exist_ok=True)
    roots = root.findall("recGeneTree/phylogeny/clade")
    status = "ok" if roots else "no_reconciliation"
    (out / f"{family}_reconciliation.tsv").write_text(
        "family\tstatus\tcount_basis\ttransfer_inference\n"
        f"{family}\t{status}\tsingle_DL_reconciliation\tunavailable\n"
    )
    if not roots:
        write_manifest(family, status, support)
        return
    (gene_root,) = roots
    rows[xml_labels[gene_root.find("eventsRec")[0].attrib["speciesLocation"]]][
        "origination"
    ] = 1
    observed = Tree(root=visit(gene_root), rooted=True)
    if Counter(n.name for n in observed.get_terminals()) != Counter(mapped.keys()):
        raise ValueError("Observed tree leaves differ from mapped proteins")
    out = Path(family)
    intermediate = out / "_intermediate"
    intermediate.mkdir(parents=True, exist_ok=True)
    Phylo.write(observed, out / f"{family}_reconciliated.nhx", "newick", plain=True)
    for node in observed.find_clades():
        node.comment = None
    Phylo.write(observed, out / f"{family}_observed.newick", "newick", plain=True)
    columns = [
        "speciations",
        "duplications",
        "losses",
        "transfers",
        "presence",
        "origination",
    ]
    with (intermediate / f"{family}_speciesEventCounts.txt").open("w") as handle:
        table = csv.writer(handle, lineterminator="\n")
        table.writerow(["species_label", *columns])
        for loc in sorted(species_children):
            table.writerow([loc, *(rows[loc][c] for c in columns)])
    (intermediate / f"{family}_eventCounts.txt").write_text(
        "".join(f"{k}:{totals[k]}\n" for k in ("S", "SL", "D", "T", "TL", "L", "Leaf"))
    )
    # Profiles use the same dense event counts and terminal order as the coverage file.
    terminals = sorted(species_leaves)
    for kind, column in (("duplication", "duplications"), ("loss", "losses"), ("speciation", "speciations")):
        with Path(f"{family}_{kind}_count.tsv").open("w", newline="") as handle:
            table = csv.writer(handle, delimiter="\t", lineterminator="\n")
            table.writerow(["gene_family", *terminals])
            table.writerow([family, *(rows[s][column] for s in terminals)])
    present = set(mapped.values())
    (intermediate / f"{family}_perSpeciesCoverage.txt").write_text(
        "SPECIES: FAMILY_COVERAGE\n"
        + "".join(f"{s}: {int(s in present)}\n" for s in terminals)
    )
    # Give external XML readers the same run-wide species labels as the event tables.
    for node in root.find("spTree").iter("name"):
        node.text = xml_labels[node.text]
    for event in root.iter():
        if "speciesLocation" in event.attrib:
            event.set("speciesLocation", xml_labels[event.get("speciesLocation")])
    ET.ElementTree(root).write(
        out / f"{family}_reconciliated.xml", encoding="utf-8", xml_declaration=True
    )


if __name__ == "__main__":
    sys.setrecursionlimit(200000)
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    label = sub.add_parser("label")
    label.add_argument("source")
    label.add_argument("output")
    convert_args = sub.add_parser("convert")
    for name in ["xml", "species", "mapping", "alignment"]:
        convert_args.add_argument(name, type=Path)
    convert_args.add_argument("family")
    convert_args.add_argument("support")
    manifest = sub.add_parser("manifest")
    manifest.add_argument("family")
    manifest.add_argument("status", choices=["ok", "fit_failed"])
    manifest.add_argument("support")
    args = parser.parse_args()
    if args.command == "label":
        label_species(args.source, args.output)
    elif args.command == "manifest":
        write_manifest(args.family, args.status, args.support)
    else:
        convert(args.xml, args.species, args.mapping, args.alignment, args.family, args.support)
