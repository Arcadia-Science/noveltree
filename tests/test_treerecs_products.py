from pathlib import Path
import csv
import sys

import pytest
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from restore_reconciliation_lengths import restore
from treerecs_products import convert


def test_fitting_preserves_labelled_root_and_path_lengths(tmp_path):
    template, fitted, result = [tmp_path / n for n in ("tree", "fit", "result")]
    template.write_text("((A,B)D,(C,D)S)S;")
    fitted.write_text("(D:1,C:2,(B:3,A:4):0.8);")
    restore(template, fitted, result)
    out = Phylo.read(result, "newick")
    assert [(n.name, n.branch_length) for n in out.root.clades] == [
        ("D", 0.4),
        ("S", 0.4),
    ]
    assert out.distance("B", "C") == pytest.approx(5.8)
    fitted.write_text("(B:1,C:2,(D:3,A:4):0.8);")
    with pytest.raises(ValueError, match="topology|splits"):
        restore(template, fitted, result)


def test_compressed_loss_and_observed_tips(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("species").write_text("((A,B)Node_0,C)Node_1;")
    Path("map").write_text("A_x A\nC_y C\n")
    Path("aln").write_text(">A_x\nAC\n>C_y\nCD\n")
    Path("events").write_text("""<recPhylo><spTree><phylogeny><clade><name>R</name>
    <clade><name>AB</name><clade><name>A</name></clade><clade><name>B</name></clade></clade>
    <clade><name>C</name></clade></clade></phylogeny></spTree><recGeneTree><phylogeny>
    <clade><eventsRec><speciation speciesLocation="R"/></eventsRec><clade><eventsRec>
    <speciationLoss speciesLocation="AB"/><leaf speciesLocation="A" geneName="A_x"/>
    </eventsRec></clade><clade><eventsRec><leaf speciesLocation="C" geneName="C_y"/>
    </eventsRec></clade></clade></phylogeny></recGeneTree></recPhylo>""")
    convert(Path("events"), Path("species"), Path("map"), Path("aln"), "OG1", "abayes")
    with Path("OG1/_intermediate/OG1_speciesEventCounts.txt").open() as source:
        counts = {r["species_label"]: r for r in csv.DictReader(source)}
    assert counts["B"]["losses"] == "1" and counts["B"]["presence"] == "0"
    assert Path("OG1_loss_count.tsv").read_text().splitlines() == ["gene_family\tA\tB\tC", "OG1\t0\t1\t0"]
    assert counts["Node_1"]["origination"] == "1"
    tree = Phylo.read("OG1/OG1_reconciliated.nhx", "newick")
    assert all(node.branch_length is None for node in tree.find_clades())
    assert tree.root.comment == "&&NHX:S=Node_1:D=N"
    assert sorted(t.name for t in tree.get_terminals()) == ["A_x", "C_y"]

    # Treerecs sometimes emits only the species tree. That family has no event counts.
    xml = Path("events").read_text().split("<recGeneTree>")[0] + "</recPhylo>"
    Path("events").write_text(xml)
    convert(Path("events"), Path("species"), Path("map"), Path("aln"), "OG2", "abayes")
    assert "no_reconciliation" in Path("OG2/OG2_reconciliation.tsv").read_text()
    assert not list(Path.cwd().glob("OG2_*_count.tsv"))
    assert not Path("OG2/_intermediate").exists()
    with Path("OG2/OG2_manifest.tsv").open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["status"] == "no_reconciliation"
    assert not any(row[key] for key in ("gene_tree", "event_nhx", "event_counts", "fitted_nhx"))
