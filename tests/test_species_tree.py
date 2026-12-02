from collections import Counter
from pathlib import Path
import sys

import pytest
from Bio import Phylo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from prepare_species_tree import prepare
from container_helpers import CONTAINER_TESTS, invoke


@pytest.mark.parametrize("bad", ["((A:1,B:1):1,C:1);", "((A:1,B:1):1,C:2,D:2);",
                                  "((A:1,B):1,C:2);", "((A:1,B:1):1,Z:2);"])
def test_invalid_chronogram(tmp_path, bad):
    tree = tmp_path / "input"
    tree.write_text(bad)
    with pytest.raises(ValueError):
        prepare(tree, tmp_path / "out", ["A", "B", "C"], True)


@CONTAINER_TESTS
@pytest.mark.parametrize("route", ["outgroup", "reference", "speciesrax-root", "supplied"])
def test_species_tree_to_reconciliation(tmp_path, route):
    dated = tmp_path / "dated.nwk"
    dated.write_text("((A:1,B:1):2,(C:2.25,D:2.25):0.75);")
    for i in range(15):
        og = f"OG{i:07d}"
        a, b, c, d = [f"{s}_{i}" for s in "ABCD"]
        mapping = "".join(f"{s}_{i} {s}\n" for s in "ABCD")
        if i == 1:
            mapping += "A_duplicate A\n"
            a = f"({a}:0.02,A_duplicate:0.03)98/0.99"
        if i >= 12:
            b, c = c, b
        (tmp_path / f"{og}_iqt.newick").write_text(
            f"(({a}:0.11,{b}:0.21)95/0.96:0.12,{c}:0.33,{d}:0.15);\n"
        )
        (tmp_path / f"{og}_map.link").write_text(mapping)
    (tmp_path / "supported").write_text("((A_0:0.11,B_0:0.21)96:0.12,C_0:0.33,D_0:0.15);")
    (tmp_path / "qc").write_text("orthogroup\tleaves\nOG0000000\t4\n")
    (tmp_path / "alignment").write_text("".join(
        f">{s}_0\n{aa}CDEFGHIKLMNPQRSTVWY\n" for s, aa in zip("ABCD", "AVLF")
    ))
    results = tmp_path / "results"
    args = ["--inputs", str(tmp_path), "--tree_model", "LG", "--species_tree_method", "astral-pro3",
            "--speciesrax_bundle_size", "8", "--outgroups", "A,B" if route == "outgroup" else "none"]
    if route == "supplied":
        annotated = tmp_path / "dated.nex"
        annotated.write_text(
            "#NEXUS\nbegin trees;\ntranslate 1 A, 2 B, 3 C, 4 D;\n"
            "tree dated = [&R] ((1:1,2:1)[&height=1,posterior=1.0]:2,"
            "(3:2.25,4:2.25)[&height=2.25]:0.75)[&height=3];\nend;\n"
        )
        args.extend(["--dated_species_tree", str(annotated)])
    elif route == "reference":
        args.extend(["--reference_time_tree", str(dated)])
    log = invoke(tmp_path, "species_tree.nf", results, args)
    assert (results / "reconciliations/treerecs/OG0000000/OG0000000_fitted.nhx").is_file()
    if route == "supplied":
        assert "BUNDLE_SPECIESRAX_INPUTS" not in log and "ASTRAL_PRO3" not in log
        tree = Phylo.read(results / "species_trees/time_calibrated/time_calibrated_species_tree.newick", "newick")
        assert all(node.comment is None for node in tree.find_clades())
        original = Phylo.read(dated, "newick")
        assert tree.distance("A", "C") == original.distance("A", "C")
        assert tree.common_ancestor("C", "D").branch_length == 0.75
    else:
        directory = results / "species_trees/astral-pro3"
        tree = Phylo.read(directory / "inferred_species_tree.newick", "newick")
        assert Counter(t.name for t in tree.get_terminals()) == Counter("ABCD")
        assert any(n.confidence is not None for n in tree.get_nonterminals())
        assert "q3=" in (directory / "astral_quartets.newick").read_text()
        if route != "speciesrax-root":
            assert {frozenset(t.name for t in child.get_terminals()) for child in tree.root.clades} == {
                frozenset("AB"), frozenset("CD")}


def test_one_species_rejected_before_preparation(tmp_path):
    from check_samplesheet import check_samplesheet
    source = tmp_path / "samples.csv"
    source.write_text("species,input_data,input_type\nA,a.faa,proteins\n")
    with pytest.raises(SystemExit):
        check_samplesheet(source, tmp_path / "validated.csv")


def test_nexus_chronogram(tmp_path):
    source = tmp_path / "dated.nex"
    source.write_text("#NEXUS\nbegin trees; translate 1 A, 2 B, 3 C; tree t = [&R] ((1:1,2:1):2,3:3); end;\n")
    out = tmp_path / "validated"
    prepare(source, out, ["A", "B", "C"], True)
    tree = Phylo.read(out, "newick")
    assert tree.distance("A", "C") == 6
    source.write_text(source.read_text().replace("1:1", "1"))
    with pytest.raises(ValueError, match="branch length"):
        prepare(source, out, ["A", "B", "C"], True)



@pytest.mark.parametrize("root_source", ["outgroups", "reference"])
def test_species_support_survives_reroot_and_newick_roundtrip(tmp_path, root_source):
    import subprocess

    source = tmp_path / "species.nwk"
    source.write_text("(A:1,B:1,(C:1,(D:1,(E:1,F:1)0.999932:1)0.946:1)0:1);")
    reference = tmp_path / "reference.nwk"
    reference.write_text("((E:3,F:3):1,(((A:1,B:1):1,C:2):1,D:3):1);")
    output = tmp_path / "rooted.nwk"
    options = ["--outgroups", "E,F"] if root_source == "outgroups" else [
        "--reference-chronogram", str(reference)
    ]
    script = Path(__file__).resolve().parents[1] / "bin" / f"root_species_tree_from_{root_source}.py"
    subprocess.run([sys.executable, str(script), "--species-tree", str(source),
                    "--output", str(output), "--qc-output", str(tmp_path / "qc"),
                    *options], check=True)
    rooted = Phylo.read(output, "newick")
    tips = set("ABCDEF")
    supports = []
    for node in rooted.get_nonterminals():
        if node.confidence is not None:
            side = {t.name for t in node.get_terminals()}
            supports.append(("".join(sorted(side if "A" not in side else tips - side)), node.confidence))
    assert sorted(supports) == [("CDEF", 0), ("DEF", 0.946), ("EF", 0.999932)]
    assert rooted.root.confidence is None


def test_supplied_tree_allows_no_inference_families(tmp_path):
    import subprocess

    counts = tmp_path / "counts.tsv"
    counts.write_text("Orthogroup\tA\tB\tC\tD\tTotal\nOG1\t9\t1\t1\t1\t12\n")
    sheet = tmp_path / "samples.csv"
    sheet.write_text("species,input_data,input_type\n" + "".join(f"{s},{s}.fa,proteins\n" for s in "ABCD"))
    command = [sys.executable, str(Path(__file__).resolve().parents[1] / "bin/og_tax_summary.py"),
               str(counts), str(sheet), "4", "2", "0.5", "10", "0.5", "4", "8", "4"]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True)
    assert result.returncode and "retained no gene families" in result.stderr
    subprocess.run([*command, "--skip-species-tree-coverage"], cwd=tmp_path, check=True)
    assert "OG1" in (tmp_path / "genetree_core_ogs_counts.csv").read_text()


@CONTAINER_TESTS
@pytest.mark.parametrize("method", ["treePL", "PATHd8"])
def test_calibration_pair_identifies_the_target_ancestor(tmp_path, method):
    target = tmp_path / "target.nwk"
    target.write_text("((((A:0.1,X:0.1):0.1,C:0.2):0.2,B:0.4):0.6,D:1);")
    reference = tmp_path / "reference.nwk"
    reference.write_text("(((A:2,B:2):2,C:4):6,D:10);")
    results = tmp_path / "results"
    invoke(tmp_path, "date_species_tree.nf", results,
           ["--target", str(target), "--reference", str(reference), "--method", method])
    tree = Phylo.read(target, "newick")
    intended = tree.common_ancestor("A", "B", "C")
    assert tree.common_ancestor("A", "C") is not intended
    if method == "treePL":
        config, = (tmp_path / "work").rglob("spp_tree_treepl_final.config")
        lines = config.read_text().splitlines()
        name, = [line.split()[2] for line in lines if line.startswith("min =") and
                 float(line.split()[3]) == pytest.approx(3.2)]
        pair, = [line.split()[3:] for line in lines if line.startswith(f"mrca = {name} ")]
    else:
        config, = (tmp_path / "work").rglob("spp_tree_pathd8_input.txt")
        line, = [line for line in config.read_text().splitlines() if "fixage=4;" in line]
        pair = line.removeprefix("mrca: ").split(", ")[:2]
    assert set(pair) <= {"A", "B", "C"}
    assert tree.common_ancestor(pair) is intended
    assert (results / "species_trees/time_calibrated/time_calibrated_species_tree.newick").is_file()
