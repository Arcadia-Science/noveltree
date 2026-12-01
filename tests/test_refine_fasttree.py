import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from refine_fasttree import refine
from resolve_polytomies import parse_newick


def test_unrooted_binary_tree_passes_through_verbatim():
    native = "(a:0,b:1,(c:2,d:3)0.915:4);"
    assert "".join(refine(native, 20261029)) == native


def test_root_and_nested_polytomies_keep_original_clades_and_lengths():
    native = "(a,b,c,(d,e,f,g)0.32:2.5);"
    output = "".join(refine(native, 20261029))
    assert output == "".join(refine(native, 20261029))
    assert output.count(":0") == 3
    tree = parse_newick(output)

    def visit(node, root=False):
        if not node["children"]:
            return {node["label"]}
        assert len(node["children"]) == (3 if root else 2)
        tips = set.union(*(visit(child) for child in node["children"]))
        if node["label"] == "0.32":
            assert tips == set("defg") and node["brlen"] == "2.5"
        return tips

    assert "0.32:2.5" in output and visit(tree, True) == set("abcdefg")
