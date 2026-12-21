"""Unit tests for compare_runs.py. Run with: python -m pytest tools/compare-runs"""

import gzip
import io
import json
import sys
import tarfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import compare_runs as cr  # noqa: E402


def write(root: Path, rel: str, data) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data if isinstance(data, bytes) else data.encode())


def run(base: Path, head: Path, *args) -> tuple[int, dict]:
    out = base.parent / "result.json"
    code = cr.main([str(base), str(head), "--json", str(out), *args])
    return code, json.loads(out.read_text())


@pytest.fixture
def dirs(tmp_path):
    base, head = tmp_path / "base", tmp_path / "head"
    base.mkdir()
    head.mkdir()
    return base, head


ALN_A = ">s1\nMK-LV\n>s2\nMKA-V\n>s3\nM-ALV\n"
ALN_B = ">s1\nMKL-V\n>s2\nMKA-V\n>s3\nM-ALV\n"  # s1's L moved one column


def test_identical_and_bookkeeping_files_pass(dirs):
    base, head = dirs
    for root in dirs:
        write(root, "orthofinder/Orthogroups.tsv", "OG\tA\nOG0000001\ta1\n")
    write(base, "pipeline_info/execution_trace_1.txt", "x")
    write(head, "pipeline_info/execution_trace_2.txt", "y")
    write(base, "gene_family_trees/original/reports/OG0000001.iqtree", "time 1")
    write(head, "gene_family_trees/original/reports/OG0000001.iqtree", "time 2")
    code, result = run(base, head)
    assert code == 0 and result["pass"]


def test_dated_results_folder_is_matched(dirs):
    base, head = dirs
    write(base, "orthofinder/prep/OrthoFinder/Results_Dec18/SpeciesIDs.txt", "0: a\n")
    write(head, "orthofinder/prep/OrthoFinder/Results_Jan02/SpeciesIDs.txt", "0: a\n")
    assert run(base, head)[0] == 0


def test_reordered_rows_gzip_and_tar_metadata_are_equivalent(dirs):
    base, head = dirs
    write(base, "counts/table.tsv", "og\tn\nOG0000001\t3\nOG0000002\t4\n")
    write(head, "counts/table.tsv", "og\tn\nOG0000002\t4\nOG0000001\t3\n")
    write(base, "x/a.txt.gz", gzip.compress(b"same\n", mtime=1))
    write(head, "x/a.txt.gz", gzip.compress(b"same\n", mtime=2))
    for root, stamp in ((base, 1), (head, 2)):
        buffer = io.BytesIO()
        with tarfile.open(fileobj=buffer, mode="w") as archive:
            info = tarfile.TarInfo("Blast0_0.txt.gz")
            payload = gzip.compress(b"q\ts\t1e-5\n", mtime=stamp)
            info.size, info.mtime = len(payload), stamp
            archive.addfile(info, io.BytesIO(payload))
        write(root, "blast_bundles/BlastBundle_0.tar", buffer.getvalue())
    code, result = run(base, head)
    assert code == 0
    assert result["layers"]["blast_bundles"]["equivalent"] == 1


def test_missing_family_is_named(dirs):
    base, head = dirs
    write(base, "alignments/original/OG0000007_linsi.fa", ALN_A)
    code, result = run(base, head, "--report", str(base.parent / "r.md"))
    assert code == 1
    assert "OG0000007" in (base.parent / "r.md").read_text()
    assert result["failures"]["alignments/original"] == "1 only in base"


def test_alignment_change_needs_a_floor(dirs):
    base, head = dirs
    write(base, "alignments/original/OG0000001_linsi.fa", ALN_A)
    write(head, "alignments/original/OG0000001_linsi.fa", ALN_B)
    code, result = run(base, head)
    assert code == 1
    tc = result["results"][0]["metrics"]["tc"]
    assert 0 < tc < 1
    assert run(base, head, "--mode", "noise")[0] == 1  # no floor: numbers only
    floor = base.parent / "floor.json"
    floor.write_text(json.dumps({"layers": {"alignments/original": {"min_tc": tc - 0.01, "changed_share": 1.0}}}))
    assert run(base, head, "--mode", "noise", "--floor", str(floor))[0] == 0
    floor.write_text(json.dumps({"layers": {"alignments/original": {"min_tc": tc + 0.01, "changed_share": 1.0}}}))
    assert run(base, head, "--mode", "noise", "--floor", str(floor))[0] == 1


def test_changed_residues_fail_unless_layer_allows_them(dirs):
    base, head = dirs
    write(base, "alignments/trimmed/OG0000001_clipkit.fa", ">s1\nMKLV\n>s2\nMKAV\n")
    write(head, "alignments/trimmed/OG0000001_clipkit.fa", ">s1\nMKL-\n>s2\nMKA-\n")
    floor = base.parent / "floor.json"
    floor.write_text(json.dumps({"layers": {"alignments/trimmed": {"min_tc": 0.0, "changed_share": 1.0}}}))
    assert run(base, head, "--mode", "noise", "--floor", str(floor))[0] == 1
    floor.write_text(json.dumps({"layers": {"alignments/trimmed": {"min_tc": 0.0, "changed_share": 1.0, "residue_changes": True}}}))
    assert run(base, head, "--mode", "noise", "--floor", str(floor))[0] == 0


def test_unaligned_fasta_with_other_residues_always_fails(dirs):
    base, head = dirs
    write(base, "preprocessing/final_proteomes/Homo-sapiens.fa", ">a\nMKLV\n>b\nMMM\n")
    write(head, "preprocessing/final_proteomes/Homo-sapiens.fa", ">a\nMKLI\n>b\nMMM\n")
    assert run(base, head, "--mode", "noise")[0] == 1


def test_tree_rotation_is_equivalent_and_topology_change_is_measured(dirs):
    base, head = dirs
    write(base, "gene_family_trees/original/OG0000001.newick", "((a:1,b:1)90:0.5,(c:1,d:1)80:0.5);")
    write(head, "gene_family_trees/original/OG0000001.newick", "((d:1,c:1)80:0.5,(b:1,a:1)90:0.5);")
    code, result = run(base, head)
    assert code == 0
    write(head, "gene_family_trees/original/OG0000001.newick", "((a:1,c:1):0.5,(b:1,d:1):0.5);")
    code, result = run(base, head)
    assert code == 1
    metrics = result["results"][0]["metrics"]
    assert metrics["nrf"] == 1.0


def test_tree_parser_handles_comments_quotes_and_supports():
    tree = cr.Tree("(('Homo sapiens_P1':0.1[&&NHX:S=x],B_2:2e-3)0.95:1,C:3)root;")
    assert sorted(tree.tips) == ["B_2", "C", "Homo sapiens_P1"]
    status, _, _, _ = cr.compare_trees("((a,b),(c,d));", "((b,a),(c,d));\n")
    assert status == "equivalent"


def test_branch_length_change_uses_rel_tol(dirs):
    base, head = dirs
    write(base, "species_trees/x/tree.nwk", "((a:1,b:1):1,c:1);")
    write(head, "species_trees/x/tree.nwk", "((a:1,b:1.0000000001):1,c:1);")
    assert run(base, head)[0] == 1
    assert run(base, head, "--mode", "noise")[0] == 0


def test_pvalues_compared_within_permutation_noise(dirs):
    base, head = dirs
    header = "protein\tdist\tpvalue_rowwise\n"
    write(base, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.040\np2\t0.7\t0.500\n")
    write(head, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.046\np2\t0.7\t0.480\n")
    assert run(base, head)[0] == 1
    assert run(base, head, "--mode", "noise", "--permutations", "1000")[0] == 0
    write(head, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.200\np2\t0.7\t0.480\n")
    assert run(base, head, "--mode", "noise", "--permutations", "1000")[0] == 1


def test_pvalue_allowance_grows_with_the_number_of_values():
    assert cr.pvalue_z(0) == cr.pvalue_z(1) == 4.0
    assert 5.0 < cr.pvalue_z(2000) < cr.pvalue_z(20000) < 5.6


def test_pvalue_allowance_counts_every_value_in_the_run(dirs):
    base, head = dirs
    header = "protein\tdist\tpvalue_rowwise\n"
    # One p-value 4.5 standard errors away (0.10 at p = 0.5 with 1,000 permutations).
    write(base, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.50\n")
    write(head, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.60\n")
    code, result = run(base, head, "--mode", "noise")
    assert code == 1 and result["pvalues"] == {"values": 1, "z": 4.0}
    # The same change among 2,000 values compared is within what chance gives.
    rows = "".join(f"q{i}\t0.5\t0.25\n" for i in range(1999))
    shifted = "".join(f"q{i}\t0.5\t0.26\n" for i in range(1999))
    write(base, "zoogle/protein-pvals/OG0000002_pvals.tsv", header + rows)
    write(head, "zoogle/protein-pvals/OG0000002_pvals.tsv", header + shifted)
    code, result = run(base, head, "--mode", "noise")
    assert code == 0 and result["pvalues"]["values"] == 2000
    # A larger shift still fails.
    write(head, "zoogle/protein-pvals/OG0000001_pvals.tsv", header + "p1\t0.5\t0.70\n")
    assert run(base, head, "--mode", "noise")[0] == 1


def test_identical_code_rarely_fails_the_pvalue_rule():
    """Simulated permutation tests from the same code: about 1 comparison in 1,000 may fail."""
    import random
    rng = random.Random(11)
    permutations, values, comparisons = 1000, 2000, 300
    z = cr.pvalue_z(values)
    truth = [rng.choice((0.001, 0.01, 0.05, 0.2, 0.5, 0.9)) for _ in range(values)]
    draw = lambda p: (rng.binomialvariate(permutations, p) + 1) / (permutations + 1)
    failures = sum(cr.pvalue_ratio([(draw(p), draw(p)) for p in truth], permutations, z) > 1
                   for _ in range(comparisons))
    fixed_four = sum(cr.pvalue_ratio([(draw(p), draw(p)) for p in truth], permutations) > 1
                     for _ in range(comparisons))
    assert failures <= 2
    assert fixed_four > failures


def test_numeric_change_beyond_tolerance_fails(dirs):
    base, head = dirs
    write(base, "zoogle/protein-dist-mats/OG0000001.tsv", "a\tb\td\np1\tp2\t1.0\n")
    write(head, "zoogle/protein-dist-mats/OG0000001.tsv", "a\tb\td\np1\tp2\t1.1\n")
    assert run(base, head, "--mode", "noise")[0] == 1
    assert run(base, head, "--mode", "noise", "--rel-tol", "0.2")[0] == 0


def test_more_changes_than_the_floor_allows_fails(dirs):
    base, head = dirs
    for i in range(20):
        write(base, f"alignments/original/OG00000{i:02d}_linsi.fa", ALN_A)
        write(head, f"alignments/original/OG00000{i:02d}_linsi.fa", ALN_B if i < 15 else ALN_A)
    floor = base.parent / "floor.json"
    floor.write_text(json.dumps({"layers": {"alignments/original": {"min_tc": 0.0, "changed_share": 0.1}}}))
    code, result = run(base, head, "--mode", "noise", "--floor", str(floor))
    assert code == 1
    assert "identical runs changed 10%" in result["failures"]["alignments/original"]


def test_write_floor_round_trip(dirs):
    base, head = dirs
    write(base, "alignments/original/OG0000001_linsi.fa", ALN_A)
    write(head, "alignments/original/OG0000001_linsi.fa", ALN_B)
    floor = base.parent / "floor.json"
    assert cr.main([str(base), str(head), "--write-floor", str(floor)]) == 1
    assert cr.main([str(base), str(head), "--mode", "noise", "--floor", str(floor)]) == 0
