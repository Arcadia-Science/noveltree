import csv

import pytest

from container_helpers import CONTAINER_TESTS, invoke


@CONTAINER_TESTS
@pytest.mark.parametrize("model", ["LG", "INVALID_MODEL"])
def test_treerecs_profiles_and_fitted_tree(tmp_path, model):
    (tmp_path / "species").write_text("((A,B),(C,D));\n")
    (tmp_path / "tree").write_text("((A_x:1,A_y:1)99:1,C_x:1,D_x:1);\n")
    (tmp_path / "mapping").write_text("A_x A\nA_y A\nC_x C\nD_x D\n")
    (tmp_path / "qc").write_text("orthogroup\tleaves\nOG1\t4\n")
    (tmp_path / "alignment").write_text(
        ">A_x\nACDEFGHIKLMNPQRSTVWYACDEFG\n>A_y\nACDEFGHIKLVNPQRSTVWYACDEFG\n"
        ">C_x\nVCDEFGHIILMNPQRSTVWYAADEFG\n>D_x\nVCDFFGHIILMNQQRSTVWYAADEYG\n"
    )
    results = tmp_path / "results"
    invoke(tmp_path, "treerecs.nf", results, ["--inputs", str(tmp_path), "--tree_model", model])
    family = results / "reconciliations/treerecs/OG1"
    succeeded = model == "LG"
    status = "ok" if succeeded else "fit_failed"
    with (family.parent / "family_manifest.tsv").open() as handle:
        row, = csv.DictReader(handle, delimiter="\t")
    assert row["family"] == "OG1" and row["status"] == status
    assert bool(row["gene_tree"]) == bool(row["fitted_nhx"]) == succeeded
    assert (results / row["event_nhx"]).is_file()
    assert f"\t{status}\t" in (family / "OG1_refit.tsv").read_text()
    assert (family / "OG1_fitted.nhx").is_file() == succeeded
    assert (results / "gene_family_trees/reconciled/OG1_reconciled_gft.newick").is_file() == succeeded
    assert (results / "gene_family_evolution/duplication_count_per_species_per_gene_family.tsv").is_file()
    pairs = (results / "orthology/OG1/OG1_paralogs.tsv").read_text()
    assert "A_x" in pairs and "A_y" in pairs
    assert not (results / "reconciliations/generax_per_species").exists()
