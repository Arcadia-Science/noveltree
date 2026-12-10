import csv
import gzip

import pytest

from container_helpers import CONTAINER_TESTS, invoke


@CONTAINER_TESTS
@pytest.mark.parametrize("model", ["LG", "INVALID_MODEL"])
def test_treerecs_profiles_and_fitted_tree(tmp_path, model):
    prepare_inputs(tmp_path)
    exercise_products(tmp_path, model)


def prepare_inputs(tmp_path):
    (tmp_path / "species").write_text("((A,B),(C,D));\n")
    (tmp_path / "tree").write_text("((A_x:1,A_y:1)99:1,C_x:1,D_x:1);\n")
    (tmp_path / "mapping").write_text("A_x A\nA_y A\nC_x C\nD_x D\n")
    (tmp_path / "qc").write_text("orthogroup\tleaves\nOG1\t4\n")
    (tmp_path / "alignment").write_text(
        ">A_x\nACDEFGHIKLMNPQRSTVWYACDEFG\n>A_y\nACDEFGHIKLVNPQRSTVWYACDEFG\n"
        ">C_x\nVCDEFGHIILMNPQRSTVWYAADEFG\n>D_x\nVCDFFGHIILMNQQRSTVWYAADEYG\n"
    )


def exercise_products(tmp_path, model, extra_args=()):
    results = tmp_path / "results"
    # Older output directories may already contain a plain table for this family.
    legacy = results / "orthology/OG1/OG1_paralogs.tsv"
    legacy.parent.mkdir(parents=True)
    legacy.write_text("gene1\tgene2\tog\nstale\tentry\tOG1\n")
    log = invoke(tmp_path, "treerecs.nf", results, ["--inputs", str(tmp_path), "--tree_model", model, *extra_args])
    assert "Pair tables ready for OG1: OG1_orthologs.tsv.gz and OG1_paralogs.tsv.gz" in log
    assert "Submitted process > TREERECS_RECONCILIATION:RECONCILE_FAMILY (OG1)" in log
    assert "REFIT_RECONCILED_LENGTHS" not in log and "FINALIZE_RECONCILIATION" not in log
    assert "PARSE_PHYLOHOGS" not in log
    assert "PHYLO_PROFILES" not in log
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
    pairs = gzip.decompress((results / "orthology/OG1/OG1_paralogs.tsv.gz").read_bytes()).decode()
    assert "A_x" in pairs and "A_y" in pairs and "stale" not in pairs
    orthology = results / "orthology"
    with gzip.open(orthology / "OG1/OG1_orthologs.tsv.gz", "rt") as handle:
        orthologs = list(csv.DictReader(handle, delimiter="\t"))
    paralogs = list(csv.DictReader(pairs.splitlines(), delimiter="\t"))
    assert len(orthologs) + len(paralogs) == 6
    assert {r["og"] for r in orthologs + paralogs} == {"OG1"}
    assert (orthology / "OG1/OG1_hog_membership.tsv").stat().st_size > 0
    assert (orthology / "spp_tree_node_lookup.tsv").is_file()
    assert legacy.read_text() == "gene1\tgene2\tog\nstale\tentry\tOG1\n"
    assert not (family.parent / "orthology").exists()
    assert not (results / "reconciliations/generax_per_species").exists()
    return log


@CONTAINER_TESTS
@pytest.mark.parametrize("program,signal", [("pigz", 1), ("raxml-ng", 137)])
def test_reconciliation_worker_failure(tmp_path, program, signal):
    prepare_inputs(tmp_path)
    stub = tmp_path / "injected"
    stub.write_text(f"#!/bin/sh\necho injected-error >&2\nexit {signal}\n")
    stub.chmod(0o755)
    policy = "retry" if signal == 137 else "finish"
    cfg = tmp_path / "fault.config"
    cfg.write_text(
        "process { withName: 'RECONCILE_FAMILY' {\n"
        f"containerOptions = {{ task.attempt == 1 ? '-v {stub}:/usr/local/bin/{program}:ro' : '' }}\n"
        f"errorStrategy = '{policy}'\nmaxRetries = 1\n}} }}\n"
    )
    if signal == 137:
        log = exercise_products(tmp_path, "LG", ["-c", str(cfg)])
        assert "retried" in log
    else:
        with pytest.raises(AssertionError, match="injected-error"):
            exercise_products(tmp_path, "LG", ["-c", str(cfg)])
        assert not (tmp_path / "results/reconciliations/treerecs/OG1").exists()
        assert not list((tmp_path / "results/orthology/OG1").glob("*.gz"))


@CONTAINER_TESTS
def test_reconciliation_without_history(tmp_path):
    prepare_inputs(tmp_path)
    # Reproduce Treerecs' species-tree-only XML response.
    stub = tmp_path / "treerecs"
    stub.write_text("""#!/bin/sh
mkdir -p native
cat > native/species.xml <<'XML'
<recPhylo><spTree><phylogeny><clade><name>root</name>
<clade><name>ab</name><clade><name>A</name></clade><clade><name>B</name></clade></clade>
<clade><name>cd</name><clade><name>C</name></clade><clade><name>D</name></clade></clade>
</clade></phylogeny></spTree></recPhylo>
XML
""")
    stub.chmod(0o755)
    cfg = tmp_path / "no-history.config"
    cfg.write_text(f"process {{ withName: 'RECONCILE_FAMILY' {{ containerOptions = '-v {stub}:/usr/local/bin/treerecs:ro' }} }}\n")
    args = ["--inputs", str(tmp_path), "--tree_model", "LG", "-c", str(cfg)]
    results = tmp_path / "results"
    for extra in ([], ["-resume"]):
        log = invoke(tmp_path, "treerecs.nf", results, args + extra)
        assert "Pair tables ready" not in log
        if extra:
            assert "Submitted process" not in log
        root = results / "reconciliations/treerecs"
        assert sorted(p.name for p in (root / "OG1").iterdir()) == ["OG1_manifest.tsv", "OG1_reconciliation.tsv"]
        with (root / "family_manifest.tsv").open() as handle:
            row, = csv.DictReader(handle, delimiter="\t")
        assert row["status"] == "no_reconciliation" and not row["gene_tree"]
        assert not (results / "orthology/OG1").exists()
        assert not (results / "gene_family_trees/reconciled/OG1_reconciled_gft.newick").exists()

    manifest, = (tmp_path / "work").glob("*/*/OG1/OG1_manifest.tsv")
    manifest.unlink()
    log = invoke(tmp_path, "treerecs.nf", results, args + ["-resume"])
    assert "Submitted process > TREERECS_RECONCILIATION:RECONCILE_FAMILY (OG1)" in log
    assert "Submitted process > TREERECS_RECONCILIATION:LABEL_SPECIES_TREE" not in log
