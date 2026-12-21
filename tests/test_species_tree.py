from collections import Counter
from pathlib import Path
import os
import re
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


def write_species_tree_inputs(tmp_path):
    """Fifteen 4-species gene trees and maps, one family's reconciliation inputs and a chronogram."""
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
    return dated


def species_tree_arguments(tmp_path, dated, route):
    args = ["--inputs", str(tmp_path), "--tree_model", "LG", "--species_tree_method", "astral-pro3",
            "--speciesrax_bundle_size", "8", "--outgroups", "A,B" if route == "outgroup" else "none"]
    if route == "reference":
        # S3 transfers enabled with local inputs still use normal Nextflow staging.
        args.extend(["--species_tree_s3_python", sys.executable])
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
    return args


@CONTAINER_TESTS
@pytest.mark.parametrize("route", ["outgroup", "reference", "speciesrax-root", "supplied"])
def test_species_tree_to_reconciliation(tmp_path, route):
    dated = write_species_tree_inputs(tmp_path)
    results = tmp_path / "results"
    log = invoke(tmp_path, "species_tree.nf", results, species_tree_arguments(tmp_path, dated, route))
    assert (results / "reconciliations/treerecs/OG0000000/OG0000000_fitted.nhx").is_file()
    if route == "supplied":
        assert all(name not in log for name in ("BUNDLE_SPECIESRAX_INPUTS", "BUNDLE_S3_SPECIES_TREE_INPUTS", "ASTRAL_PRO3"))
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


@CONTAINER_TESTS
@pytest.mark.parametrize("route", ["outgroup", "reference", "speciesrax-root", "supplied"])
def test_fast_species_tree_matches_default(tmp_path, route):
    """--species_tree_fast gives the same species tree and reconciliation with the real tools.

    ASTRAL_PRO3 gets 2 CPUs and runs 2 threads. The sized job gets 1 CPU and still runs
    2 threads, as it keeps ASTRAL_PRO3's thread count with fewer CPUs in a pipeline run.
    """
    dated = write_species_tree_inputs(tmp_path)
    config = tmp_path / "threads.config"
    config.write_text("process {\n"
                      "    withName: 'ASTRAL_PRO3' { cpus = 2 }\n"
                      "    withName: 'ASTRAL_PRO3_SIZED' { cpus = 1; ext.threads = 2 }\n"
                      "}\n")
    outputs = {}
    for fast in (False, True):
        launch = tmp_path / ("fast" if fast else "default")
        launch.mkdir()
        results = launch / "results"
        args = species_tree_arguments(tmp_path, dated, route) + ["-c", str(config)]
        log = invoke(launch, "species_tree.nf", results, args + (["--species_tree_fast"] if fast else []))
        jobs = {"ASTRAL_PRO3", "PREPARE_SPECIES_TREE", "ROOT_ASTRAL_TREE", "ASTRAL_PRO3_SIZED",
                "PREPARE_AND_ROOT_ASTRAL_TREE"}
        ran = {name for name in jobs if re.search(rf":{name}( |$)", log, re.MULTILINE)}
        if route == "supplied":
            assert not ran
        elif fast:
            assert ran == {"ASTRAL_PRO3_SIZED", "PREPARE_AND_ROOT_ASTRAL_TREE"}
            script, = [p.read_text() for p in (launch / "work").rglob(".command.sh") if "astral-pro3" in p.read_text()]
            assert "astral-pro3 -t 2 " in script
        else:
            assert ran == {"ASTRAL_PRO3", "PREPARE_SPECIES_TREE", "ROOT_ASTRAL_TREE"}
        # Logs and other bookkeeping hold run times (as in tools/compare-runs); every other
        # published file must match byte for byte.
        bookkeeping = re.compile(r"(\.log|\.html|\.iqtree|\.ready)$|(^|/)(versions\.yml|Log\.txt|\.exitcode|\.command\.[^/]*)$")
        outputs[fast] = {name: p.read_bytes() for p in sorted(results.rglob("*"))
                         if p.is_file() and not bookkeeping.search(name := str(p.relative_to(results)))}
    assert any("species_trees/" in name for name in outputs[False])
    assert any("reconciliations/" in name for name in outputs[False])
    assert outputs[True] == outputs[False]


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
@pytest.mark.parametrize(("method", "cv"), [("treePL", False), ("treePL", True), ("PATHd8", False)])
def test_calibration_pair_identifies_the_target_ancestor(tmp_path, method, cv):
    target = tmp_path / "target.nwk"
    target.write_text("((((A:0.1,X:0.1):0.1,C:0.2):0.2,B:0.4):0.6,D:1);")
    reference = tmp_path / "reference.nwk"
    reference.write_text("(((A:2,B:2):2,C:4):6,D:10);")
    results = tmp_path / "results"
    invoke(tmp_path, "date_species_tree.nf", results,
           ["--target", str(target), "--reference", str(reference), "--method", method] + (["--species_tree_cv"] if cv else []))
    tree = Phylo.read(target, "newick")
    intended = tree.common_ancestor("A", "B", "C")
    assert tree.common_ancestor("A", "C") is not intended
    if method == "treePL":
        config, = (tmp_path / "work").rglob("spp_tree_treepl_final.config")
        import re
        lines = config.read_text().splitlines()
        chosen, = [float(line.split()[2]) for line in lines if line.startswith("smooth =")]
        scores = config.parent / "cv.out"
        if cv:
            import math
            candidates = [(float(score), float(smooth)) for smooth, score in
                          re.findall(r"chisq: \(([^)]+)\) (\S+)", scores.read_text())
                          if math.isfinite(float(score)) and float(score) >= 0]
            assert chosen == min(candidates, key=lambda entry: entry[0])[1]
        else:
            assert chosen == 100
            assert not scores.exists()
            assert not (config.parent / "spp_tree_treepl_cv.config").exists()
        name, = [line.split()[2] for line in lines if line.startswith("min =") and
                 float(line.split()[3]) == pytest.approx(3.2)]
        pair, = [line.split()[3:] for line in lines if line.startswith(f"mrca = {name} ")]
    else:
        config, = (tmp_path / "work").rglob("spp_tree_pathd8_input.txt")
        line, = [line for line in config.read_text().splitlines() if "minage=3.2;" in line]
        pair = line.removeprefix("mrca: ").split(", ")[:2]
    assert set(pair) <= {"A", "B", "C"}
    assert tree.common_ancestor(pair) is intended
    assert (results / "species_trees/time_calibrated/time_calibrated_species_tree.newick").is_file()


@CONTAINER_TESTS
def test_treepl_seed_makes_the_species_chronogram_repeatable(tmp_path):
    """treePL seeds from the clock by default; --treepl_seed fixes it for both treePL passes."""
    target = tmp_path / "target.nwk"
    target.write_text("((((A:0.1,X:0.1):0.1,C:0.2):0.2,B:0.4):0.6,D:1);")
    reference = tmp_path / "reference.nwk"
    reference.write_text("(((A:2,B:2):2,C:4):6,D:10);")

    def date(name, seed=None):
        run = tmp_path / name
        run.mkdir()
        invoke(run, "date_species_tree.nf", run / "results",
               ["--target", str(target), "--reference", str(reference), "--method", "treePL",
                "--species_tree_cv"] + ([] if seed is None else ["--treepl_seed", str(seed)]))
        configs = {path.name: path.read_text().splitlines() for path in (run / "work").rglob("spp_tree_treepl_*.config")}
        assert set(configs) == {"spp_tree_treepl_cv.config", "spp_tree_treepl_final.config"}
        log, = (run / "work").rglob("treepl_cv.log")
        tree = run / "results/species_trees/time_calibrated/time_calibrated_species_tree.newick"
        return configs, log.read_text(), tree.read_text()

    configs, log, _ = date("clock")
    assert not [line for lines in configs.values() for line in lines if line.startswith("seed")]
    assert "using system clock for random number seed" in log

    first = date("seeded_1", seed=7)
    second = date("seeded_2", seed=7)  # starts seconds later, so a clock seed would differ
    for configs, log, _ in (first, second):
        assert all(lines.count("seed = 7") == 1 for lines in configs.values())
        assert "setting the random number seed to 7" in log
    assert first[2] == second[2]


@CONTAINER_TESTS
@pytest.mark.parametrize("inherit_bounds", [True, False])
def test_gene_dating_only_emits_valid_fits(tmp_path, inherit_bounds):
    import csv
    (tmp_path / "species.nwk").write_text("((A:5,B:5):5,C:10);")
    tree = "((A_p1:0.12,A_p2:0.17)D:0.10,(B_p1:0.10,B_p2:0.12)D:0.18)S;"
    (tmp_path / "one.nwk").write_text(tree)
    (tmp_path / "none.nwk").write_text(tree.replace(")S;", ")D;"))
    (tmp_path / "msa.fa").write_text(">A_p1\nAAAA\n>A_p2\nAAAC\n>B_p1\nACAA\n>B_p2\nAACA\n")
    bounds = tmp_path / "species_calibrations.tsv"
    bounds.write_text("tipA\ttipB\tage_mya\tmin_mya\tmax_mya\nA\tB\t6\t4.8\t7.2\n")
    results = tmp_path / "results"
    args = ["--inputs", str(tmp_path), "--bounds", str(bounds) if inherit_bounds else "false"]
    directory = results / "gene_family_trees/time_calibrated"
    if not inherit_bounds:
        # Older versions published the undated substitution tree at this path.
        directory.mkdir(parents=True)
        (directory / "none_dated.newick").write_text((tmp_path / "none.nwk").read_text())
        (directory / "none_calibrations.csv").write_text("gene_node,age_mya\n")
    invoke(tmp_path, "date_gene_families.nf", results, args)
    assert (results / "dated_ids").read_text().strip() == "one"
    if inherit_bounds:
        assert not (directory / "none_dated.newick").exists()
    else:
        assert (directory / "none_dated.newick").exists()
        first_run = set((tmp_path / "work").rglob(".command.run"))
        assert len(first_run) == 2
        (results / "dated_ids").unlink()
        invoke(tmp_path, "date_gene_families.nf", results, args)
        assert set((tmp_path / "work").rglob(".command.run")) == first_run
        assert (results / "dated_ids").read_text().strip() == "one"
    assert "No speciation calibration" in (directory / "none_dating_status.tsv").read_text()
    dated = Phylo.read(directory / "one_dated.newick", "newick")
    low, high = (4.8, 7.2) if inherit_bounds else (4, 6)
    assert all(dated.distance(tip) == pytest.approx(5) for tip in dated.get_terminals())
    with (directory / "one_calibrations.csv").open() as stream:
        row, = csv.DictReader(stream)
    assert (float(row["min_mya"]), float(row["max_mya"])) == pytest.approx((low, high))


@CONTAINER_TESTS
@pytest.mark.parametrize("exit_code", [0, 1, 126, 127])
def test_failed_gene_fit_never_emits_a_dated_tree(tmp_path, exit_code):
    import subprocess
    scripts = Path(__file__).resolve().parents[1] / "bin/zoogle"
    (tmp_path / "gf").write_text("((A_p:0.1,B_p:0.1)S:0.1,(C_p:0.1,D_p:0.1)S:0.1)S;")
    (tmp_path / "species").write_text("((A:2,B:2):8,(C:3,D:3):7);")
    (tmp_path / "msa").write_text(">A_p\nAAAA\n>B_p\nCAAA\n>C_p\nACAA\n>D_p\nAACA\n")
    stub = tmp_path / "treePL"
    stub.write_text("#!/bin/sh\n" + ("cp gf $(awk '/^outfile/ {print $3}' $1)\n" if exit_code == 0 else f"exit {exit_code}\n"))
    stub.chmod(0o755)
    result = subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64",
                    "--user", f"{os.getuid()}:{os.getgid()}",
                    "-v", f"{scripts}:/scripts:ro", "-v", f"{tmp_path}:/test", "-w", "/test",
                    "-v", f"{stub}:/opt/conda/bin/treePL:ro", "arcadiascience/zoogle:1.2.0",
                    "Rscript", "/scripts/date_gene_family_tree.R", "gf", "species", "msa",
                    "OG", ".2", "dated", "cal.csv"], check=False)
    assert not (tmp_path / "dated").exists()
    if exit_code in (126, 127):
        assert result.returncode == exit_code
        assert not (tmp_path / "OG_dating_status.tsv").exists()
        return
    result.check_returncode()
    status = (tmp_path / "OG_dating_status.tsv").read_text()
    assert "skipped" in status
    assert ("outside" if exit_code == 0 else "treePL failed") in status


@CONTAINER_TESTS
def test_zoogle_counts_preserve_eligibility_and_dating(tmp_path):
    import csv
    import subprocess

    ids = ["A_x_p1", "A_x_p2", "B_p3", "B_p4", "A_x_p5", "A_x_p6"]
    seq = "ACDEFGHIKLMNPQRSTVWY"
    (tmp_path / "original.fa").write_text("".join(f">{p} detail\n{seq}\n" for p in ids))
    groups = {"four": ids[:4], "three": ids[:3], "single": [ids[i] for i in (0, 1, 4, 5)]}
    for group, kept in groups.items():
        (tmp_path / f"{group}.msa").write_bytes(
            "".join(f">{p} detail\r\nACD-\r\nEFGH\r\n" for p in kept).encode()
        )
    (tmp_path / "gf").write_text("((A_x_p1:.12,A_x_p2:.17)D:.10,(B_p3:.10,B_p4:.12)D:.18)S;")
    (tmp_path / "species").write_text("(A_x:5,B:5);")
    (tmp_path / "supported.nwk").write_text("((A_x_p1:.12,A_x_p2:.17)95/0.9:.10,B_p3:.10,B_p4:.12);")
    (tmp_path / "map.link").write_text("".join(f"{p} {p.rsplit('_', 1)[0]}\n" for p in ids[:4]))
    results = tmp_path / "results"
    args = ["--inputs", str(tmp_path), "--max_memory", "8.GB"]
    invoke(tmp_path, "zoogle_counts.nf", results, args)
    props = results / "protein_properties"
    eligible = set()
    for group, kept in groups.items():
        summary, = props.rglob(f"{group}_summary_statistics.csv")
        with summary.open() as stream:
            proteins = [row["id"] for row in csv.DictReader(stream)]
        assert proteins == kept
        species = {p.rsplit("_", 1)[0] for p in proteins}
        with (props / "family-counts" / f"{group}.tsv").open() as stream:
            counts, = csv.DictReader(stream, delimiter="\t")
        assert counts == {"proteins": str(len(kept)), "species": str(len(species))}
        if len(proteins) >= 4 and len(species) >= 2:
            eligible.add(group)
    assert set((results / "eligible").read_text().splitlines()) == eligible == {"four"}
    work = [p.parent for p in (tmp_path / "work").rglob(".command.sh") if "--numsites=8" in p.read_text()]
    assert len(work) == 2
    assert all(not list(d.glob("*.msa")) for d in work)
    qc = results / "gene_family_trees/reconciliation_ready/four_reconciliation_qc.tsv"
    with qc.open() as stream:
        assert next(csv.DictReader(stream, delimiter="\t"))["alignment_columns"] == "8"
    scripts = Path(__file__).resolve().parents[1] / "bin/zoogle"
    subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64",
                    "-v", f"{scripts}:/scripts:ro", "-v", f"{tmp_path}:/test", "-w", "/test",
                    "arcadiascience/zoogle:1.2.0", "Rscript", "/scripts/date_gene_family_tree.R",
                    "gf", "species", "four.msa", "four", ".2", "old.nwk", "old.csv"], check=True)
    dates = results / "gene_family_trees/time_calibrated"
    assert (dates / "four_dated.newick").read_bytes() == (tmp_path / "old.nwk").read_bytes()
    assert (dates / "four_calibrations.csv").read_bytes() == (tmp_path / "old.csv").read_bytes()
    (results / "eligible").unlink()
    assert "Submitted process" not in invoke(tmp_path, "zoogle_counts.nf", results, args)
    assert (dates / "withoutProperties_dated.newick").is_file()

    # Reuse old preparation outputs and force dating to run again.
    header, row = qc.read_text().splitlines()
    assert header.endswith("\talignment_columns")
    qc.write_text("\n".join(line.rsplit("\t", 1)[0] for line in (header, row)) + "\n")
    dates.rename(tmp_path / "first_dating_results")
    (results / "eligible").unlink()
    log = invoke(tmp_path, "zoogle_counts.nf", results, args)
    submitted = [line for line in log.splitlines() if "Submitted process" in line]
    assert len(submitted) == 2 and all("DATE_GENE_FAMILY_TREES" in line for line in submitted)
    assert (dates / "four_dated.newick").read_bytes() == (tmp_path / "old.nwk").read_bytes()
    assert (dates / "four_calibrations.csv").read_bytes() == (tmp_path / "old.csv").read_bytes()


@CONTAINER_TESTS
def test_gene_dating_selects_best_valid_seed(tmp_path):
    import csv
    import subprocess

    scripts = Path(__file__).resolve().parents[1] / "bin/zoogle"
    (tmp_path / "gf").write_text("((A_p:.1,B_p:.1)S:.1,(C_p:.1,D_p:.1)S:.1)S;")
    (tmp_path / "species").write_text("((A:2,B:2):8,(C:3,D:3):7);")
    stub = tmp_path / "treePL"
    stub.write_text("""#!/bin/sh
seed=$(awk '/^seed/ {print $3}' "$1")
out=$(awk '/^outfile/ {print $3}' "$1")
case "$seed" in
    31) cp gf "$out" ;;
    32) echo '((A_p:2,B_p:2):9,(C_p:3,D_p:3):8);' > "$out" ;;
    *) echo '((A_p:2,B_p:2):8,(C_p:3,D_p:3):7);' > "$out" ;;
esac
echo "after opt calc: $seed"
""")
    stub.chmod(0o755)
    subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64",
                    "-e", "DATING_CPUS=4", "-v", f"{scripts}:/scripts:ro",
                    "-v", f"{tmp_path}:/test", "-w", "/test",
                    "-v", f"{stub}:/opt/conda/bin/treePL:ro", "arcadiascience/zoogle:1.2.0",
                    "Rscript", "/scripts/date_gene_family_tree.R", "gf", "species",
                    "--numsites=100", "OG", ".2", "dated", "cal.csv"], check=True)
    with (tmp_path / "OG_dating_fits.tsv").open() as stream:
        fits = list(csv.DictReader(stream, delimiter="\t"))
    assert len(fits) == 16
    assert "outside" in fits[0]["reason"]
    assert [r["seed"] for r in fits if r["selected"] == "TRUE"] == ["32"]
    assert Phylo.read(tmp_path / "dated", "newick").distance("A_p") == 11
    with (tmp_path / "OG_dating_nodes.tsv").open() as stream:
        root = next(csv.DictReader(stream, delimiter="\t"))
    assert root["valid_fits"] == "15"
    assert float(root["mean_mya"]) == pytest.approx(10 + 1 / 15)
    assert float(root["sd_mya"]) == pytest.approx(15 ** -0.5)
