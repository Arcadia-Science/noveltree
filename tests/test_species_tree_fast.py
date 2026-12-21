"""Shorten the species-tree step with --species_tree_fast.

Stand-in tools replace ASTER, GeneRax and the Biopython scripts, so these tests need
Nextflow but no containers. They load the pipeline's base.config and modules.config to
check the CPU requests. The real tools run with and without the setting in
test_species_tree.py::test_fast_species_tree_matches_default.
"""
import csv
import math
import os
import subprocess
from pathlib import Path

import pytest

from container_helpers import INTEGRATION

REPO = INTEGRATION.parents[1]
FAKE = INTEGRATION / "fake_species_tree"
ASTRAL_JOBS = {"ASTRAL_PRO3", "PREPARE_SPECIES_TREE", "ROOT_ASTRAL_TREE"}
FAST_JOBS = {"ASTRAL_PRO3_SIZED", "PREPARE_AND_ROOT_ASTRAL_TREE"}


def write_inputs(directory, padding=0):
    """Fifteen 4-species families; `padding` bytes of comment make the first tree large."""
    directory.mkdir()
    for i in range(15):
        og = f"OG{i:07d}"
        tree = f"(({og}_A:0.1,{og}_B:0.2):0.1,{og}_C:0.3,{og}_D:0.1);\n"
        (directory / f"{og}_iqt.newick").write_text(tree + ("[" + "x" * padding + "]\n" if i == 0 and padding else ""))
        (directory / f"{og}_map.link").write_text("".join(f"{og}_{s} {s}\n" for s in "ABCD"))
    (directory / "speciesrax_family_selection.tsv").write_text("orthogroup\tselected\nOG0000000\ttrue\n")
    (directory / "speciesrax_selected_species_coverage.tsv").write_text("species\tselected_families\nA\t15\n")
    (directory / "reference.nwk").write_text("((A:1,B:1):2,(C:2.25,D:2.25):0.75);\n")
    (directory / "dated.nwk").write_text("((A:1,B:1):2,(C:2.25,D:2.25):0.75);\n")
    return directory


def run(tmp_path, name, inputs, route, fast):
    """Run SPECIES_TREE alone; return {process: [trace rows]} and the results folder."""
    launch = tmp_path / name
    launch.mkdir()
    config = launch / "steps.config"
    config.write_text(f"""
        params.publish_dir_mode = 'copy'
        params.msa_trimmer = 'clipkit'
        params.aligner = 'auto'
        params.tree_method = 'iqtree'
        params.iqtree_fasttree_fallback = true
        params.simplified = true
        params.max_cpus = 40
        params.max_memory = '256 GB'
        params.max_time = '1 h'
        includeConfig '{REPO}/conf/base.config'
        includeConfig '{REPO}/conf/modules.config'
        docker.enabled = false
        env.PATH = "{FAKE}:{REPO / 'bin'}:{os.environ['PATH']}"
        executor.cpus = 64
        executor.memory = '1 TB'
        process.errorStrategy = 'terminate'
        trace.fields = 'name,status,cpus,workdir'
        trace.raw = true
        def check_max(obj, type) {{
            if (type == 'memory') return [obj, params.max_memory as nextflow.util.MemoryUnit].min()
            if (type == 'time') return [obj, params.max_time as nextflow.util.Duration].min()
            return Math.min(obj, params.max_cpus as int)
        }}
    """)
    results = launch / "results"
    args = ["--inputs", str(inputs), "--species_tree_only", "--speciesrax_bundle_size", "8",
            "--species_tree_method", "speciesrax" if route == "speciesrax" else "astral-pro3",
            "--outgroups", "A,B" if route in ("outgroup", "speciesrax") else "none"]
    if route == "reference":
        args += ["--reference_time_tree", str(inputs / "reference.nwk")]
    if route == "speciesrax":
        args += ["--speciesrax_selection", str(inputs / "speciesrax_family_selection.tsv"),
                 "--speciesrax_coverage", str(inputs / "speciesrax_selected_species_coverage.tsv")]
    if route == "supplied":
        args += ["--dated_species_tree", str(inputs / "dated.nwk")]
    if fast:
        args.append("--species_tree_fast")
    trace = launch / "trace.tsv"
    result = subprocess.run(
        ["nextflow", "run", str(INTEGRATION / "species_tree.nf"), "-c", str(config), "-ansi-log", "false",
         "--outdir", str(results), "-work-dir", str(launch / "work"), "-with-trace", str(trace), *args],
        cwd=launch, capture_output=True, text=True, timeout=240, env={**os.environ, "NXF_ANSI_LOG": "false"})
    assert result.returncode == 0, result.stdout + result.stderr
    jobs = {}
    with trace.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            assert row["status"] == "COMPLETED", row
            jobs.setdefault(row["name"].split(" ")[0].split(":")[-1], []).append(row)
    return jobs, results


def published(results):
    return {str(p.relative_to(results)): p.read_bytes() for p in sorted(results.rglob("*")) if p.is_file()}


def astral_threads(row):
    script = (Path(row["workdir"]) / ".command.sh").read_text()
    return int(script.split("astral-pro3 -t ")[1].split()[0])


@pytest.mark.parametrize("route", ["outgroup", "reference"])
def test_fast_astral_route_has_fewer_smaller_jobs_and_the_same_tree(tmp_path, route):
    inputs = write_inputs(tmp_path / "inputs")
    default, default_results = run(tmp_path, "default", inputs, route, fast=False)
    fast, fast_results = run(tmp_path, "fast", inputs, route, fast=True)

    # Fifteen families in shards of 8 numbers make two bundles either way.
    assert len(default["BUNDLE_SPECIESRAX_INPUTS"]) == len(fast["BUNDLE_SPECIESRAX_INPUTS"]) == 2
    assert ASTRAL_JOBS <= set(default) and not FAST_JOBS & set(default)
    assert FAST_JOBS <= set(fast) and not ASTRAL_JOBS & set(fast)
    # Four jobs after bundling become three (bundles, ASTRAL, prepare-and-root).
    assert len(fast) == len(default) - 1

    # ASTRAL runs as many threads as ASTRAL_PRO3 gets CPUs (36) either way; the small input
    # reserves 4 CPUs instead of 36. If process_high changes, conf/modules.config must follow.
    astral, = default["ASTRAL_PRO3"]
    sized, = fast["ASTRAL_PRO3_SIZED"]
    assert (int(astral["cpus"]), astral_threads(astral)) == (36, 36)
    assert (int(sized["cpus"]), astral_threads(sized)) == (4, int(astral["cpus"]))
    root, = fast["PREPARE_AND_ROOT_ASTRAL_TREE"]
    assert int(root["cpus"]) == int(default["ROOT_ASTRAL_TREE"][0]["cpus"]) == 1

    # Same published files, byte for byte, including ASTRAL's log of its thread count.
    files = published(default_results)
    assert set(files) == {f"species_trees/astral-pro3/{name}" for name in (
        "astral_quartets.newick", "astral.log", "inferred_species_tree.newick", "species_tree_root_qc.tsv")}
    assert published(fast_results) == files
    assert b"#Threads: 36" in files["species_trees/astral-pro3/astral.log"]
    rooted = files["species_trees/astral-pro3/inferred_species_tree.newick"].decode()
    assert rooted.startswith("[rooted by ") and "[prepared supplied=no species=A B C D]" in rooted


def test_fast_astral_request_grows_with_the_input(tmp_path):
    # About 9 MB of gene trees: one CPU per 2 MB rounds up to 5, still 36 threads.
    inputs = write_inputs(tmp_path / "inputs", padding=9 * 1024 * 1024)
    fast, _ = run(tmp_path, "fast", inputs, "outgroup", fast=True)
    sized, = fast["ASTRAL_PRO3_SIZED"]
    archives = sum(p.stat().st_size for p in Path(sized["workdir"]).glob("speciesrax_inputs_*.tar"))
    assert int(sized["cpus"]) == min(36, max(4, math.ceil(archives / 2 ** 21))) == 5
    assert astral_threads(sized) == 36


@pytest.mark.parametrize("route", ["speciesrax", "supplied"])
def test_fast_setting_leaves_other_routes_unchanged(tmp_path, route):
    inputs = write_inputs(tmp_path / "inputs")
    default, default_results = run(tmp_path, "default", inputs, route, fast=False)
    fast, fast_results = run(tmp_path, "fast", inputs, route, fast=True)
    expected = {"BUNDLE_SPECIESRAX_INPUTS", "SPECIESRAX"} if route == "speciesrax" else {"VALIDATE_DATED_TREE"}
    assert set(default) == set(fast) == expected

    def requests(jobs):
        return {name: sorted(row["cpus"] for row in rows) for name, rows in jobs.items()}
    assert requests(default) == requests(fast)
    files = published(default_results)
    assert files and published(fast_results) == files
