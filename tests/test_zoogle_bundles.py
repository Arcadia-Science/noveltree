"""Route Zoogle scoring through bundled and single-family jobs.

A stand-in Rscript replaces the scoring image, so these tests need Nextflow but
no containers. Real scoring in bundles is checked in test_family_jobs.py.
"""
import csv
import os
import subprocess
from datetime import datetime

from container_helpers import INTEGRATION

REQUIRED = ["phylo-corrected-data/{}_phylo_corr_dat.tsv", "protein-dist-mats/{}_protein_dists.tsv",
            "protein-phylo-dist-mats/{}_phylo_dists.tsv", "centroid-dists/{}_centroid_dists.tsv",
            "centroid-summary-tables/{}_centroid_summary_table.tsv"]
SMALL = ["famA", "famB", "famC", "famD", "famE"]


def manifest(tmp_path, families):
    rows = ["family\tproteins\ttree\tprops\torthologs\tparalogs"]
    for og, proteins in families:
        names = [f"{og}_dated.newick", f"{og}_summary_statistics.csv", f"{og}_orthologs.tsv.gz",
                 f"{og}_paralogs.tsv.gz"]
        for name in names:
            (tmp_path / name).write_text(og)
        rows.append("\t".join([og, str(proteins), *(str(tmp_path / name) for name in names)]))
    path = tmp_path / "families.tsv"
    path.write_text("\n".join(rows) + "\n")
    return path


def score(tmp_path, launch, results, families, *args, fail_in_bundle="", seconds=0):
    launch.mkdir(exist_ok=True)
    config = launch / "fake.config"
    config.write_text(f"""
        docker.enabled = false
        process.container = null
        process.maxRetries = 1
        env.PATH = "{INTEGRATION / 'fake_zoogle'}:$PATH"
        env.FAIL_IN_BUNDLE = '{fail_in_bundle}'
        env.FAKE_SCORING_SECONDS = '{seconds}'
        executor.cpus = 8
        executor.memory = '1 TB'
        params.max_cpus = 1
        params.max_memory = '256 GB'
        params.publish_dir_mode = 'copy'
        trace.fields = 'name,tag,status,exit,start,complete'
        trace.raw = true
    """)
    trace = launch / "trace.tsv"
    result = subprocess.run(
        ["nextflow", "run", str(INTEGRATION / "zoogle_bundles.nf"), "-c", str(config), "-ansi-log", "false",
         "--family_manifest", str(manifest(tmp_path, families)), "--outdir", str(results),
         "-work-dir", str(launch / "work"), "-with-trace", str(trace), *args],
        cwd=launch, capture_output=True, text=True, timeout=240, env={**os.environ, "NXF_ANSI_LOG": "false"})
    assert result.returncode == 0, result.stdout + result.stderr
    if not trace.exists():
        return []
    with trace.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def jobs(rows, process):
    return sorted(row["tag"] for row in rows if row["name"].split(" ")[0].endswith(f":{process}")
                  or row["name"].split(" ")[0] == process)


def stored(results, og):
    return all((results / "zoogle" / pattern.format(og)).read_text() == f"{og}\n" for pattern in REQUIRED)


def test_default_scores_each_family_alone(tmp_path):
    results = tmp_path / "results"
    rows = score(tmp_path, tmp_path / "default", results, [(og, 20) for og in SMALL])
    assert jobs(rows, "ZOOGLE_ANALYSIS") == SMALL
    assert jobs(rows, "ZOOGLE_ANALYSIS_BUNDLE") == []
    assert all(stored(results, og) for og in SMALL)


def test_bundles_by_memory_tier_and_rescore_failures_alone(tmp_path):
    results = tmp_path / "results"
    families = [(og, 20) for og in SMALL] + [("famMid", 800), ("famBig", 5000)]
    rows = score(tmp_path, tmp_path / "bundled", results, families, "--zoogle_bundle_size", "2",
                 fail_in_bundle="famC")
    bundles = jobs(rows, "ZOOGLE_ANALYSIS_BUNDLE")
    # Five small families in one memory tier make bundles of 2, 2 and 1; the 800-protein
    # family is alone in its tier; the 5,000-protein family is above the bundling limit.
    assert len(bundles) == 4
    assert sorted(int(tag.split("+")[1]) + 1 for tag in bundles) == [1, 1, 2, 2]
    assert jobs(rows, "ZOOGLE_ANALYSIS") == ["famBig", "famC"]
    assert all(row["status"] == "COMPLETED" for row in rows)
    # famC's partial output from the bundle was removed; the single job wrote the real one.
    assert all(stored(results, og) for og, _ in families)

    # A plain relaunch into the same results folder scores nothing again.
    again = score(tmp_path, tmp_path / "relaunch", results, families, "--zoogle_bundle_size", "2")
    assert jobs(again, "ZOOGLE_ANALYSIS") == [] and jobs(again, "ZOOGLE_ANALYSIS_BUNDLE") == []

    # Only a family with a missing output is scored again.
    (results / "zoogle" / REQUIRED[1].format("famA")).unlink()
    partial = score(tmp_path, tmp_path / "partial", results, families, "--zoogle_bundle_size", "2")
    assert jobs(partial, "ZOOGLE_ANALYSIS_BUNDLE") == ["famA+0"]
    assert jobs(partial, "ZOOGLE_ANALYSIS") == []


def test_scoring_without_relationship_tables(tmp_path):
    """Without a reference species no relationship tables are staged, alone or in bundles."""
    results = tmp_path / "results"
    families = [(og, 20) for og in SMALL[:3]] + [("famBig", 5000)]
    rows = score(tmp_path, tmp_path / "bare", results, families, "--zoogle_bundle_size", "2",
                 "--without_relationships")
    assert jobs(rows, "ZOOGLE_ANALYSIS") == ["famBig"] and len(jobs(rows, "ZOOGLE_ANALYSIS_BUNDLE")) == 2
    assert all(stored(results, og) for og, _ in families)
    staged = [p.name for p in (tmp_path / "bare/work").rglob("*") if p.name.endswith(("_orthologs.tsv.gz", "_paralogs.tsv.gz"))]
    assert staged == []


def test_max_forks_limits_concurrent_scoring(tmp_path):
    rows = score(tmp_path, tmp_path / "capped", tmp_path / "results", [(og, 20) for og in SMALL[:3]],
                 "--zoogle_max_forks", "1", seconds=2)
    spans = sorted((int(row["start"]), int(row["complete"])) for row in rows)
    assert len(spans) == 3
    assert all(earlier[1] <= later[0] for earlier, later in zip(spans, spans[1:]))
