"""Unit tests for storage_requests.py. Run with: python -m pytest tools/storage-requests"""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import storage_requests as sr  # noqa: E402

WORK = "s3://bucket/run/work/ab/cdef"
OUT = "s3://bucket/run/results"


def wrapper(name, inputs, outputs, env=False, target=WORK):
    """The parts of an AWS Batch .command.run that the estimator reads."""
    lines = ["#!/bin/bash", "### ---", f"### name: '{name}'", "### outputs:"]
    lines += [f"### - '{o}'" for o in outputs]
    lines += ["### ...", "set -e",
              "printf -- $exit_status | nxf_s3_upload - " + WORK + "/.exitcode || true",
              f"    /usr/bin/aws --region us-west-1 s3 cp --recursive --only-show-errors {WORK[:-8]}/tmp/aa/bb/bin $PWD/nextflow-bin",
              "nxf_stage() {", "    downloads=(true)"]
    lines += [f'    downloads+=("nxf_s3_download {WORK}/{f} {f}")' for f in [".command.sh", ".command.run", *inputs]]
    lines += ["}", "nxf_unstage_outputs() {",
              f"""        uploads+=("nxf_s3_upload '$name' {target}")""", "}",
              "nxf_unstage_controls() {",
              f"    nxf_s3_upload .command.out {WORK} || true",
              f"    nxf_s3_upload .command.err {WORK} || true",
              f"    nxf_s3_upload .command.trace {WORK} || true"]
    if env:
        lines.append(f"    nxf_s3_upload .command.env {WORK} || true")
    lines.append("}")
    return "\n".join(lines) + "\n"


def listing(keys):
    return "".join(f"2026-12-21 04:55:27 {size:>10} {key}\n" for key, size in keys)


TRACE_HEADER = "task_id\thash\tnative_id\tprocess\ttag\tname\tstatus\texit\n"


def trace_row(i, process, status="COMPLETED"):
    return f"{i}\taa/bb\tjob{i}\tNOVELTREE:X:{process}\tOG{i:07d}\tNOVELTREE:X:{process} (OG{i:07d})\t{status}\t0\n"


@pytest.fixture
def run(tmp_path):
    samples = tmp_path / "samples"
    samples.mkdir()
    (samples / "01_ALIGN.command.run").write_text(
        wrapper("NOVELTREE:X:MAFFT_TIER1 (OG0000001)", ["OG0000001.fa"], ["aln/OG0000001.fa", "props/OG0000001.csv"],
                env=True))
    (samples / "01_ALIGN.ls").write_text(listing([
        ("run/work/ab/cdef/", 0), ("run/work/ab/cdef/.command.run", 10), ("run/work/ab/cdef/.command.env", 5),
        ("run/work/ab/cdef/.exitcode", 1), ("run/work/ab/cdef/aln/OG0000001.fa", 9),
        ("run/work/ab/cdef/props/OG0000001.csv", 9)]))
    (samples / "02_DATE.command.run").write_text(
        wrapper("NOVELTREE:X:DATE_TREES (OG0000001)", ["OG0000001.nwk", "tree.nwk"], ["OG0000001_dated.nwk"],
                target=OUT + "/trees/dated"))
    trace = tmp_path / "trace.tsv"
    trace.write_text(TRACE_HEADER + trace_row(1, "MAFFT_TIER1") + trace_row(2, "MAFFT_TIER1")
                     + trace_row(3, "MAFFT_TIER1", "FAILED") + trace_row(4, "MAFFT_TIER1", "ABORTED")
                     + trace_row(5, "DATE_TREES") + trace_row(6, "DATE_TREES", "CACHED")
                     + trace_row(7, "UNSAMPLED"))
    results = tmp_path / "results.ls"
    results.write_text(listing([
        ("run/results/", 0), ("run/results/aln/", 0),
        ("run/results/aln/OG0000001.fa", 100), ("run/results/props/OG0000001.csv", 50),
        ("run/results/aln/OG0000002.fa", 100), ("run/results/trees/dated/OG0000001_dated.nwk", 30),
        ("run/results/pipeline_info/execution_trace.txt", 999)]))
    return trace, results, samples


def test_parse_wrapper_reads_staging_outputs_and_targets():
    info = sr.parse_wrapper(wrapper("NOVELTREE:A:MAFFT_TIER1 (OG1)", ["a.fa", "b.map"], ["x", "y", "z"], env=True))
    assert info == {"process": "MAFFT_TIER1", "staged": 4, "patterns": 3, "env": True, "trace": True, "bin": True,
                    "store_dir": None}
    stored = sr.parse_wrapper(wrapper("P (1)", [], ["x"], target=OUT + "/stored"))
    assert stored["store_dir"] == OUT + "/stored" and stored["staged"] == 2 and not stored["env"]
    with pytest.raises(ValueError):
        sr.parse_wrapper("#!/bin/bash\necho hi\n")


def test_written_objects_skips_markers_and_control_files(run):
    _, _, samples = run
    assert sr.written_objects((samples / "01_ALIGN.ls").read_text()) == 2


def test_tasks_from_trace_and_log(tmp_path, run):
    trace, _, _ = run
    tasks, source = sr.read_tasks(trace)
    assert source == "trace"
    assert tasks["MAFFT_TIER1"] == {"COMPLETED": 2, "FAILED": 1, "ABORTED": 1}
    log = tmp_path / "nextflow.log"
    log.write_text("Dec-21 INFO nextflow.Session - [a4/67bb51] Submitted process > NOVELTREE:X:MAFFT_TIER1 (OG1)\n"
                   "Dec-21 INFO nextflow.Session - [b5/0a1b2c] Re-submitted process > NOVELTREE:X:MAFFT_TIER1 (OG1)\n"
                   "Dec-21 INFO nextflow.processor.TaskProcessor - [a4/67bb51] Cached process > NOVELTREE:X:TREES (OG1)\n"
                   "Dec-21 INFO nextflow.processor.TaskProcessor - [skipping] Stored process > NOVELTREE:X:DATE (OG1)\n")
    tasks, source = sr.read_tasks(log)
    assert source == "log"
    assert tasks == {"MAFFT_TIER1": {"COMPLETED": 2}, "TREES": {"CACHED": 1}, "DATE": {"CACHED": 1}}


def test_estimate_counts_each_step(run):
    trace, results, samples = run
    tasks, _ = sr.read_tasks(trace)
    profiles = sr.read_profiles(samples)
    est = sr.estimate(tasks, sr.read_listing(results), profiles, bin_objects=10)
    w, d = est["worker"], est["driver"]
    # MAFFT_TIER1: 3 ran (failures run too); DATE_TREES: 1; UNSAMPLED: 1 with the default profile.
    assert est["tasks_ran"] == 5 and est["tasks_aborted"] == 1 and est["tasks_cached"] == 1
    assert w["bin scripts"] == {"LIST": 5, "GET": 50}
    # Staged files per task: MAFFT 3 (2 control + 1 input), DATE 4, default 3.
    assert w["input staging"] == {"LIST": 3 * 3 + 4 + 3, "HEAD": 16, "GET": 16}
    # Objects written: MAFFT 2 each (sampled), DATE none (storeDir), default 1.
    assert w["outputs to work folder"] == {"PUT": 3 * 2 + 1}
    assert w["outputs to storeDir"] == {"PUT": 1}
    # .command.out/.err/.trace + .exitcode, and .command.env for MAFFT.
    assert w["control files (.command.out/err/trace/env, .exitcode)"] == {"PUT": 3 * 5 + 4 + 4}
    assert d["task setup (work folder, .command.sh, .command.run)"] == {"LIST": 6, "PUT": 18}
    assert d["completion checks (.exitcode, .command.trace/env, outputs)"] == {"GET": 3 * 3 + 2 + 2,
                                                                               "LIST": 3 * 2 + 1 + 1}
    assert d["storeDir checks"] == {"LIST": 2 * 2}
    assert d["cache checks on resume"] == {"GET": 1, "LIST": 1}
    # Published: three files outside the storeDir and pipeline_info.
    assert est["published_files"] == 3 and est["published_bytes"] == 250
    assert est["stored_files"] == 1 and est["folder_markers"] == 2
    assert d["publishDir copies"] == {"LIST": 6, "HEAD": 3, "COPY": 3}
    # Folder markers: (OG1, aln), (OG1, props), (OG2, aln).
    assert d["publishDir folder markers"] == {"PUT": 3}
    assert est["unsampled_processes"] == ["UNSAMPLED"]
    assert est["worker_total"] == sum(sum(v.values()) for v in w.values())


def test_scenarios_change_only_task_staging_and_processes(run):
    trace, results, samples = run
    tasks, _ = sr.read_tasks(trace)
    profiles = sr.read_profiles(samples)
    objects = sr.read_listing(results)
    today, helpers, client = (sr.estimate(tasks, objects, profiles, 10, s) for s in sr.SCENARIOS)
    assert helpers["worker"]["input staging"] == {"HEAD": 16, "GET": 16}
    assert client["worker"]["input staging"] == {"GET": 16}
    assert today["driver"] == helpers["driver"] == client["driver"]
    assert today["worker_total"] - helpers["worker_total"] == 16
    # AWS CLI processes: each staged file costs two today (ls, cp) and one with the helpers.
    assert today["cli_processes"] - helpers["cli_processes"] == 16
    assert client["cli_processes"] == 5 * 5  # job command 2, .command.begin, bin, one client


def test_main_writes_report_and_json(tmp_path, run, capsys):
    trace, results, samples = run
    report, numbers = tmp_path / "r.md", tmp_path / "r.json"
    assert sr.main([str(trace), "--listing", str(results), "--wrappers", str(samples), "--bin-objects", "10",
                    "--report", str(report), "--json", str(numbers)]) == 0
    text = report.read_text()
    assert "| Task | bin scripts | 5 | 0 | 50 | 0 | 0 | 55 |" in text
    assert "With --aws_transfer_helpers" in text and "UNSAMPLED" in text
    assert json.loads(numbers.read_text())["today"]["published_files"] == 3
    assert capsys.readouterr().out == text
