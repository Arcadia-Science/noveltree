"""Separate runs with a full record (--run_id).

These tests launch the real main.nf with -preview, which builds the whole workflow
and runs the start and completion handlers without running any task. They need
Nextflow but no containers.
"""
import json
import os
import re
import subprocess
import threading
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RECORD = "pipeline_info/run_record.json"
OWNER = "pipeline_info/run_id.txt"
SECRETS = ["s3cr3t-hook-value", "AKIAABCDEFGHIJKLMNOP", "s3cr3t-key-value"]


def launch(cwd, *args, label="run", profile="test"):
    """Preview main.nf from `cwd`; return the finished process."""
    cwd.mkdir(parents=True, exist_ok=True)
    return subprocess.run(
        ["nextflow", "-log", str(cwd / f"{label}.log"), "run", str(REPO / "main.nf"),
         "-profile", profile, "-preview", "-ansi-log", "false",
         # Skip the nf-core institutional configs, which are fetched over the network.
         "--custom_config_base", str(cwd / "no-nf-core-configs"), *args],
        cwd=cwd, capture_output=True, text=True, timeout=300,
        env={**os.environ, "NXF_ANSI_LOG": "false", "NXF_DISABLE_CHECK_LATEST": "true"})


def ok(result):
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def refused(result, message):
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert message in output, output


def record(results):
    return json.loads((results / RECORD).read_text())


def test_record_is_written_and_complete(tmp_path):
    (tmp_path / "secret.config").write_text(
        "aws.accessKey = 'AKIAABCDEFGHIJKLMNOP'\naws.secretKey = 's3cr3t-key-value'\n"
        "podman.registry = 'registry.example.com'\n")
    ok(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", "-c", "secret.config",
              "--hook_url", "https://hooks.example.com/services/s3cr3t-hook-value", profile="test,podman"))
    results = tmp_path / "runs/r1/results"
    assert (tmp_path / "runs/r1/work").is_dir()
    assert (results / OWNER).read_text() == "r1\n"
    text = (results / RECORD).read_text()
    for secret in SECRETS:
        assert secret not in text
    rec = json.loads(text)

    assert rec["run_id"] == "r1" and rec["run_root"] == "runs" and rec["status"] == "succeeded"
    assert rec["results"] == str(results) and rec["work_dir"] == str(tmp_path / "runs/r1/work")
    launch_ = rec["launch"]
    assert re.fullmatch(r"[0-9a-f-]{36}", launch_["session_id"])
    assert launch_["profile"] == "test,podman" and launch_["resume"] is False
    assert "--run_id r1" in launch_["command_line"] and "[REDACTED]" in launch_["command_line"]
    assert launch_["started"] and launch_["finished"] and launch_["success"] is True
    assert launch_["exit_status"] == 0 and launch_["tasks"]["failed"] == 0

    pipeline = rec["pipeline"]
    assert pipeline["name"] == "Arcadia-Science/noveltree" and pipeline["version"]
    assert re.fullmatch(r"[0-9a-f]{40}", pipeline["commit"]) and pipeline["dirty"] in (True, False)
    assert rec["nextflow"]["version"] and rec["nextflow"]["build"]
    assert rec["java"]["version"] and rec["os"]["name"]
    assert isinstance(rec["plugins"], list)

    assert rec["params"]["run_id"] == "r1" and rec["params"]["outdir"] == "runs/r1/results"
    assert rec["params"]["hook_url"] == "[REDACTED]"
    assert {"nextflow.config", "secret.config"} <= {Path(f["path"]).name for f in rec["config_files"]}
    assert all(re.fullmatch(r"[0-9a-f]{64}", f["sha256"]) for f in rec["config_files"])
    config = rec["config"]
    assert "workDir = 'runs/r1/work'" in config and "secretKey = '[REDACTED]'" in config
    assert "check_max(" in config  # closures are shown as their source text

    containers = rec["containers"]
    assert containers["engine"] == "podman"
    assert len(containers["processes"]) == 31 and all(entry["image"] for entry in containers["processes"])
    by_process = {entry["process"].split(":")[-1]: entry for entry in containers["processes"]}
    assert by_process["ORTHOFINDER_PREP_ALL"] == {
        "process": "NOVELTREE:INFER_ORTHOGROUPS:ORTHOFINDER_PREP_ALL",
        "image": "registry.example.com/arcadiascience/orthofinder_2.5.4:1.0.0", "pinned": False}
    assert by_process["ASTRAL_PRO3"]["image"].startswith("quay.io/biocontainers/aster@sha256:")
    assert by_process["ASTRAL_PRO3"]["pinned"] is True
    # ALIGN_FAMILY's image follows its fixed aligner input.
    assert by_process["NT_MAGUS_EMMA"]["image"].startswith("docker.io/arcadiascience/family_alignment@sha256:")
    assert by_process["MAFFT_TIER1"]["image"].startswith("docker.io/arcadiascience/family_alignment_small@sha256:")

    assert [entry["status"] for entry in rec["launches"]] == ["succeeded"]
    assert rec["launches"][0]["session_id"] == launch_["session_id"]


def test_other_run_cannot_write_into_owned_results(tmp_path):
    ok(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", label="r1"))
    results = tmp_path / "runs/r1/results"
    before = (results / RECORD).read_text()
    refused(launch(tmp_path, "--run_id", "r2", "--outdir", str(results), "-w", "work-r2", label="r2"),
            "belongs to run 'r1'")
    assert (results / RECORD).read_text() == before
    assert (results / OWNER).read_text() == "r1\n"
    # Results from a run without a run ID are never adopted either.
    ok(launch(tmp_path, "--outdir", "plain", "-w", "work-plain", label="plain"))
    refused(launch(tmp_path, "--run_id", "r3", "--outdir", "plain", label="r3"), "from a run without a run ID")
    assert not (tmp_path / "plain" / OWNER).exists()


def test_same_run_relaunches_and_resumes(tmp_path):
    ok(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", label="first"))
    results = tmp_path / "runs/r1/results"
    first = record(results)["launch"]["session_id"]
    ok(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", label="plain-relaunch"))
    ok(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", "-resume", first, label="resume"))
    rec = record(results)
    assert [(entry["resume"], entry["status"]) for entry in rec["launches"]] == [
        (False, "succeeded"), (False, "succeeded"), (True, "succeeded")]
    assert rec["launches"][2]["session_id"] == first and rec["launch"]["resume"] is True
    # A different run may not resume this run's session.
    refused(launch(tmp_path, "--run_id", "r2", "--run_root", "runs", "-resume", first, label="other"),
            "not a launch of run 'r2'")


def test_run_root_refuses_other_locations(tmp_path):
    refused(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", "--outdir", "elsewhere", label="outdir"),
            "Leave out --outdir")
    refused(launch(tmp_path, "--run_id", "r1", "--run_root", "runs", "-w", "elsewhere", label="workdir"),
            "Leave out -work-dir")
    refused(launch(tmp_path, "--run_id", "../r1", "--run_root", "runs", label="badid"), "run_id")
    refused(launch(tmp_path, "--run_root", "runs", label="noid"), "--run_root needs --run_id")
    # Refused launches leave no claim and no record.
    assert not list(tmp_path.rglob("run_id.txt")) and not list(tmp_path.rglob("run_record.json"))


def test_runs_started_together_never_share_files(tmp_path):
    def together(*argument_lists):
        results = [None] * len(argument_lists)

        def start(index, arguments):
            results[index] = launch(tmp_path, *arguments, label=f"together-{index}")

        threads = [threading.Thread(target=start, args=item) for item in enumerate(argument_lists)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join()
        return results

    # Own run IDs under one run root: separate results and work folders.
    for result in together(["--run_id", "a", "--run_root", "runs"], ["--run_id", "b", "--run_root", "runs"]):
        ok(result)
    for run in ["a", "b"]:
        rec = record(tmp_path / "runs" / run / "results")
        assert rec["run_id"] == run and rec["work_dir"] == str(tmp_path / "runs" / run / "work")
    # Two run IDs aimed at one results folder: exactly one proceeds.
    shared = tmp_path / "shared"
    outcomes = together(["--run_id", "c", "--outdir", str(shared), "-w", "work-c"],
                        ["--run_id", "d", "--outdir", str(shared), "-w", "work-d"])
    assert sorted(result.returncode == 0 for result in outcomes) == [False, True], \
        [result.stdout + result.stderr for result in outcomes]
    winner, loser = ("c", "d") if outcomes[0].returncode == 0 else ("d", "c")
    refused(outcomes[0 if winner == "d" else 1], f"belongs to run '{winner}'")
    assert (shared / OWNER).read_text() == f"{winner}\n"
    assert record(shared)["run_id"] == winner and len(record(shared)["launches"]) == 1
    # The refused launch's own reports carry its run ID, so they never replace the winner's.
    reports = [path.name for path in (shared / "pipeline_info").glob("execution_trace_*")]
    assert any(name.endswith(f"_{winner}.txt") for name in reports)
    assert all(name.endswith(f"_{winner}.txt") or name.endswith(f"_{loser}.txt") for name in reports)


def test_unset_run_id_changes_nothing(tmp_path):
    ok(launch(tmp_path, "--outdir", "out", "-w", "work", label="plain"))
    names = {path.name for path in (tmp_path / "out/pipeline_info").iterdir()}
    assert names and all(re.match(r"(execution_(trace|report|timeline)|pipeline_dag)_", name) for name in names)
    assert not any((tmp_path / "out").rglob("run_*"))
    config = subprocess.run(["nextflow", "config", str(REPO), "-profile", "test"], cwd=tmp_path,
                            capture_output=True, text=True, timeout=120,
                            env={**os.environ, "NXF_DISABLE_CHECK_LATEST": "true"})
    assert config.returncode == 0, config.stderr
    assert "workDir" not in config.stdout and "outdir = 'tests/results'" in config.stdout
