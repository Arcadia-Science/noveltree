"""Unit tests for noveltree-run's decisions, with AWS replaced by an in-memory
fake. Run with: python -m pytest infra/launcher"""

import datetime as dt
import importlib.machinery
import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

_path = Path(__file__).parent / "noveltree-run"
_loader = importlib.machinery.SourceFileLoader("noveltree_run", str(_path))
_spec = importlib.util.spec_from_loader("noveltree_run", _loader)
nr = importlib.util.module_from_spec(_spec)
_loader.exec_module(nr)

T0 = dt.datetime(2026, 12, 21, 12, 0, tzinfo=dt.timezone.utc)
RUN = "six-species-test-1"
SESSION = "0f6b1c2e-1234-4abc-9def-0123456789ab"


class FakeAws:
    """Batch, the tagging index and S3, in memory."""

    def __init__(self):
        self.objects = {}
        self.jobs = {}  # job_id -> dict(jobId, jobName, status, queue, tags, createdAt, env)
        self.submitted = []
        self.terminated = []
        self.lost_claims = set()  # keys whose conditional put loses a race
        self.hidden_from_tag_index = set()  # job ids the tag index has not caught up with
        self.on_terminate = None
        self._n = 0

    # Batch
    def list_jobs_by_name(self, queue, name):
        return [dict(j) for j in self.jobs.values() if j["queue"] == queue and j["jobName"] == name]

    def submit_job(self, name, queue, definition, environment, tags):
        self._n += 1
        job_id = f"job-{self._n}"
        self.jobs[job_id] = {"jobId": job_id, "jobName": name, "status": "SUBMITTED", "queue": queue,
                             "tags": dict(tags), "createdAt": self._n, "env": dict(environment),
                             "definition": definition}
        self.submitted.append(job_id)
        return job_id

    def add_task(self, status, run_id=RUN):
        self._n += 1
        job_id = f"task-{self._n}"
        self.jobs[job_id] = {"jobId": job_id, "jobName": "NOVELTREE_X", "status": status, "queue": "noveltree_weeping_willow",
                             "tags": {"RunId": run_id, "Project": "noveltree"}, "createdAt": self._n}
        return job_id

    def describe_jobs(self, job_ids):
        return [dict(self.jobs[i]) for i in job_ids if i in self.jobs]

    def terminate_job(self, job_id, reason):
        self.terminated.append(job_id)
        self.jobs[job_id]["status"] = "FAILED"
        if self.on_terminate:
            self.on_terminate(job_id)

    def jobs_tagged(self, key, value):
        return [(j["jobId"], dict(j["tags"])) for j in self.jobs.values()
                if j["tags"].get(key) == value and j["jobId"] not in self.hidden_from_tag_index]

    # S3
    def get(self, key):
        return self.objects.get(key)

    def put(self, key, body, if_absent=False):
        if if_absent and (key in self.objects or key in self.lost_claims):
            return False
        self.objects[key] = body
        return True

    def list_names(self, prefix):
        names = set()
        for k in self.objects:
            if k.startswith(prefix):
                names.add(k[len(prefix):].split("/", 1)[0])
        return sorted(names)


class Clock:
    def __init__(self, t=T0):
        self.t = t

    def __call__(self):
        return self.t

    def sleep(self, seconds):
        self.t += dt.timedelta(seconds=seconds)


@pytest.fixture
def env(tmp_path):
    aws = FakeAws()
    clock = Clock()
    lines = []
    runs = nr.Runs(aws, "arcadia-noveltree", out=lines.append, clock=clock, sleep=clock.sleep)
    params = tmp_path / "params.yaml"
    params.write_text("input: s3://arcadia-noveltree/bench/inputs/six-species/samplesheet.csv\n")
    return aws, runs, clock, params, lines


def launch(runs, params, run_id=RUN, queue="noveltree_weeping_willow_ondemand"):
    return runs.launch(run_id, "v2.1.0", str(params), queue, "noveltree-driver",
                       "Arcadia-Science/noveltree", "arcadia")


def set_driver(aws, job_id, status):
    aws.jobs[job_id]["status"] = status


# ------------------------------------------------------------------ launch


def test_launch_submits_one_driver_with_run_layout(env):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    assert aws.submitted == [job]
    j = aws.jobs[job]
    assert j["jobName"] == f"nt-driver-{RUN}"
    assert j["queue"] == "noveltree_weeping_willow_ondemand"
    assert j["env"]["RUN_PREFIX"] == f"s3://arcadia-noveltree/runs/{RUN}"
    assert j["env"]["MODE"] == "launch" and j["env"]["SESSION_ID"] == ""
    assert j["env"]["REVISION"] == "v2.1.0"
    assert j["tags"] == {"RunId": RUN, "Project": "noveltree", "Pipeline": "noveltree", "Role": "driver"}
    assert aws.objects[f"runs/{RUN}/record/params.yaml"] == params.read_bytes()
    rec = json.loads(aws.objects[f"runs/{RUN}/record/launch.json"])
    assert rec["revision"] == "v2.1.0" and rec["queue"] == "noveltree_weeping_willow_ondemand"


@pytest.mark.parametrize("status", nr.ACTIVE)
def test_duplicate_launch_while_driver_active_gives_one_run(env, status):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    set_driver(aws, job, status)
    with pytest.raises(nr.Refused, match="already has driver"):
        launch(runs, params)
    assert aws.submitted == [job]


@pytest.mark.parametrize("status", nr.TERMINAL)
def test_launch_again_after_driver_stopped_points_to_recover(env, status):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    set_driver(aws, job, status)
    with pytest.raises(nr.Refused, match="already launched"):
        launch(runs, params)
    assert aws.submitted == [job]


def test_simultaneous_launch_that_loses_the_claim_starts_nothing(env):
    aws, runs, _, params, _ = env
    aws.lost_claims.add(f"runs/{RUN}/record/launch.json")
    with pytest.raises(nr.Refused, match="already launched"):
        launch(runs, params)
    assert aws.submitted == []
    assert f"runs/{RUN}/record/params.yaml" not in aws.objects


@pytest.mark.parametrize("bad", ["", "has space", "../escape", "a/b", "-leading", "x" * 101])
def test_launch_rejects_bad_run_ids(env, bad):
    aws, runs, _, params, _ = env
    with pytest.raises(nr.Refused, match="run ID"):
        launch(runs, params, run_id=bad)
    assert aws.submitted == [] and aws.objects == {}


# ------------------------------------------------------------------ status


def test_status_reports_latest_driver_and_task_counts(env):
    aws, runs, _, params, lines = env
    first = launch(runs, params)
    set_driver(aws, first, "RUNNING")
    for s in ["RUNNING", "RUNNING", "RUNNABLE", "SUCCEEDED", "FAILED"]:
        aws.add_task(s)
    aws.add_task("RUNNING", run_id="some-other-run")
    result = runs.status(RUN)
    assert result["driver"] == {"job_id": first, "status": "RUNNING"}
    assert result["driver_attempts"] == 1
    assert result["tasks"] == {"RUNNING": 2, "RUNNABLE": 1, "SUCCEEDED": 1, "FAILED": 1}
    assert lines[-1] == "tasks: RUNNABLE 1, RUNNING 2, SUCCEEDED 1, FAILED 1"


def test_status_of_unknown_run_is_refused(env):
    _, runs, _, _, _ = env
    with pytest.raises(nr.Refused, match="no run"):
        runs.status("never-launched")


# ------------------------------------------------------------------ recover


@pytest.mark.parametrize("status", nr.ACTIVE)
def test_recover_refuses_while_old_driver_is_not_stopped(env, status):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    set_driver(aws, job, status)
    with pytest.raises(nr.Refused, match="recover only after it has stopped"):
        runs.recover(RUN)
    assert aws.submitted == [job]


def test_recover_after_crash_resumes_same_session_and_folders(env):
    aws, runs, _, params, _ = env
    old = launch(runs, params)
    set_driver(aws, old, "FAILED")
    aws.objects[f"runs/{RUN}/cache/{SESSION}/db/000001.log"] = b""
    new = runs.recover(RUN)
    assert aws.submitted == [old, new]
    j = aws.jobs[new]
    assert j["jobName"] == f"nt-driver-{RUN}" and j["queue"] == aws.jobs[old]["queue"]
    assert j["env"]["MODE"] == "recover" and j["env"]["SESSION_ID"] == SESSION
    assert j["env"]["RUN_PREFIX"] == aws.jobs[old]["env"]["RUN_PREFIX"]
    claim = json.loads(aws.objects[f"runs/{RUN}/record/recover-1.json"])
    assert claim["after_driver"] == old and claim["session_id"] == SESSION


def test_second_recover_while_first_replacement_runs_is_refused(env):
    aws, runs, _, params, _ = env
    old = launch(runs, params)
    set_driver(aws, old, "FAILED")
    new = runs.recover(RUN)
    with pytest.raises(nr.Refused, match="recover only after it has stopped"):
        runs.recover(RUN)
    assert aws.submitted == [old, new]


def test_recover_numbers_attempts_and_loses_race_cleanly(env):
    aws, runs, _, params, _ = env
    old = launch(runs, params)
    set_driver(aws, old, "FAILED")
    first = runs.recover(RUN)
    set_driver(aws, first, "FAILED")
    aws.lost_claims.add(f"runs/{RUN}/record/recover-2.json")
    with pytest.raises(nr.Refused, match="same time"):
        runs.recover(RUN)
    assert aws.submitted == [old, first]


def test_recover_refuses_after_success(env):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    set_driver(aws, job, "SUCCEEDED")
    with pytest.raises(nr.Refused, match="finished successfully"):
        runs.recover(RUN)


def test_recover_without_any_batch_record_waits_for_grace_period(env):
    aws, runs, clock, params, _ = env
    job = launch(runs, params)
    del aws.jobs[job]  # e.g. submit never reached Batch, or Batch aged the job out
    with pytest.raises(nr.Refused, match="try again later"):
        runs.recover(RUN)
    clock.sleep(11 * 60)
    new = runs.recover(RUN)
    assert aws.jobs[new]["env"]["MODE"] == "recover"


def test_recover_with_empty_cache_starts_fresh(env):
    aws, runs, _, params, lines = env
    job = launch(runs, params)
    set_driver(aws, job, "FAILED")
    new = runs.recover(RUN)
    assert aws.jobs[new]["env"]["SESSION_ID"] == ""
    assert "fresh start" in lines[-1]


def test_recover_with_several_sessions_needs_a_choice(env):
    aws, runs, _, params, _ = env
    job = launch(runs, params)
    set_driver(aws, job, "FAILED")
    other = "11111111-2222-4333-8444-555555555555"
    aws.objects[f"runs/{RUN}/cache/{SESSION}/x"] = b""
    aws.objects[f"runs/{RUN}/cache/{other}/x"] = b""
    with pytest.raises(nr.Refused, match="--session-id"):
        runs.recover(RUN)
    new = runs.recover(RUN, session_id=other)
    assert aws.jobs[new]["env"]["SESSION_ID"] == other
    set_driver(aws, new, "FAILED")
    with pytest.raises(nr.Refused, match="not in"):
        runs.recover(RUN, session_id="00000000-0000-4000-8000-000000000000")


# ------------------------------------------------------------------ cancel


def test_cancel_stops_driver_first_then_every_live_task(env):
    aws, runs, _, params, lines = env
    driver = launch(runs, params)
    set_driver(aws, driver, "RUNNING")
    live = [aws.add_task(s) for s in ["SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"]]
    done = [aws.add_task(s) for s in ["SUCCEEDED", "FAILED"]]
    other = aws.add_task("RUNNING", run_id="some-other-run")
    total = runs.cancel(RUN, pause=0)
    assert aws.terminated[0] == driver
    assert sorted(aws.terminated[1:]) == sorted(live)
    assert total == 5
    assert not set(done) & set(aws.terminated) and other not in aws.terminated
    assert f"runs/{RUN}/record/cancel.json" in aws.objects
    assert "5 task jobs terminated" in lines[-1]


def test_cancel_catches_jobs_the_tag_index_shows_late(env):
    aws, runs, _, params, _ = env
    driver = launch(runs, params)
    set_driver(aws, driver, "RUNNING")
    seen = aws.add_task("RUNNING")
    late = aws.add_task("RUNNABLE")
    aws.hidden_from_tag_index.add(late)
    # The late job becomes visible after the first pass.
    aws.on_terminate = lambda job_id: aws.hidden_from_tag_index.discard(late) if job_id == seen else None
    total = runs.cancel(RUN, pause=0)
    assert set(aws.terminated) == {driver, seen, late}
    assert total == 2


def test_cancel_waits_for_driver_to_stop_before_tasks(env):
    aws, runs, clock, params, _ = env
    driver = launch(runs, params)
    set_driver(aws, driver, "RUNNING")
    task = aws.add_task("RUNNING")
    stops_at = clock.t + dt.timedelta(seconds=30)  # the driver takes 30 s to exit
    when = {}

    def terminate(job_id, reason):
        when[job_id] = clock.t
        if job_id != driver:
            aws.jobs[job_id]["status"] = "FAILED"

    real_list = aws.list_jobs_by_name

    def listing(queue, name):
        if clock.t >= stops_at:
            aws.jobs[driver]["status"] = "FAILED"
        return real_list(queue, name)

    aws.terminate_job = terminate
    aws.list_jobs_by_name = listing
    runs.cancel(RUN, pause=0)
    assert list(when) == [driver, task]
    assert when[task] >= stops_at


def test_cancel_gives_up_if_driver_never_stops(env):
    aws, runs, _, params, _ = env
    driver = launch(runs, params)
    set_driver(aws, driver, "RUNNING")
    aws.terminate_job = lambda job_id, reason: None  # Batch ignores us
    task = aws.add_task("RUNNING")
    with pytest.raises(nr.Refused, match="has not stopped"):
        runs.cancel(RUN, wait_seconds=60)
    assert aws.jobs[task]["status"] == "RUNNING"


def test_cancel_with_no_active_driver_still_reaches_tasks(env):
    aws, runs, _, params, _ = env
    driver = launch(runs, params)
    set_driver(aws, driver, "FAILED")
    task = aws.add_task("RUNNING")
    runs.cancel(RUN, pause=0)
    assert aws.terminated == [task]


# ------------------------------------------------------------------ CLI and AWS layer


def test_main_returns_3_and_changes_nothing_when_refused(env, capsys):
    aws, _, _, params, _ = env
    code = nr.main(["launch", "--run-id", "bad id", "--revision", "x", "--params-file", str(params)], aws=aws)
    assert code == 3 and aws.submitted == []
    assert "refused" in capsys.readouterr().err


def test_cancel_cli_needs_the_run_id_typed(env, monkeypatch):
    aws, runs, _, params, _ = env
    driver = launch(runs, params)
    set_driver(aws, driver, "RUNNING")
    monkeypatch.setattr("builtins.input", lambda prompt: "wrong")
    assert nr.main(["cancel", "--run-id", RUN], aws=aws) == 1
    assert aws.terminated == []


def fake_run(returncode=0, stdout="", stderr=""):
    calls = []

    def run(cmd, capture_output, text):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, returncode, stdout, stderr)

    return run, calls


def test_conditional_put_maps_precondition_failed_to_false():
    run, calls = fake_run(254, stderr="An error occurred (PreconditionFailed) when calling the PutObject operation")
    aws = nr.AwsCli("us-west-1", "arcadia-noveltree", run=run)
    assert aws.put("runs/x/record/launch.json", b"{}", if_absent=True) is False
    assert calls[0][-2:] == ["--if-none-match", "*"]


def test_unconditional_put_failure_raises():
    run, _ = fake_run(1, stderr="AccessDenied")
    aws = nr.AwsCli("us-west-1", "arcadia-noveltree", run=run)
    with pytest.raises(RuntimeError):
        aws.put("runs/x/record/params.yaml", b"x")


def test_list_jobs_by_name_filters_exact_name_in_any_state():
    payload = {"jobSummaryList": [{"jobId": "a", "jobName": "nt-driver-x", "status": "FAILED"},
                                  {"jobId": "b", "jobName": "nt-driver-x2", "status": "RUNNING"}]}
    run, calls = fake_run(stdout=json.dumps(payload))
    aws = nr.AwsCli("us-west-1", "arcadia-noveltree", run=run)
    assert [j["jobId"] for j in aws.list_jobs_by_name("q", "nt-driver-x")] == ["a"]
    assert "name=JOB_NAME,values=nt-driver-x" in calls[0]


def test_jobs_tagged_returns_job_ids_and_tags():
    payload = {"ResourceTagMappingList": [
        {"ResourceARN": "arn:aws:batch:us-west-1:111111111111:job/abc-123",
         "Tags": [{"Key": "RunId", "Value": "r"}, {"Key": "Role", "Value": "driver"}]}]}
    run, calls = fake_run(stdout=json.dumps(payload))
    aws = nr.AwsCli("us-west-1", "arcadia-noveltree", run=run)
    assert aws.jobs_tagged("RunId", "r") == [("abc-123", {"RunId": "r", "Role": "driver"})]
    assert "batch:job" in calls[0]


def test_describe_jobs_batches_by_100():
    run, calls = fake_run(stdout=json.dumps({"jobs": []}))
    aws = nr.AwsCli("us-west-1", "arcadia-noveltree", run=run)
    aws.describe_jobs([f"j{i}" for i in range(250)])
    assert len(calls) == 3
