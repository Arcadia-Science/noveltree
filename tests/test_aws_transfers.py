"""AWS Batch transfer switches: --aws_credential_wait and --aws_transfer_helpers.

The helper tests run the beforeScript from conf/awsbatch.config in bash against the
S3 functions Nextflow 25.10.4 writes into every AWS Batch task wrapper, with a stand-in
`aws` that records each call. The config tests need Nextflow on PATH.
"""
import json
from pathlib import Path
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
AWSBATCH = ROOT / "conf" / "awsbatch.config"
NEXTFLOW = pytest.mark.skipif(shutil.which("nextflow") is None, reason="Nextflow not on PATH")
BASHES = sorted({str(Path(b).resolve()) for b in ("/bin/bash", shutil.which("bash")) if b and Path(b).exists()})

# nxf_sleep, nxf_parallel, nxf_s3_upload and nxf_s3_download as Nextflow 25.10.4
# (nf-amazon 3.4.4) writes them into .command.run for AWS Batch, with the CLI path
# replaced by the stand-in. nxf_parallel runs each transfer with IFS set to a newline.
NEXTFLOW_HELPERS = r'''
nxf_sleep() {
  sleep $1 2>/dev/null || sleep 1;
}

nxf_parallel() {
    IFS=$'\n'
    local cmd=("$@")
    local cpus=$(nproc 2>/dev/null || < /proc/cpuinfo grep '^process' -c)
    local max=$(if (( cpus>4 )); then echo 4; else echo $cpus; fi)
    local i=0
    local pid=()
    (
    set +u
    while ((i<${#cmd[@]})); do
        local copy=()
        for x in "${pid[@]}"; do
          # if the process exist, keep in the 'copy' array, otherwise wait on it to capture the exit code
          # see https://github.com/nextflow-io/nextflow/pull/4050
          [[ -e /proc/$x ]] && copy+=($x) || wait $x
        done
        pid=("${copy[@]}")

        if ((${#pid[@]}>=$max)); then
          nxf_sleep 0.2
        else
          eval "${cmd[$i]}" &
          pid+=($!)
          ((i+=1))
        fi
    done
    for p in "${pid[@]}"; do
        wait $p
    done
    )
    unset IFS
}
nxf_s3_upload() {
    local name=$1
    local s3path=$2
    if [[ "$name" == - ]]; then
      AWS --region us-west-1 s3 cp --only-show-errors --storage-class STANDARD - "$s3path"
    elif [[ -d "$name" ]]; then
      AWS --region us-west-1 s3 cp --only-show-errors --recursive --storage-class STANDARD "$name" "$s3path/$name"
    else
      AWS --region us-west-1 s3 cp --only-show-errors --storage-class STANDARD "$name" "$s3path/$name"
    fi
}

nxf_s3_download() {
    local source=$1
    local target=$2
    local file_name=$(basename $1)
    local is_dir=$(AWS --region us-west-1 s3 ls $source | grep -F "PRE ${file_name}/" -c)
    if [[ $is_dir == 1 ]]; then
        AWS --region us-west-1 s3 cp --only-show-errors --recursive "$source" "$target"
    else
        AWS --region us-west-1 s3 cp --only-show-errors "$source" "$target"
    fi
}
'''

# Stand-in AWS CLI: logs each call, fails the first $FAIL_FIRST calls, treats keys
# ending in /dir as folders, and records what each upload sent.
FAKE_AWS = r'''#!/bin/bash
echo "$*" >> "$AWS_LOG"
n=$(( $(cat "$AWS_STATE" 2>/dev/null || echo 0) + 1 ))
echo $n > "$AWS_STATE"
if (( n <= ${FAIL_FIRST:-0} )); then
    [[ " $* " == *" - "* ]] && cat > /dev/null
    echo "Unable to locate credentials" >&2; exit 1
fi
args=("$@"); while [[ ${args[0]} == --* ]]; do args=("${args[@]:2}"); done
case "${args[1]}" in
  ls) [[ ${args[2]} == */dir ]] && echo "                           PRE dir/"; exit 0 ;;
  cp)
    files=(); recursive=0
    for a in "${args[@]:2}"; do
        case "$a" in --recursive) recursive=1 ;; --storage-class) ;; STANDARD|--only-show-errors) ;; *) files+=("$a") ;; esac
    done
    src=${files[0]}; dst=${files[1]}
    if [[ $src == s3://* ]]; then
        if [[ $src == */dir && $recursive == 0 ]]; then echo "fatal error: (404) HeadObject" >&2; exit 1; fi
        if (( recursive )); then mkdir -p "$dst" && echo "from $src" > "$dst/file"; else echo "from $src" > "$dst"; fi
    elif [[ $src == - ]]; then
        echo "stdin -> $dst: $(cat)" >> "$AWS_UPLOADS"
    else
        echo "$src -> $dst: $(cat "$src")" >> "$AWS_UPLOADS"
    fi ;;
esac
'''


def before_script() -> str:
    """The beforeScript text exactly as Groovy reads it from the triple-quoted string."""
    text = AWSBATCH.read_text()
    start = text.index("beforeScript = '''\\\n") + len("beforeScript = '''\\\n")
    body = text[start:text.index("'''", start)]
    assert "\\" not in body, "keep backslashes out: Groovy would process them"
    return body


def run_bash(tmp_path, bash, commands, helpers=True, fail_first=0):
    aws = tmp_path / "aws"
    aws.write_text(FAKE_AWS)
    aws.chmod(0o755)
    log, uploads = tmp_path / "aws.log", tmp_path / "uploads.log"
    for path in (log, uploads, tmp_path / "aws.state"):
        path.unlink(missing_ok=True)
    work = tmp_path / "task"
    work.mkdir(exist_ok=True)
    # Same shape as nxf_main: helpers defined, `set +u` around beforeScript, then -eu.
    script = "\n".join([
        "set -e", "set -u",
        'sleep() { echo "sleep $1" >> "$AWS_LOG"; }',
        "command -v nproc > /dev/null || nproc() { echo 2; }",
        NEXTFLOW_HELPERS.replace("AWS ", f"{aws} "),
        "set +u", before_script() if helpers else "", "set -u",
        f"cd {work}", commands])
    env = {"PATH": "/usr/bin:/bin", "AWS_LOG": str(log), "AWS_UPLOADS": str(uploads),
           "AWS_STATE": str(tmp_path / "aws.state"), "FAIL_FIRST": str(fail_first), "TMPDIR": str(tmp_path)}
    result = subprocess.run([bash, "-c", script], capture_output=True, text=True, env=env, timeout=60)
    calls = log.read_text().splitlines() if log.exists() else []
    sent = uploads.read_text().splitlines() if uploads.exists() else []
    return result, calls, sent, work


def aws_calls(calls):
    return [c.replace("--region us-west-1 ", "") for c in calls if not c.startswith("sleep")]


@pytest.mark.parametrize("bash", BASHES)
def test_file_input_takes_one_call(tmp_path, bash):
    result, calls, _, work = run_bash(tmp_path, bash, "nxf_parallel 'nxf_s3_download s3://b/w/in.fa in.fa'")
    assert result.returncode == 0, result.stderr
    assert aws_calls(calls) == ["s3 cp --only-show-errors s3://b/w/in.fa in.fa"]
    assert (work / "in.fa").read_text() == "from s3://b/w/in.fa\n"


@pytest.mark.parametrize("bash", BASHES)
def test_without_helpers_a_file_input_takes_two_calls(tmp_path, bash):
    result, calls, _, _ = run_bash(tmp_path, bash, "nxf_parallel 'nxf_s3_download s3://b/w/in.fa in.fa'", helpers=False)
    assert result.returncode == 0, result.stderr
    assert aws_calls(calls) == ["s3 ls s3://b/w/in.fa", "s3 cp --only-show-errors s3://b/w/in.fa in.fa"]


@pytest.mark.parametrize("bash", BASHES)
def test_folder_input_falls_back_to_nextflow_download(tmp_path, bash):
    result, calls, _, work = run_bash(tmp_path, bash, "nxf_parallel 'nxf_s3_download s3://b/w/dir dir'")
    assert result.returncode == 0, result.stderr
    assert aws_calls(calls) == ["s3 cp --only-show-errors s3://b/w/dir dir", "s3 ls s3://b/w/dir",
                                "s3 cp --only-show-errors --recursive s3://b/w/dir dir"]
    assert (work / "dir" / "file").exists()
    assert "404" not in result.stderr


@pytest.mark.parametrize("bash", BASHES)
def test_failed_upload_is_tried_three_times(tmp_path, bash):
    result, calls, sent, _ = run_bash(tmp_path, bash, "echo 'X=1' > .command.env\n"
                                      "nxf_s3_upload .command.env s3://b/w || true", fail_first=2)
    assert result.returncode == 0, result.stderr
    assert aws_calls(calls) == ["s3 cp --only-show-errors --storage-class STANDARD .command.env s3://b/w/.command.env"] * 3
    assert [c for c in calls if c.startswith("sleep")] == ["sleep 10", "sleep 20"]
    assert sent == [".command.env -> s3://b/w/.command.env: X=1"]


@pytest.mark.parametrize("bash", BASHES)
def test_output_upload_is_retried(tmp_path, bash):
    result, calls, sent, _ = run_bash(tmp_path, bash, "echo hi > out.txt\n"
                                      "nxf_parallel \"nxf_s3_upload 'out.txt' s3://b/w\"", fail_first=1)
    assert result.returncode == 0, result.stderr
    assert len(aws_calls(calls)) == 2
    assert sent == ["out.txt -> s3://b/w/out.txt: hi"]


@pytest.mark.parametrize("bash", BASHES)
def test_standard_input_upload_resends_the_same_bytes(tmp_path, bash):
    result, calls, sent, _ = run_bash(tmp_path, bash, "printf -- 0 | nxf_s3_upload - s3://b/w/.exitcode || true",
                                      fail_first=1)
    assert result.returncode == 0, result.stderr
    assert len(aws_calls(calls)) == 2
    assert sent == ["stdin -> s3://b/w/.exitcode: 0"]
    assert not list(tmp_path.glob("tmp.*"))  # the buffer is removed


@pytest.mark.parametrize("bash", BASHES)
def test_upload_that_keeps_failing_still_fails(tmp_path, bash):
    result, calls, sent, _ = run_bash(tmp_path, bash, "echo hi > out.txt\n"
                                      "nxf_s3_upload out.txt s3://b/w || echo \"status $?\"\n"
                                      "nxf_s3_upload out.txt s3://b/w\necho unreachable", fail_first=99)
    assert result.returncode == 1
    assert "status 1" in result.stdout and "unreachable" not in result.stdout
    assert len(aws_calls(calls)) == 6 and not sent


@pytest.mark.parametrize("bash", BASHES)
def test_download_retries_after_credential_errors(tmp_path, bash):
    # First call (one-call copy) and second (Nextflow's ls) fail; the fallback cp then fails
    # too, so the second try starts over and succeeds with one call.
    result, calls, _, work = run_bash(tmp_path, bash, "nxf_parallel 'nxf_s3_download s3://b/w/in.fa in.fa'",
                                         fail_first=3)
    assert result.returncode == 0, result.stderr
    assert aws_calls(calls) == ["s3 cp --only-show-errors s3://b/w/in.fa in.fa", "s3 ls s3://b/w/in.fa",
                                "s3 cp --only-show-errors s3://b/w/in.fa in.fa",
                                "s3 cp --only-show-errors s3://b/w/in.fa in.fa"]
    assert (work / "in.fa").exists()


@pytest.mark.parametrize("bash", BASHES)
def test_helpers_do_nothing_without_nextflow_s3_functions(tmp_path, bash):
    script = "set -eu\nset +u\n" + before_script() + "\nset -u\ndeclare -F | grep -c ' nt_' || true"
    result = subprocess.run([bash, "-c", script], capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "0"


def render(tmp_path, params: str) -> dict:
    (tmp_path / "nextflow.config").write_text(
        "params.awsqueue = 'queue'\nparams.awsregion = 'us-west-1'\nparams.docker_registry = null\n"
        f"{params}\nincludeConfig '{AWSBATCH}'\n")
    result = subprocess.run(["nextflow", "config", "-o", "json", str(tmp_path)], capture_output=True, text=True,
                            cwd=tmp_path, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads(result.stdout)


@NEXTFLOW
def test_switches_off_leave_the_batch_config_unchanged(tmp_path):
    unset = render(tmp_path, "")
    off = render(tmp_path, "params.aws_credential_wait = false\nparams.aws_transfer_helpers = false")
    off["params"].pop("aws_credential_wait")
    off["params"].pop("aws_transfer_helpers")
    assert off == unset
    assert "beforeScript" not in off["process"] and "containerOptions" not in off["process"]


@NEXTFLOW
def test_switches_on(tmp_path):
    off = render(tmp_path, "")
    on = render(tmp_path, "params.aws_credential_wait = true\nparams.aws_transfer_helpers = true")
    assert on["process"].pop("containerOptions") == "--env AWS_METADATA_SERVICE_TIMEOUT=5"
    assert on["process"].pop("beforeScript") == before_script()
    assert on["process"] == off["process"]  # RECONCILE_FAMILY keeps its own setting
    assert on["aws"] == off["aws"] and on.get("env") == off.get("env")


@NEXTFLOW
def test_pipeline_defaults_are_off():
    result = subprocess.run(["nextflow", "config", "-profile", "awsbatch", "-o", "json", str(ROOT)],
                            capture_output=True, text=True, cwd=ROOT, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    config = json.loads(result.stdout[result.stdout.index("{"):])
    assert config["params"]["aws_credential_wait"] is False
    assert config["params"]["aws_transfer_helpers"] is False
    assert "beforeScript" not in config["process"] and "containerOptions" not in config["process"]
