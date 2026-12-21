"""ALIGN_FAMILY_REPORTING must stay ALIGN_FAMILY plus the failure reporting.

The reporting copy and its wrapper script exist only so ALIGN_FAMILY's script text and
bin/align_family.sh stay unchanged: Nextflow's task cache key includes both, so editing either
would make earlier runs realign on -resume.
"""
from pathlib import Path
import re

import pytest

MODULE = Path(__file__).resolve().parents[1] / "modules/local/align_family.nf"


def process_lines(name):
    text = MODULE.read_text()
    start = text.index(f"process {name} {{")
    end = text.index("\n}\n", start)
    lines = [line.strip() for line in text[start:end].splitlines()[1:]]
    return [line for line in lines if line and not line.startswith("//")]


def comparable(line):
    """Drop what reporting adds: interpolated report prefixes and optional outputs."""
    line = line.replace("${launcher}", "").replace("${reportCheck}", "")
    return line.replace(", optional: true", "")


def test_reporting_process_is_align_family_plus_reporting():
    plain = [comparable(line) for line in process_lines("ALIGN_FAMILY")]
    reporting = [comparable(line) for line in process_lines("ALIGN_FAMILY_REPORTING")]
    # Every ALIGN_FAMILY line appears in the reporting copy, in the same order.
    remaining = iter(reporting)
    missing = [line for line in plain if not any(line == other for other in remaining)]
    assert not missing, f"ALIGN_FAMILY lines missing from ALIGN_FAMILY_REPORTING: {missing}"
    extra = [line for line in reporting if line not in plain]
    assert extra and all(re.search(r"primary_failed|report|PRIMARY_FAILURE", line) for line in extra), extra


def test_align_family_has_no_reporting():
    plain = "\n".join(process_lines("ALIGN_FAMILY"))
    assert "primary_failed" not in plain and "PRIMARY_FAILURE" not in plain and "report" not in plain


@pytest.mark.parametrize(("status", "reported"), [(0, False), (1, True), (65, False), (75, False), (137, True)])
def test_reporting_wrapper_records_only_aligner_failures(tmp_path, status, reported):
    """align_family_reporting.sh reports aligner failures; postprocessing failures still fail."""
    import os
    import subprocess
    stand_in = tmp_path / "bin" / "align_family.sh"
    stand_in.parent.mkdir()
    stand_in.write_text("#!/usr/bin/env bash\nmkdir -p alignments/original\n"
                        "echo partial > alignments/original/x.fa\nexit $FAKE_STATUS\n")
    stand_in.chmod(0o755)
    work = tmp_path / "work"
    work.mkdir()
    wrapper = MODULE.parents[2] / "bin" / "align_family_reporting.sh"
    env = {**os.environ, "FAKE_STATUS": str(status), "PATH": f"{stand_in.parent}:{os.environ['PATH']}"}
    result = subprocess.run([str(wrapper), "MAFFT", "2", "align_family.sh", "linsi", "OGfails", "in.fa", "map.tsv", "1"],
                            cwd=work, env=env)
    event = work / "alignments/fallback_events/OGfails.tsv"
    if reported:
        assert result.returncode == 0
        assert event.read_text() == f"OGfails\tMAFFT\tfailed after 2 attempt(s), exit {status}"
        assert not (work / "alignments/original").exists()
    else:
        assert result.returncode == status
        assert not event.exists()
        assert (work / "alignments/original/x.fa").exists()
