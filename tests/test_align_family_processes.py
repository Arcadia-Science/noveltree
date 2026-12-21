"""ALIGN_FAMILY_REPORTING must stay ALIGN_FAMILY plus the failure reporting.

The reporting copy exists only so ALIGN_FAMILY's script text stays unchanged: Nextflow's task
cache key includes it, so editing ALIGN_FAMILY would make earlier runs realign on -resume.
"""
from pathlib import Path
import re

MODULE = Path(__file__).resolve().parents[1] / "modules/local/align_family.nf"


def process_lines(name):
    text = MODULE.read_text()
    start = text.index(f"process {name} {{")
    end = text.index("\n}\n", start)
    lines = [line.strip() for line in text[start:end].splitlines()[1:]]
    return [line for line in lines if line and not line.startswith("//")]


def comparable(line):
    """Drop what reporting adds: interpolated report prefixes and optional outputs."""
    line = line.replace("${reportSetup}", "").replace("${reportCheck}", "")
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
