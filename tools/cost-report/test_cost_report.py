"""Unit tests for cost_report.py. Run with: python -m pytest tools/cost-report"""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent))
import cost_report as cr  # noqa: E402

HEADER = "task_id\thash\tnative_id\tprocess\ttag\tname\tstatus\texit\tattempt\tsubmit\tstart\tcomplete\tduration\trealtime\tcpus\tmemory\t%cpu\tpeak_rss\n"


def row(i, process, tag, status="COMPLETED", exit_="0", attempt=1, submit="2026-12-18 00:00:00.000",
        start="2026-12-18 00:01:00.000", complete="2026-12-18 01:01:00.000", realtime="1h", cpus="2", memory="4 GB",
        cpu="150%", rss="1 GB"):
    return "\t".join(map(str, [i, "aa/bb", i, process, tag, f"{process} ({tag})", status, exit_, attempt, submit, start,
                               complete, "1h 1m", realtime, cpus, memory, cpu, rss])) + "\n"


@pytest.fixture
def trace(tmp_path):
    path = tmp_path / "trace.tsv"
    path.write_text(HEADER
                    + row(1, "NOVELTREE:X:MAFFT_TIER1", "OG0000001")
                    + row(2, "NOVELTREE:X:MAFFT_TIER1", "OG0000002", status="FAILED", exit_="137")
                    + row(3, "NOVELTREE:X:MAFFT_TIER1", "OG0000002", attempt=2, memory="8 GB")
                    + row(4, "NOVELTREE:X:FAMSA_FALLBACK", "OG0000003", complete="2026-12-18 03:00:00.000")
                    + row(5, "NOVELTREE:X:MAFFT_TIER1", "OG0000004", status="CACHED"))
    return path


def test_parsers():
    assert cr.seconds("1h 2m 3s") == 3723
    assert cr.seconds("504ms") == pytest.approx(0.504)
    assert cr.seconds("1500") == 1.5  # raw milliseconds
    assert cr.seconds("-") is None
    assert cr.gigabytes("512 MB") == 0.5
    assert cr.gigabytes("1073741824") == 1.0  # raw bytes
    assert cr.percent("150.5%") == 150.5


def test_costs_and_counts(trace):
    rates = {"vcpu": 0.01, "gb": 0.001, "head": 1.0}
    s = cr.summarize(cr.read_trace(trace), rates, None, None)
    t = s["total"]
    # Four charged tasks of 1 h each: 2 vCPU; memory 4 + 4 + 8 + 4 GB. The cached task is free.
    assert t["vcpu_h"] == pytest.approx(8)
    assert t["gb_h"] == pytest.approx(20)
    assert t["task_cost"] == pytest.approx(8 * 0.01 + 20 * 0.001)
    assert t["wall_h"] == pytest.approx(3)
    assert t["head_node_cost"] == pytest.approx(3)
    assert (t["failed"], t["retries"], t["out_of_memory"], t["cached"], t["fallback_tasks"]) == (1, 1, 1, 1, 1)
    assert t["families"] == 4
    assert t["cost_of_retries_and_failures"] == pytest.approx(2 * 0.01 * 2 + (4 + 8) * 0.001)
    assert t["last_stage"] == "FAMSA_FALLBACK"
    mafft = s["stages"]["MAFFT_TIER1"]
    assert mafft["cpu_efficiency"] == pytest.approx(0.75)
    assert mafft["wait_median_s"] == 60


def test_idle_share(trace):
    rates = {"vcpu": 0.01, "gb": 0.001, "head": 1.0}
    s = cr.summarize(cr.read_trace(trace), rates, None, actual_cost=3.2)
    assert s["total"]["idle_share"] == pytest.approx(0.5)


def test_default_trace_columns(tmp_path):
    path = tmp_path / "trace.txt"
    path.write_text("task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\n"
                    "1\taa/bb\t1\tNOVELTREE:A:STEP (OG0000001)\tCOMPLETED\t0\t2026-12-18 00:00:00.000\t2h\t1h\t100%\t1 GB\n")
    s = cr.summarize(cr.read_trace(path), {"vcpu": 1, "gb": 1, "head": 0}, None, None)
    assert s["total"]["wall_h"] == pytest.approx(2)
    assert s["total"]["missing_columns"] == ["cpus", "memory_gb"]
    assert "STEP" in s["stages"]


def test_cli_compare(trace, tmp_path, capsys):
    out = tmp_path / "r.json"
    assert cr.main([str(trace), "--compare", str(trace), "--json", str(out)]) == 0
    assert "| Estimated cost |" in capsys.readouterr().out
    assert json.loads(out.read_text())["compare"]["total"]["tasks"] == 5


def test_missing_cpu_use_does_not_crash(tmp_path):
    path = tmp_path / "trace.tsv"
    path.write_text(HEADER + row(1, "NOVELTREE:X:ASTRAL_PRO3", "all", status="FAILED", exit_="132", cpu="-", rss="-"))
    s = cr.summarize(cr.read_trace(path), {"vcpu": 1, "gb": 1, "head": 0}, None, None)
    assert s["stages"]["ASTRAL_PRO3"]["cpu_efficiency"] == 0
