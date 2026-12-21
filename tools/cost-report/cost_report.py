#!/usr/bin/env python3
"""Cost and time report for a NovelTree run, from its Nextflow trace.

    cost_report.py TRACE [--compare OTHER_TRACE] [--report report.md] [--json report.json]
                   [--vcpu-hour 0.0165] [--gb-hour 0.0007] [--head-node-hour 2.688]
                   [--actual-cost USD] [--families N]

For each stage (process) and for the whole run it reports: tasks, retries and
failures, requested and used CPU and memory, estimated cost, queue wait, and when
the stage started and finished relative to the run's first submission.

Cost model. A task is charged for what it reserved (CPUs and memory) for its
realtime, the run time it measures itself, at --vcpu-hour and --gb-hour. Time spent
copying inputs and outputs is not included (on AWS Batch the trace's start and
complete times are poll times, too coarse to use); it lands in the idle share. The
defaults fit median us-west-1 Spot prices for c5, m5 and r5 4xlarge instances on
2026-12-18 (the instance families of the noveltree_weeping_willow compute
environment). The control computer (head node) adds --head-node-hour for the
run's wall time; the default is an on-demand m5.12xlarge in us-west-1. Cached
tasks cost nothing. This is the cost of the work as scheduled; what AWS bills also
includes instances sitting partly empty. Pass the billed compute cost for the run
as --actual-cost to see that idle share.

The trace can use Nextflow's default columns or the extended set from
-profile bench; human-readable ("1h 2m", "8 GB") and raw (ms, bytes) values are
both read.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

FAMILY = re.compile(r"OG\d{7}")
DURATION_PART = re.compile(r"(\d+(?:\.\d+)?)\s*(ms|s|m|h|d)")
MEMORY = re.compile(r"(\d+(?:\.\d+)?)\s*([KMGTP]?B)", re.IGNORECASE)
MEMORY_UNITS = {"B": 1, "KB": 1024, "MB": 1024**2, "GB": 1024**3, "TB": 1024**4, "PB": 1024**5}
DURATION_UNITS = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}
OOM_EXITS = {"137", "140"}


def seconds(value: str | None) -> float | None:
    if value in (None, "", "-"):
        return None
    if re.fullmatch(r"\d+", value):
        return int(value) / 1000  # raw trace: milliseconds
    parts = DURATION_PART.findall(value)
    if not parts:
        return None
    return sum(float(n) * DURATION_UNITS[unit] for n, unit in parts)


def gigabytes(value: str | None) -> float | None:
    if value in (None, "", "-"):
        return None
    if re.fullmatch(r"\d+", value):
        return int(value) / 1024**3  # raw trace: bytes
    match = MEMORY.search(value)
    if not match:
        return None
    return float(match.group(1)) * MEMORY_UNITS[match.group(2).upper()] / 1024**3


def timestamp(value: str | None) -> float | None:
    if value in (None, "", "-"):
        return None
    if re.fullmatch(r"\d+", value):
        return int(value) / 1000
    for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S"):
        try:
            return datetime.strptime(value, fmt).timestamp()
        except ValueError:
            pass
    return None


def percent(value: str | None) -> float | None:
    if value in (None, "", "-"):
        return None
    try:
        return float(value.rstrip("%"))
    except ValueError:
        return None


def stage_of(row: dict) -> str:
    process = row.get("process") or row.get("name", "").split(" (")[0]
    return process.split(":")[-1] or "unknown"


def read_trace(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    tasks = []
    for row in rows:
        submit, start, complete = (timestamp(row.get(k)) for k in ("submit", "start", "complete"))
        realtime = seconds(row.get("realtime"))
        duration = seconds(row.get("duration"))
        # Nextflow's default trace has no start or complete column; rebuild them.
        if complete is None and submit is not None and duration is not None:
            complete = submit + duration
        if start is None and complete is not None and realtime is not None:
            start = complete - realtime
        # Batch start and complete times are when Nextflow polled (every 30 s), so prefer
        # realtime, which the task measures itself.
        held = realtime if realtime is not None else (complete - start if start is not None and complete is not None else None)
        cpus = float(row["cpus"]) if row.get("cpus") not in (None, "", "-") else None
        tag = row.get("tag") or ""
        if not tag and "(" in row.get("name", ""):
            tag = row["name"].split("(", 1)[1].rstrip(")")
        tasks.append({
            "stage": stage_of(row),
            "tag": tag,
            "status": row.get("status", ""),
            "exit": row.get("exit", ""),
            "attempt": int(row["attempt"]) if row.get("attempt", "").isdigit() else 1,
            "submit": submit, "start": start, "complete": complete,
            "held_h": (held or 0.0) / 3600,
            "realtime_h": (realtime or 0.0) / 3600,
            "cpus": cpus,
            "memory_gb": gigabytes(row.get("memory")),
            "cpu_pct": percent(row.get("%cpu")),
            "peak_rss_gb": gigabytes(row.get("peak_rss")),
        })
    return tasks


def quantile(values: list[float], q: float) -> float | None:
    if not values:
        return None
    values = sorted(values)
    k = (len(values) - 1) * q
    lo, hi = math.floor(k), math.ceil(k)
    return values[lo] + (values[hi] - values[lo]) * (k - lo)


def summarize(tasks: list[dict], rates: dict, families: int | None, actual_cost: float | None) -> dict:
    run_start = min((t["submit"] for t in tasks if t["submit"]), default=None)
    run_end = max((t["complete"] for t in tasks if t["complete"]), default=None)
    wall_h = (run_end - run_start) / 3600 if run_start and run_end else 0.0
    missing = sorted({k for t in tasks for k in ("cpus", "memory_gb") if t[k] is None and t["status"] != "CACHED"})

    stages: dict[str, dict] = defaultdict(lambda: defaultdict(float))
    waits: dict[str, list] = defaultdict(list)
    for t in tasks:
        s = stages[t["stage"]]
        s["tasks"] += 1
        s[f"status_{t['status'] or 'UNKNOWN'}"] += 1
        if FAMILY.search(t["tag"]):
            s.setdefault("_families", set()).add(FAMILY.search(t["tag"]).group(0))
        if t["status"] == "CACHED":
            continue
        if t["attempt"] > 1:
            s["retries"] += 1
        if t["status"] == "FAILED":
            s["failed"] += 1
            if t["exit"] in OOM_EXITS:
                s["out_of_memory"] += 1
        cpus, mem = t["cpus"] or 0.0, t["memory_gb"] or 0.0
        s["vcpu_h"] += cpus * t["held_h"]
        s["gb_h"] += mem * t["held_h"]
        s["cost"] += cpus * t["held_h"] * rates["vcpu"] + mem * t["held_h"] * rates["gb"]
        if t["attempt"] > 1 or t["status"] == "FAILED":
            s["cost_of_retries_and_failures"] += cpus * t["held_h"] * rates["vcpu"] + mem * t["held_h"] * rates["gb"]
        if cpus and t["realtime_h"]:
            s["cpu_reserved_h"] += cpus * t["realtime_h"]
            if t["cpu_pct"] is not None:
                s["cpu_used_h"] += t["cpu_pct"] / 100 * t["realtime_h"]
        if mem and t["realtime_h"] and t["peak_rss_gb"] is not None:
            s["mem_reserved_gb_h"] += mem * t["realtime_h"]
            s["mem_used_gb_h"] += t["peak_rss_gb"] * t["realtime_h"]
        if t["submit"] and t["start"]:
            waits[t["stage"]].append(t["start"] - t["submit"])
        if run_start and t["start"]:
            s["first_start_h"] = min(s.get("first_start_h", math.inf), (t["start"] - run_start) / 3600)
        if run_start and t["complete"]:
            s["last_complete_h"] = max(s.get("last_complete_h", 0.0), (t["complete"] - run_start) / 3600)
            s["first_complete_h"] = min(s.get("first_complete_h", math.inf), (t["complete"] - run_start) / 3600)

    out_stages = {}
    for name, s in stages.items():
        row = {k: v for k, v in s.items() if not k.startswith("_")}
        row["tasks"] = int(row["tasks"])
        for k in list(row):
            if k.startswith("status_") or k in ("retries", "failed", "out_of_memory"):
                row[k] = int(row[k])
        row["families"] = len(s.get("_families", ()))
        row["cpu_efficiency"] = row.get("cpu_used_h", 0.0) / row["cpu_reserved_h"] if row.get("cpu_reserved_h") else None
        row["memory_efficiency"] = row.get("mem_used_gb_h", 0.0) / row["mem_reserved_gb_h"] if row.get("mem_reserved_gb_h") else None
        row["wait_median_s"] = quantile(waits[name], 0.5)
        row["wait_p95_s"] = quantile(waits[name], 0.95)
        for k in ("first_start_h", "first_complete_h"):
            if row.get(k) == math.inf:
                row[k] = None
        out_stages[name] = row

    family_ids = set().union(*(s.get("_families", set()) for s in stages.values())) if stages else set()
    n_families = families if families is not None else len(family_ids)
    task_cost = sum(s["cost"] for s in out_stages.values())
    head_cost = wall_h * rates["head"]
    last_stage = max(out_stages, key=lambda n: out_stages[n].get("last_complete_h") or 0.0, default=None)
    total = {
        "tasks": len(tasks),
        "cached": sum(1 for t in tasks if t["status"] == "CACHED"),
        "failed": sum(1 for t in tasks if t["status"] == "FAILED"),
        "retries": sum(1 for t in tasks if t["attempt"] > 1 and t["status"] != "CACHED"),
        "out_of_memory": sum(1 for t in tasks if t["status"] == "FAILED" and t["exit"] in OOM_EXITS),
        "fallback_tasks": sum(1 for t in tasks if "FALLBACK" in t["stage"] and t["status"] != "CACHED"),
        "families": n_families,
        "wall_h": wall_h,
        "time_to_last_result_h": wall_h,
        "last_stage": last_stage,
        "time_to_first_result_h": out_stages[last_stage].get("first_complete_h") if last_stage else None,
        "vcpu_h": sum(s["vcpu_h"] for s in out_stages.values()),
        "gb_h": sum(s["gb_h"] for s in out_stages.values()),
        "task_cost": task_cost,
        "head_node_cost": head_cost,
        "estimated_cost": task_cost + head_cost,
        "cost_of_retries_and_failures": sum(s.get("cost_of_retries_and_failures", 0.0) for s in out_stages.values()),
        "cost_per_1000_families": (task_cost + head_cost) / n_families * 1000 if n_families else None,
        "cpu_efficiency": _ratio(out_stages, "cpu_used_h", "cpu_reserved_h"),
        "memory_efficiency": _ratio(out_stages, "mem_used_gb_h", "mem_reserved_gb_h"),
        "missing_columns": missing,
    }
    if actual_cost is not None:
        compute_actual = actual_cost - head_cost
        total["actual_cost"] = actual_cost
        total["idle_share"] = 1 - task_cost / compute_actual if compute_actual > 0 else None
    return {"rates": rates, "total": total, "stages": out_stages}


def _ratio(stages: dict, used: str, reserved: str) -> float | None:
    r = sum(s.get(reserved, 0.0) for s in stages.values())
    return sum(s.get(used, 0.0) for s in stages.values()) / r if r else None


def money(x: float | None) -> str:
    if x is None:
        return "–"
    return f"${x:,.2f}" if abs(x) >= 0.1 else f"${x:,.4f}"


def hours(x: float | None) -> str:
    if x is None:
        return "–"
    return f"{x:.2f} h" if x >= 1 else f"{x * 60:.1f} min"


def share(x: float | None) -> str:
    return "–" if x is None else f"{x:.0%}"


def render(name: str, summary: dict, other: tuple[str, dict] | None = None) -> str:
    t, rates = summary["total"], summary["rates"]
    lines = [f"# Cost and time: {name}", "",
             f"Rates: {money(rates['vcpu'])} per vCPU-hour, {money(rates['gb'])} per GB-hour, "
             f"{money(rates['head'])} per hour for the control computer.", ""]
    if t["missing_columns"]:
        lines += [f"Warning: the trace lacks {', '.join(t['missing_columns'])} for some tasks; their cost is "
                  "undercounted. Run with -profile bench for full columns.", ""]
    rows = [
        ("Estimated cost", money(t["estimated_cost"]), "tasks " + money(t["task_cost"]) + " + control computer " + money(t["head_node_cost"])),
        ("Cost per 1,000 families", money(t["cost_per_1000_families"]), f"{t['families']} families"),
        ("Time to first result", hours(t["time_to_first_result_h"]), f"first finished task of the last stage ({t['last_stage']})"),
        ("Time to last result", hours(t["time_to_last_result_h"]), "first submission to last completion"),
        ("Reserved compute", f"{t['vcpu_h']:.1f} vCPU-h, {t['gb_h']:.1f} GB-h", ""),
        ("CPU used / reserved", share(t["cpu_efficiency"]), ""),
        ("Memory peak / reserved", share(t["memory_efficiency"]), ""),
        ("Tasks", str(t["tasks"]), f"{t['cached']} cached, {t['failed']} failed, {t['retries']} retries, {t['out_of_memory']} out of memory"),
        ("Backup-aligner and backup-tree tasks", str(t["fallback_tasks"]), ""),
        ("Cost of retries and failures", money(t["cost_of_retries_and_failures"]), ""),
    ]
    if "idle_share" in t:
        rows.append(("Idle share", share(t["idle_share"]), f"of billed compute {money(t['actual_cost'] - t['head_node_cost'])}"))
    if other:
        o = other[1]["total"]
        lines += [f"| | {name} | {other[0]} | Change |", "| --- | ---: | ---: | ---: |"]
        for label, key, fmt in (("Estimated cost", "estimated_cost", money), ("Time to last result", "wall_h", hours),
                                ("Time to first result", "time_to_first_result_h", hours),
                                ("Reserved vCPU-h", "vcpu_h", lambda x: f"{x:.1f}"), ("Retries", "retries", str),
                                ("Out of memory", "out_of_memory", str)):
            a, b = t.get(key), o.get(key)
            change = f"{(b - a) / a:+.0%}" if isinstance(a, (int, float)) and isinstance(b, (int, float)) and a else "–"
            lines.append(f"| {label} | {fmt(a) if a is not None else '–'} | {fmt(b) if b is not None else '–'} | {change} |")
        lines.append("")
    else:
        lines += ["| Measure | Value | Notes |", "| --- | ---: | --- |"]
        lines += [f"| {a} | {b} | {c} |" for a, b, c in rows]
        lines.append("")
    lines += ["## By stage", "",
              "| Stage | Tasks | Retries | Failed | Cost | Share | vCPU-h | CPU used | Memory used | Wait (median / p95) | Start | Finish |",
              "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    total_cost = t["task_cost"] or 1.0
    for stage, s in sorted(summary["stages"].items(), key=lambda kv: -kv[1].get("cost", 0.0)):
        wait = f"{_secs(s['wait_median_s'])} / {_secs(s['wait_p95_s'])}"
        lines.append(f"| {stage} | {s['tasks']} | {s.get('retries', 0)} | {s.get('failed', 0)} | {money(s.get('cost', 0.0))} | "
                     f"{share(s.get('cost', 0.0) / total_cost)} | {s.get('vcpu_h', 0.0):.2f} | {share(s['cpu_efficiency'])} | "
                     f"{share(s['memory_efficiency'])} | {wait} | {hours(s.get('first_start_h'))} | {hours(s.get('last_complete_h'))} |")
    return "\n".join(lines) + "\n"


def _secs(x: float | None) -> str:
    if x is None:
        return "–"
    return f"{x:.0f} s" if x < 120 else f"{x / 60:.1f} min"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("trace", type=Path)
    parser.add_argument("--compare", type=Path, help="a second trace, shown side by side (for example the change)")
    parser.add_argument("--vcpu-hour", type=float, default=0.0165)
    parser.add_argument("--gb-hour", type=float, default=0.0007)
    parser.add_argument("--head-node-hour", type=float, default=2.688)
    parser.add_argument("--families", type=int, help="family count for cost per 1,000 families (default: OG tags in the trace)")
    parser.add_argument("--actual-cost", type=float, help="billed cost of the run, control computer included, for the idle share")
    parser.add_argument("--report", help="write the Markdown report here")
    parser.add_argument("--json", help="write the numbers as JSON here")
    args = parser.parse_args(argv)
    rates = {"vcpu": args.vcpu_hour, "gb": args.gb_hour, "head": args.head_node_hour}
    summary = summarize(read_trace(args.trace), rates, args.families, args.actual_cost)
    other = None
    if args.compare:
        other = (args.compare.name, summarize(read_trace(args.compare), rates, args.families, None))
    report = render(args.trace.name, summary, other)
    if args.report:
        Path(args.report).write_text(report)
    if args.json:
        Path(args.json).write_text(json.dumps({"base": summary, "compare": other[1] if other else None}, indent=1, default=str))
    sys.stdout.write(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
