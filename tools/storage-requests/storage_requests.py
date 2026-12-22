#!/usr/bin/env python3
"""Estimate the S3 requests a NovelTree run makes on AWS Batch.

    storage_requests.py TRACE --listing RESULTS_LISTING --wrappers SAMPLES
                        [--bin-objects N] [--report requests.md] [--json requests.json]

TRACE is the run's Nextflow trace (pipeline_info/execution_trace_*.txt) or, while a
run is still going, its nextflow.log. RESULTS_LISTING is the output of
`aws s3 ls --recursive s3://.../results/`. SAMPLES is a folder of task wrappers,
at least one per process: `<name>.command.run` copied from a task's work folder,
optionally with `<name>.ls`, the `aws s3 ls --recursive` of that work folder.

What is counted: tasks per process and status (trace), published files and bytes
(listing), files staged, output patterns and control files per task (sampled
wrappers), objects written per task (sampled work folders), and the number of `bin`
scripts. What is estimated: the S3 requests behind each of those, from the request
pattern of the AWS CLI commands in Nextflow 25.10's AWS Batch wrapper and of
Nextflow's S3 file system on the control computer. S3 does not report requests
per prefix unless request metrics or access logging are turned on for the bucket.
See README.md for the request pattern of each step.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

TYPES = ("LIST", "HEAD", "GET", "PUT", "COPY")
TIER1 = {"LIST", "PUT", "COPY"}  # priced as PUT, COPY, POST or LIST requests
CONTROL_FILES = {".command.run", ".command.sh", ".command.begin", ".command.out", ".command.err",
                 ".command.log", ".command.trace", ".command.env", ".exitcode"}
FAMILY = re.compile(r"OG\d{7}")
LISTING_LINE = re.compile(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d\s+(\d+) (.+)$")
RAN = {"COMPLETED", "FAILED"}
# One task, as seen from a wrapper: these are the defaults for a process with no sample.
DEFAULT_PROFILE = dict(staged=3, patterns=1, uploaded=1, env=False, trace=True, bin=True)
SCENARIOS = ("today", "helpers", "client")
SCENARIO_NAMES = {
    "today": "AWS CLI through Nextflow's helpers (today)",
    "helpers": "With --aws_transfer_helpers",
    "client": "One transfer process per task (projection, not built)",
}


@dataclass
class Profile:
    """Storage traffic of one task of a process, from sampled wrappers."""
    process: str
    staged: float = DEFAULT_PROFILE["staged"]  # files staged, .command.sh and .command.run included
    patterns: float = DEFAULT_PROFILE["patterns"]  # declared output files or patterns
    uploaded: float | None = None  # objects a task writes to its work folder
    env: bool = DEFAULT_PROFILE["env"]  # uploads .command.env (env or eval outputs)
    trace: bool = DEFAULT_PROFILE["trace"]  # uploads .command.trace
    bin: bool = DEFAULT_PROFILE["bin"]  # downloads the project bin folder
    store_dir: str | None = None  # outputs go to this storeDir instead of the work folder
    samples: int = 0


@dataclass
class Tally:
    counts: dict = field(default_factory=lambda: defaultdict(Counter))  # category -> type -> n

    def add(self, category: str, n: float, **types: float) -> None:
        for kind, per in types.items():
            if per and n:
                self.counts[category][kind] += n * per

    def total(self, kind: str | None = None) -> float:
        return sum(c[kind] if kind else sum(c.values()) for c in self.counts.values())


def short_name(process: str) -> str:
    return process.split(" (")[0].split(":")[-1]


def read_tasks(path: Path) -> tuple[dict, str]:
    """Tasks per process and status, from a trace or a Nextflow log."""
    tasks: dict = defaultdict(Counter)
    with open(path, newline="") as handle:
        first = handle.readline()
        handle.seek(0)
        if first.startswith("task_id\t"):
            for row in csv.DictReader(handle, delimiter="\t"):
                tasks[short_name(row["process"])][row.get("status", "COMPLETED")] += 1
            return tasks, "trace"
        submitted = re.compile(r"\] (?:Submitted|Re-submitted) process > (\S+)")
        cached = re.compile(r"\] Cached process > (\S+)")
        stored = re.compile(r"\[skipping\] Stored process > (\S+)")
        for line in handle:
            for pattern, status in ((submitted, "COMPLETED"), (cached, "CACHED"), (stored, "CACHED")):
                match = pattern.search(line)
                if match:
                    tasks[short_name(match.group(1))][status] += 1
                    break
    return tasks, "log"


def read_listing(path: Path) -> list[tuple[str, int]]:
    objects = []
    for line in Path(path).read_text().splitlines():
        match = LISTING_LINE.match(line.strip())
        if match:
            objects.append((match.group(2), int(match.group(1))))
    return objects


def common_folder(keys: list[str]) -> str:
    if not keys:
        return ""
    first, last = min(keys), max(keys)
    n = 0
    while n < min(len(first), len(last)) and first[n] == last[n]:
        n += 1
    return first[:n].rsplit("/", 1)[0] + "/" if "/" in first[:n] else ""


def parse_wrapper(text: str) -> dict:
    """Read one AWS Batch .command.run written by Nextflow."""
    name = re.search(r"^### name: '(.+)'$", text, re.M)
    if not name:
        raise ValueError("not a Nextflow task wrapper (no '### name:' header)")
    outputs = re.search(r"^### outputs:\n((?:### - .*\n)*)", text, re.M)
    workdir = re.search(r"nxf_s3_upload - (s3://\S+)/\.exitcode", text)
    target = re.search(r"uploads\+=\(\"nxf_s3_upload '\$name' (s3://\S+)\"\)", text)
    store = target.group(1) if target and workdir and target.group(1) != workdir.group(1) else None
    return {
        "process": short_name(name.group(1)),
        "staged": len(re.findall(r'^\s*downloads\+=\("', text, re.M)),
        "patterns": len(outputs.group(1).splitlines()) if outputs else 0,
        "env": "nxf_s3_upload .command.env " in text,
        "trace": "nxf_s3_upload .command.trace " in text,
        "bin": bool(re.search(r" s3 cp --recursive \S+ s3://\S+/bin \$PWD/nextflow-bin", text)),
        "store_dir": store,
    }


def written_objects(listing_text: str) -> int:
    """Objects in a task work folder other than the folder marker and Nextflow's control files."""
    count = 0
    for line in listing_text.splitlines():
        match = LISTING_LINE.match(line.strip())
        if match and not match.group(2).endswith("/") and match.group(2).rsplit("/", 1)[-1] not in CONTROL_FILES:
            count += 1
    return count


def read_profiles(folder: Path) -> dict[str, Profile]:
    samples: dict = defaultdict(list)
    for wrapper in sorted(Path(folder).glob("*.command.run")):
        info = parse_wrapper(wrapper.read_text())
        listing = wrapper.with_name(wrapper.name[: -len(".command.run")] + ".ls")
        info["uploaded"] = written_objects(listing.read_text()) if listing.exists() else None
        samples[info["process"]].append(info)
    profiles = {}
    for process, infos in samples.items():
        uploads = [i["uploaded"] for i in infos if i["uploaded"] is not None]
        profiles[process] = Profile(
            process=process,
            staged=sum(i["staged"] for i in infos) / len(infos),
            patterns=sum(i["patterns"] for i in infos) / len(infos),
            uploaded=sum(uploads) / len(uploads) if uploads else None,
            env=any(i["env"] for i in infos),
            trace=any(i["trace"] for i in infos),
            bin=any(i["bin"] for i in infos),
            store_dir=next((i["store_dir"] for i in infos if i["store_dir"]), None),
            samples=len(infos),
        )
    return profiles


def estimate(tasks: dict, objects: list[tuple[str, int]], profiles: dict[str, Profile], bin_objects: int,
             scenario: str = "today") -> dict:
    """Requests by category for one way of moving task files."""
    worker, driver = Tally(), Tally()
    cli = 0.0
    keys = [key for key, _ in objects]
    outdir = common_folder(keys)
    store_prefixes = set()
    for profile in profiles.values():
        if profile.store_dir:
            key = profile.store_dir.split("/", 3)[3] if profile.store_dir.count("/") >= 3 else ""
            if key.startswith(outdir):
                store_prefixes.add(key[len(outdir):].rstrip("/") + "/")
    published, stored, markers = [], [], 0
    for key, size in objects:
        relative = key[len(outdir):]
        if key.endswith("/"):
            markers += 1
        elif relative.startswith("pipeline_info/"):
            continue
        elif any(relative.startswith(prefix) for prefix in store_prefixes):
            stored.append((relative, size))
        else:
            published.append((relative, size))

    missing = sorted(p for p in tasks if p not in profiles)
    store_tasks = sum(sum(tasks[p][s] for s in RAN) for p, prof in profiles.items() if prof.store_dir and p in tasks)
    for process, statuses in tasks.items():
        profile = profiles.get(process, Profile(process=process))
        ran = sum(statuses[s] for s in RAN)
        submitted = ran + statuses["ABORTED"]
        cached = statuses["CACHED"]
        controls = 2 + profile.trace + profile.env
        uploads = 0 if profile.store_dir else (profile.uploaded if profile.uploaded is not None else profile.patterns)
        # Worker: the job command fetches .command.run and uploads .command.log.
        worker.add("job command (.command.run, .command.log)", ran, HEAD=1, GET=1, PUT=1)
        worker.add("start marker (.command.begin)", ran, PUT=1)
        if profile.bin:
            worker.add("bin scripts", ran, LIST=1, GET=bin_objects)
        files = profile.staged
        if scenario == "today":
            worker.add("input staging", ran * files, LIST=1, HEAD=1, GET=1)
        elif scenario == "helpers":
            worker.add("input staging", ran * files, HEAD=1, GET=1)
        else:
            worker.add("input staging", ran * files, GET=1)
        worker.add("outputs to work folder", ran * uploads, PUT=1)
        worker.add("control files (.command.out/err/trace/env, .exitcode)", ran, PUT=controls + 1)
        per_task = 2 + 1 + profile.bin
        if scenario == "today":
            per_task += 2 * files + uploads + controls + 1
        elif scenario == "helpers":
            per_task += files + uploads + controls + 1
        else:
            per_task += 1
        cli += ran * per_task
        # Control computer: create the work folder and write the scripts, then read the results.
        driver.add("task setup (work folder, .command.sh, .command.run)", submitted, LIST=1, PUT=3)
        driver.add("completion checks (.exitcode, .command.trace/env, outputs)", ran,
                   GET=1 + profile.trace + profile.env, LIST=profile.patterns)
        if profile.store_dir:
            # Before a task runs: does the storeDir exist, and are its outputs there? (upper bound)
            driver.add("storeDir checks", ran + cached, LIST=1 + profile.patterns)
        if cached:
            driver.add("cache checks on resume", cached, GET=1, LIST=profile.patterns)
    # Tasks with a storeDir upload their outputs there, one AWS CLI call per file.
    worker.add("outputs to storeDir", len(stored), PUT=1)
    if store_tasks and scenario != "client":
        cli += len(stored)
    # Each published file: is the source a folder (LIST), does the target exist (LIST),
    # then a copy (HEAD on the source, COPY). Each task also writes a folder marker (PUT)
    # for every folder it publishes into.
    driver.add("publishDir copies", len(published), LIST=2, HEAD=1, COPY=1)
    folders = {(m.group(0) if (m := FAMILY.search(rel.rsplit("/", 1)[-1])) else "", rel.rsplit("/", 1)[0])
               for rel, _ in published if "/" in rel}
    driver.add("publishDir folder markers", len(folders), PUT=1)
    return {
        "scenario": scenario,
        "worker": {k: dict(v) for k, v in worker.counts.items()},
        "driver": {k: dict(v) for k, v in driver.counts.items()},
        "worker_total": worker.total(),
        "driver_total": driver.total(),
        "tier1": worker.total("LIST") + worker.total("PUT") + worker.total("COPY")
                 + driver.total("LIST") + driver.total("PUT") + driver.total("COPY"),
        "tier2": worker.total("GET") + worker.total("HEAD") + driver.total("GET") + driver.total("HEAD"),
        "cli_processes": cli,
        "tasks_ran": sum(sum(s[x] for x in RAN) for s in tasks.values()),
        "tasks_aborted": sum(s["ABORTED"] for s in tasks.values()),
        "tasks_cached": sum(s["CACHED"] for s in tasks.values()),
        "published_files": len(published),
        "published_bytes": sum(size for _, size in published),
        "stored_files": len(stored),
        "stored_bytes": sum(size for _, size in stored),
        "folder_markers": markers,
        "outdir": outdir,
        "unsampled_processes": missing,
    }


def fmt(n: float) -> str:
    return f"{round(n):,}"


def render(name: str, results: dict, profiles: dict[str, Profile], tier1: float, tier2: float,
           source: str, bin_objects: int) -> str:
    today = results["today"]
    lines = [f"# S3 requests: {name}", ""]
    lines.append(f"Tasks run on Batch: {fmt(today['tasks_ran'])} (from the {source}); "
                 f"aborted {fmt(today['tasks_aborted'])}; cached or stored {fmt(today['tasks_cached'])}.")
    lines.append(f"Published by the control computer: {fmt(today['published_files'])} files, "
                 f"{today['published_bytes'] / 1e6:,.0f} MB. Written by tasks to storeDir folders: "
                 f"{fmt(today['stored_files'])} files, {today['stored_bytes'] / 1e6:,.0f} MB. "
                 f"Folder markers in the listing: {fmt(today['folder_markers'])}.")
    lines.append(f"`bin` scripts each task downloads: {bin_objects}.")
    lines += ["", "## Requests today, by step", "",
              "| Where | Step | " + " | ".join(TYPES) + " | Total | Share |",
              "| --- | --- | " + " | ".join("---:" for _ in TYPES) + " | ---: | ---: |"]
    grand = today["worker_total"] + today["driver_total"]
    for where in ("worker", "driver"):
        rows = sorted(today[where].items(), key=lambda item: -sum(item[1].values()))
        for step, counts in rows:
            total = sum(counts.values())
            lines.append(f"| {'Task' if where == 'worker' else 'Control computer'} | {step} | "
                         + " | ".join(fmt(counts.get(t, 0)) for t in TYPES)
                         + f" | {fmt(total)} | {100 * total / grand:.0f}% |")
    lines.append(f"| | **All** | | | | | | **{fmt(grand)}** | |")
    lines += ["", "## Ways of moving task files", "",
              "| | Task requests | Control computer requests | Request cost | AWS CLI processes on workers |",
              "| --- | ---: | ---: | ---: | ---: |"]
    for scenario in SCENARIOS:
        r = results[scenario]
        cost = r["tier1"] * tier1 / 1000 + r["tier2"] * tier2 / 1000
        lines.append(f"| {SCENARIO_NAMES[scenario]} | {fmt(r['worker_total'])} | {fmt(r['driver_total'])} | "
                     f"${cost:,.2f} | {fmt(r['cli_processes'])} |")
    lines += ["", f"Request cost uses ${tier1} per 1,000 PUT, COPY and LIST requests and ${tier2} per 1,000 "
                  "GET and HEAD requests (S3 Standard, us-west-1). Seqera Fusion is not modelled: it replaces "
                  "the task side with its own client, whose request pattern is not published, and leaves the "
                  "control computer's requests as they are.", "",
              "## Sampled processes", "",
              "| Process | Samples | Files staged | Output patterns | Objects written | .command.env | storeDir |",
              "| --- | ---: | ---: | ---: | ---: | --- | --- |"]
    for process in sorted(profiles):
        p = profiles[process]
        lines.append(f"| {process} | {p.samples} | {p.staged:g} | {p.patterns:g} | "
                     f"{'-' if p.uploaded is None else f'{p.uploaded:g}'} | {'yes' if p.env else ''} | "
                     f"{'yes' if p.store_dir else ''} |")
    if today["unsampled_processes"]:
        lines += ["", "Processes with no sampled wrapper (default profile used): "
                  + ", ".join(today["unsampled_processes"]) + "."]
    lines += ["", "Counted: tasks, published files and bytes, staged files, output patterns, control files and "
                  "objects per sampled task. Estimated: the requests behind each step (README.md). The control "
                  "computer's folder markers assume one marker per family and folder.", ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("trace", type=Path, help="Nextflow trace, or nextflow.log while the run is going")
    parser.add_argument("--listing", type=Path, required=True, help="aws s3 ls --recursive of the results folder")
    parser.add_argument("--wrappers", type=Path, required=True, help="folder of sampled .command.run (+ .ls) files")
    parser.add_argument("--bin-objects", type=int, default=None,
                        help="objects in the run's uploaded bin folder (default: files in this repo's bin/)")
    parser.add_argument("--tier1-price", type=float, default=0.0055, help="USD per 1,000 PUT/COPY/LIST requests")
    parser.add_argument("--tier2-price", type=float, default=0.00044, help="USD per 1,000 GET/HEAD requests")
    parser.add_argument("--report", type=Path, help="write the Markdown report here")
    parser.add_argument("--json", type=Path, help="write the numbers as JSON here")
    args = parser.parse_args(argv)
    if args.bin_objects is None:
        args.bin_objects = sum(1 for p in (Path(__file__).resolve().parents[2] / "bin").rglob("*") if p.is_file())
    tasks, source = read_tasks(args.trace)
    objects = read_listing(args.listing)
    profiles = read_profiles(args.wrappers)
    results = {s: estimate(tasks, objects, profiles, args.bin_objects, s) for s in SCENARIOS}
    report = render(args.trace.name, results, profiles, args.tier1_price, args.tier2_price, source, args.bin_objects)
    if args.report:
        args.report.write_text(report)
    if args.json:
        args.json.write_text(json.dumps(results, indent=1))
    sys.stdout.write(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
