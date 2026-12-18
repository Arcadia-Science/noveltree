#!/usr/bin/env python3
"""Pin benchmark inputs to a fixed S3 location, or check that they are unchanged.

Benchmark runs must read the same input files every time. This script copies
each source file to one folder per benchmark set and records its size and
ETag in a manifest. `verify` re-reads that metadata from S3 and fails if any
file is missing or different, so a run never starts on drifted inputs.

    bench/snapshot_inputs.py snapshot SOURCES.tsv \
        --dest s3://arcadia-noveltree/bench/inputs/medium \
        --manifest bench/medium/manifest.tsv
    bench/snapshot_inputs.py verify bench/medium/manifest.tsv

SOURCES.tsv has two tab-separated columns with a header: name, source. The
snapshot of each source is DEST/NAME plus the source's file extension, so a
name may include a folder (OG0000023/OG0000023_dated). Sources are s3:// URIs;
copies stay inside S3 (no download). An existing snapshot is never overwritten.
Requires the AWS CLI and credentials that can read the sources and write
the destination.
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import PurePosixPath

MANIFEST_FIELDS = ["name", "snapshot", "bytes", "etag", "source"]


def split_s3(uri: str) -> tuple[str, str]:
    if not uri.startswith("s3://"):
        raise ValueError(f"Expected an s3:// URI, got {uri!r}")
    bucket, _, key = uri[5:].partition("/")
    if not bucket or not key:
        raise ValueError(f"Incomplete S3 URI: {uri!r}")
    return bucket, key


def head(uri: str) -> dict | None:
    bucket, key = split_s3(uri)
    result = subprocess.run(
        ["aws", "s3api", "head-object", "--bucket", bucket, "--key", key, "--output", "json"],
        capture_output=True,
        text=True,
    )
    if result.returncode != 0:
        if "Not Found" in result.stderr or "404" in result.stderr:
            return None
        raise RuntimeError(f"head-object failed for {uri}: {result.stderr.strip()}")
    meta = json.loads(result.stdout)
    return {"bytes": int(meta["ContentLength"]), "etag": meta["ETag"].strip('"')}


def snapshot(sources_path: str, dest: str, manifest_path: str) -> int:
    dest = dest.rstrip("/")
    rows = []
    with open(sources_path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            name, source = row["name"].strip(), row["source"].strip()
            target = f"{dest}/{name}{''.join(PurePosixPath(source).suffixes)}"
            source_meta = head(source)
            if source_meta is None:
                print(f"missing source: {source}", file=sys.stderr)
                return 1
            target_meta = head(target)
            if target_meta is None:
                subprocess.run(["aws", "s3", "cp", source, target, "--only-show-errors"], check=True)
                target_meta = head(target)
            elif target_meta["bytes"] != source_meta["bytes"]:
                print(f"refusing to overwrite {target}: it differs from {source}", file=sys.stderr)
                return 1
            rows.append({"name": name, "snapshot": target, "source": source, **target_meta})
            print(f"{name}\t{target_meta['bytes']}\t{target}")
    with open(manifest_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return 0


def verify(manifest_path: str) -> int:
    problems = 0
    with open(manifest_path, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        meta = head(row["snapshot"])
        if meta is None:
            print(f"MISSING  {row['snapshot']}", file=sys.stderr)
            problems += 1
        elif meta["bytes"] != int(row["bytes"]) or meta["etag"] != row["etag"]:
            print(f"CHANGED  {row['snapshot']}", file=sys.stderr)
            problems += 1
    print(f"{len(rows) - problems}/{len(rows)} inputs match {manifest_path}")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    snap = sub.add_parser("snapshot", help="copy sources to a fixed location and write a manifest")
    snap.add_argument("sources")
    snap.add_argument("--dest", required=True)
    snap.add_argument("--manifest", required=True)
    ver = sub.add_parser("verify", help="check snapshot files still match a manifest")
    ver.add_argument("manifest")
    args = parser.parse_args(argv)
    if args.command == "snapshot":
        return snapshot(args.sources, args.dest, args.manifest)
    return verify(args.manifest)


if __name__ == "__main__":
    sys.exit(main())
