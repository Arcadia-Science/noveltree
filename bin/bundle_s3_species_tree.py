#!/usr/bin/env python3
"""Collect version-checked S3 trees and maps into one portable species-tree archive."""

import io
import json
import re
import shutil
import sys
import tarfile
import tempfile
from collections import defaultdict, deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def fetch(client, source, destination):
    bucket, key, etag = source
    response = client.get_object(Bucket=bucket, Key=key, IfMatch=etag)
    with response["Body"] as body, destination.open("wb") as handle:
        shutil.copyfileobj(body, handle, length=1024 * 1024)
    if not destination.stat().st_size:
        raise ValueError(f"Empty species-tree input: s3://{bucket}/{key}")


def write_archive(manifest, output, client):
    shards = defaultdict(dict)
    files = []
    families = set()
    with manifest.open() as rows:
        for row in rows:
            shard, tree, mapping = json.loads(row)
            tree_name, map_name = (source[1].rsplit("/", 1)[-1] for source in (tree, mapping))
            og = tree_name.partition("_")[0]
            if (not re.fullmatch(r"[0-9]{8,}", shard) or not re.fullmatch(r"OG[0-9]+", og)
                    or not tree_name.endswith(".newick") or not map_name.startswith(og + "_")
                    or not map_name.endswith("_map.link") or og in families):
                raise ValueError(f"Invalid or duplicate species-tree family: {shard}, {tree_name}, {map_name}")
            families.add(og)
            shards[shard][og] = (tree_name, map_name)
            files.extend(((tree_name, tree), (map_name, mapping)))
    if not families:
        raise ValueError("No species-tree families in manifest")

    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        staged = Path(scratch, "bundle.tar")
        with tarfile.open(staged, "w") as archive:
            with ThreadPoolExecutor(max_workers=8) as pool:
                pending = deque()
                for name, source in files:
                    path = Path(scratch, name)
                    pending.append((path, pool.submit(fetch, client, source, path)))
                    if len(pending) == 16:
                        append_download(archive, *pending.popleft())
                for path, future in pending:
                    append_download(archive, path, future)
            for shard, entries in sorted(shards.items()):
                lines = ["orthogroup\tgene_tree\tmapping\n"]
                lines.extend(f"{og}\t{tree}\t{mapping}\n" for og, (tree, mapping) in sorted(entries.items()))
                data = "".join(lines).encode()
                member = tarfile.TarInfo(f"speciesrax_inputs_{shard}.tsv")
                member.size = len(data)
                archive.addfile(member, io.BytesIO(data))
        staged.replace(output)


def append_download(archive, path, future):
    future.result()
    member = tarfile.TarInfo(path.name)
    member.size = path.stat().st_size
    with path.open("rb") as handle:
        archive.addfile(member, handle)
    path.unlink()


if __name__ == "__main__":
    from botocore.config import Config
    from botocore.session import get_session

    client = get_session().create_client("s3", config=Config(max_pool_connections=8,
                                         retries={"mode": "adaptive", "max_attempts": 4}))
    write_archive(Path(sys.argv[1]), Path(sys.argv[2]), client)
