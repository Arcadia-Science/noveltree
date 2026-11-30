import gzip
import json
import subprocess
from pathlib import Path


def test_query_insertions_are_archived_and_excluded_from_tree_alignment(tmp_path):
    full = tmp_path / "full.fa"
    source = b">backbone\nA--D\n>query\nAcdD\n>short\nA-.D\n"
    full.write_bytes(source)
    report = tmp_path / "report.json"
    report.write_text(json.dumps({"columns": 4, "insertion_only_columns": 2}))
    masked = tmp_path / "tree.fa"
    archive = tmp_path / "full.fa.gz"
    script = Path(__file__).resolve().parents[1] / "bin/prepare_emma_alignment.py"
    subprocess.run([script, full, masked, archive, report], check=True)
    assert gzip.decompress(archive.read_bytes()) == source
    assert masked.read_bytes() == b">backbone\nAD\n>query\nAD\n>short\nAD\n"
