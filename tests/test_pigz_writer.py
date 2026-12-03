import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from pigz_writer import pigz_writer


def test_failed_compression_preserves_existing_archive(tmp_path, monkeypatch):
    executable = tmp_path / "pigz"
    executable.write_text("#!/bin/sh\ncat >/dev/null\nprintf partial\nexit 77\n")
    executable.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path) + os.pathsep + os.environ["PATH"])
    archive = tmp_path / "pairs.tsv.gz"
    archive.write_bytes(b"previous archive")
    with pytest.raises(subprocess.CalledProcessError) as error:
        with pigz_writer(archive, 2) as output:
            output.write(b"new data")
    assert error.value.returncode == 77
    assert archive.read_bytes() == b"previous archive"
    assert set(tmp_path.iterdir()) == {archive, executable}
