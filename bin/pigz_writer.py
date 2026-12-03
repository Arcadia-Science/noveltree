"""Stream a single gzip file and publish it only after pigz exits successfully."""
from contextlib import contextmanager
from pathlib import Path
import subprocess
import tempfile


@contextmanager
def pigz_writer(path, workers, *, text=False):
    path = Path(path)
    if workers < 1:
        raise ValueError("pigz requires at least one worker")
    with tempfile.TemporaryDirectory(dir=path.parent) as scratch:
        compressed = Path(scratch) / "output.gz"
        with compressed.open("wb") as output:
            cmd = ["pigz", "-1", "-n", "-p", str(workers), "-c"]
            with subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=output, text=text) as proc:
                with proc.stdin as stream:
                    yield stream
                if proc.wait():
                    raise subprocess.CalledProcessError(proc.returncode, cmd)
        compressed.replace(path)
