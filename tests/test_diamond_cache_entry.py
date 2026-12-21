"""Packing a DIAMOND hit table for the search cache and unpacking it under new species numbers."""
import gzip
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "diamond_cache_entry.sh"


def run(*args):
    return subprocess.run([str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def write(path, text):
    path.write_bytes(gzip.compress(text.encode()))


def read(path):
    return gzip.decompress(path.read_bytes()).decode()


HITS = (
    "12_0\t3_40\t98.5\t120\t2\t0\t1\t120\t1\t120\t1.2e-80\t250\n"
    "12_7\t3_4\t31.0\t88\t60\t1\t5\t92\t10\t97\t0.003\t40.4\n"
    "12_10\t3_0\t100\t1\t0\t0\t1\t1\t1\t1\t2.5\t\n"
)


def test_unpacking_under_new_numbers_changes_only_the_species_numbers(tmp_path):
    write(tmp_path / "Blast12_3.txt.gz", HITS)
    assert run("pack", tmp_path / "Blast12_3.txt.gz", 12, 3, tmp_path / "entry.txt.gz").returncode == 0
    assert read(tmp_path / "entry.txt.gz").splitlines()[0].split("\t")[:2] == ["0", "40"]
    assert run("unpack", tmp_path / "entry.txt.gz", 5, 0, tmp_path / "Blast5_0.txt.gz").returncode == 0
    expected = HITS.replace("12_", "5_").replace("\t3_", "\t0_")
    assert read(tmp_path / "Blast5_0.txt.gz") == expected
    assert run("unpack", tmp_path / "entry.txt.gz", 12, 3, tmp_path / "again.txt.gz").returncode == 0
    assert read(tmp_path / "again.txt.gz") == HITS


def test_self_search_and_empty_table(tmp_path):
    write(tmp_path / "self.gz", "4_1\t4_1\t100\n4_1\t4_2\t50\n")
    assert run("pack", tmp_path / "self.gz", 4, 4, tmp_path / "entry.gz").returncode == 0
    assert run("unpack", tmp_path / "entry.gz", 9, 9, tmp_path / "out.gz").returncode == 0
    assert read(tmp_path / "out.gz") == "9_1\t9_1\t100\n9_1\t9_2\t50\n"
    write(tmp_path / "empty.gz", "")
    assert run("pack", tmp_path / "empty.gz", 1, 2, tmp_path / "empty_entry.gz").returncode == 0
    assert read(tmp_path / "empty_entry.gz") == ""


@pytest.mark.parametrize("line", ["2_1\t3_1\t50\n", "1_1\t2_1\t50\n", "11_1\t3_1\t50\n"])
def test_packing_refuses_hits_from_other_species(tmp_path, line):
    write(tmp_path / "hits.gz", line)
    result = run("pack", tmp_path / "hits.gz", 1, 3, tmp_path / "entry.gz")
    assert result.returncode != 0 and "Unexpected protein IDs" in result.stderr
    assert not (tmp_path / "entry.gz").exists()


def test_a_truncated_entry_is_refused(tmp_path):
    write(tmp_path / "hits.gz", HITS * 50)
    run("pack", tmp_path / "hits.gz", 12, 3, tmp_path / "entry.gz")
    data = (tmp_path / "entry.gz").read_bytes()
    (tmp_path / "entry.gz").write_bytes(data[: len(data) // 2])
    assert run("unpack", tmp_path / "entry.gz", 1, 2, tmp_path / "out.gz").returncode != 0
    assert not (tmp_path / "out.gz").exists()
