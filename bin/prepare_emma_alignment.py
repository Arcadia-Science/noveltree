#!/usr/bin/env python3
"""Keep the complete EMMA alignment when masking query-only insertion columns."""
import json
import os
import sys

import numpy as np

from pigz_writer import pigz_writer


def prepare(full, masked, archive, report, cpus=1):
    with open(report) as handle:
        details = json.load(handle)
    details["output"] = masked
    details["insertions"] = "remove"
    if details["insertion_only_columns"]:
        details["full_alignment"] = archive
    with open(report, "w") as handle:
        json.dump(details, handle, indent=2)
    if not details["insertion_only_columns"]:
        os.replace(full, masked)
        return

    # The aligner writes one sequence per line. Only query-only residues are lowercase.
    keep = np.zeros(details["columns"], dtype=bool)
    with open(full, "rb") as src:
        with pigz_writer(archive, max(1, int(cpus) - 1)) as dst:
            for line in src:
                dst.write(line)
                if not line.startswith(b">"):
                    row = np.frombuffer(line.rstrip(), dtype=np.uint8)
                    keep |= (row >= ord("A")) & (row <= ord("Z"))
        src.seek(0)
        with open(masked, "wb") as dst:
            for line in src:
                if line.startswith(b">"):
                    dst.write(line)
                else:
                    dst.write(np.frombuffer(line.rstrip(), dtype=np.uint8)[keep].tobytes() + b"\n")


if __name__ == "__main__":
    prepare(*sys.argv[1:])
