#!/usr/bin/env python3
"""Compute properties for surviving proteins and record counts for downstream tasks."""

import argparse
import csv
import subprocess
from pathlib import Path


def prepare_properties(family, fasta, msa):
    survivors = set()
    columns = 0
    records = 0
    with msa.open() as stream:
        for line in stream:
            if line.startswith(">"):
                survivors.add(line[1:].split()[0])
                records += 1
            elif records == 1:
                columns += len(line.rstrip("\r\n"))
    if columns == 0:
        raise ValueError(f"Empty first alignment record in {msa}")

    filtered = Path(f"{family}_filtered.fa")
    with fasta.open() as source, filtered.open("w") as output:
        keep = False
        for line in source:
            if line.startswith(">"):
                keep = line[1:].split()[0] in survivors
            if keep:
                output.write(line)

    subprocess.run(["genefam_aa_summaries.py", str(filtered)], check=True)
    summaries = Path("aa-summary-stats/per-family-summaries/aa-physical-properties")
    species = set()
    proteins = 0
    with (summaries / f"{family}_summary_statistics.csv").open(newline="") as stream:
        rows = csv.reader(stream)
        next(rows)
        for row in rows:
            proteins += 1
            species.add(row[0].rsplit("_", 1)[0])

    counts = Path("family-counts")
    counts.mkdir(exist_ok=True)
    with (counts / f"{family}.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["alignment_columns", "proteins", "species"])
        writer.writerow([columns, proteins, len(species)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family")
    parser.add_argument("fasta", type=Path)
    parser.add_argument("msa", type=Path)
    args = parser.parse_args()
    prepare_properties(args.family, args.fasta, args.msa)
