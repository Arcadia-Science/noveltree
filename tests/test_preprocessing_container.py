"""Opt-in proteome preprocessing container integration checks."""
import csv
import gzip
import json
from pathlib import Path

from container_helpers import CONTAINER_TESTS, invoke

pytestmark = CONTAINER_TESTS


def test_gff_preprocessing_keeps_identical_distinct_genes(tmp_path):
    sequence = "ACDEFGHIKLMNPQRSTVWY" * 2
    proteins, annotation = tmp_path / "proteins.faa.gz", tmp_path / "genes,annotation.gff3.gz"
    with gzip.open(proteins, "wt") as handle:
        handle.write(f">p1\n{sequence[:30]}\n>p2\n{sequence}\n>p3\n{sequence}\n")
    with gzip.open(annotation, "wt") as handle:
        for protein, gene in [("p1", 1), ("p2", 1), ("p3", 2)]:
            handle.write(f"chr1\tNCBI\tCDS\t1\t120\t.\t+\t0\tprotein_id={protein};Dbxref=GeneID:{gene}\n")
    legacy = tmp_path / "legacy.fa"
    legacy.write_text(f">a [gene=g1]\n{sequence}\n>b [gene=g2]\n{sequence}\n")
    reference = tmp_path / "reference.fa"
    reference.write_text(f">sp|P00001|FIRST\n{sequence}\n>sp|P00002|SECOND\n{sequence}\n")
    samplesheet = tmp_path / "samples.csv"
    with samplesheet.open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["species", "input_data", "input_type", "filter_isoforms", "annotation_gff3",
                         "reference_proteome", "has_uniprot_ids"])
        writer.writerow(["Annotated-species", proteins, "proteins", "yes", annotation, "no", "no"])
        writer.writerow(["Legacy-species", legacy, "proteins", "yes", "", "no", "no"])
        writer.writerow(["Reference-species", reference, "proteins", "no", "", "yes", "yes"])
    results = tmp_path / "results"
    production = Path(__file__).resolve().parents[1] / "nextflow.config"
    (tmp_path / "nfcore_custom.config").touch()  # Keep optional site profiles local.
    trace_config = tmp_path / "trace.config"
    trace_config.write_text("trace.fields = 'process,tag,cpus,memory'\ntrace.raw = true\n")
    trace = tmp_path / "requests.tsv"
    invoke(tmp_path, "inputs.nf", results, [
        "-c", str(production), "-c", str(trace_config), "-with-trace", str(trace),
        "--input", str(samplesheet), "--preprocess", "true", "--min_protein_length", "2",
        "--max_cpus", "2", "--max_memory", "4 GB", "--custom_config_base", str(tmp_path),
    ])
    final = results / "preprocessing" / "final_proteomes"
    assert (final / "Annotated-species.fa").read_text().count(">") == 2
    assert (final / "Legacy-species.fa").read_text().count(">") == 1
    assert (final / "Reference-species.fa").read_text().count(">") == 2
    with trace.open() as handle:
        requests = {
            row["tag"]: (int(row["cpus"]), int(row["memory"]))
            for row in csv.DictReader(handle, delimiter="\t")
            if row["process"].split(":")[-1] == "PREPROCESS_PROTEOME"
        }
    gib = 1024**3
    assert requests == {
        "Annotated-species": (1, 2 * gib),
        "Reference-species": (1, 2 * gib),
        "Legacy-species": (2, 4 * gib),
    }
    qc = json.loads((results / "preprocessing" / "isofiltered" / "Annotated-species_isoform_qc.json").read_text())
    assert qc["retained"] == 2
    assert qc["removed_isoforms"] == 1
