"""Opt-in proteome preprocessing container integration checks."""
import csv
import gzip
import json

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
    samplesheet = tmp_path / "samples.csv"
    with samplesheet.open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["species", "input_data", "input_type", "filter_isoforms", "annotation_gff3"])
        writer.writerow(["Annotated-species", str(proteins), "proteins", "yes", str(annotation)])
        writer.writerow(["Legacy-species", str(legacy), "proteins", "yes", ""])
    results = tmp_path / "results"
    invoke(tmp_path, "inputs.nf", results, ["--input", str(samplesheet)])
    final = results / "preprocessing" / "final_proteomes"
    assert (final / "Annotated-species.fa").read_text().count(">") == 2
    assert (final / "Legacy-species.fa").read_text().count(">") == 1
    qc = json.loads((results / "preprocessing" / "isofiltered" / "Annotated-species_isoform_qc.json").read_text())
    assert qc["retained"] == 2
    assert qc["removed_isoforms"] == 1


def test_changed_annotation_stops_before_reusing_orthofinder(tmp_path):
    import hashlib

    def published_files(directory):
        return {p.relative_to(directory): hashlib.sha256(p.read_bytes()).hexdigest()
                for p in directory.rglob('*') if p.is_file()}

    seq = "MDEAFGHIHKLMNPQRSTVWY"
    proteins = tmp_path / "input.faa"
    proteins.write_text(f">p1\n{seq}\n>p2\n{seq}A\n")
    annotation = tmp_path / "input.gff3"
    annotation.write_text("chr\t.\tCDS\t1\t63\t.\t+\t0\tprotein_id=p1;Dbxref=GeneID:1\n"
                          "chr\t.\tCDS\t64\t129\t.\t+\t0\tprotein_id=p2;Dbxref=GeneID:1\n")
    sheet = tmp_path / "inputs.csv"
    with sheet.open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["species", "input_data", "input_type", "filter_isoforms", "annotation_gff3"])
        for species in ["A", "B", "C", "D"]:
            writer.writerow([species, str(proteins), "proteins", "yes", str(annotation)])
    args = ["--input", str(sheet)]
    results = tmp_path / "results"
    invoke(tmp_path, "input_reuse.nf", results, args)
    assert list((results / "orthofinder/prep").rglob("SequenceIDs.txt"))
    original_sheet = sheet.read_text()
    before = published_files(results)
    proteins = proteins.rename(tmp_path / "relocated.faa")
    annotation = annotation.rename(tmp_path / "relocated.gff3")
    sheet.write_text(original_sheet.replace("input.faa", proteins.name).replace("input.gff3", annotation.name))
    invoke(tmp_path, "input_reuse.nf", results, args)
    assert published_files(results) == before
    annotation.write_text(annotation.read_text().replace("p2;Dbxref=GeneID:1", "p2;Dbxref=GeneID:2"))
    msg = invoke(tmp_path, "input_reuse.nf", results, ["-resume", *args], expect_success=False)
    assert "Use a new --outdir" in msg
    assert published_files(results) == before
    fresh = tmp_path / "revised"
    invoke(tmp_path, "input_reuse.nf", fresh, ["-resume", *args])
    for directory, expected in ((results, 4), (fresh, 8)):
        ids = next((directory / "orthofinder/prep").rglob("SequenceIDs.txt"))
        assert len(ids.read_text().splitlines()) == expected
