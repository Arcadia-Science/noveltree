import csv
import gzip
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from filter_isoforms_gff3 import filter_proteome, parse_attributes
from extract_ncbi_proteome import extract
from check_samplesheet import check_samplesheet
from filter_isoforms import extract_gene_id, filter_isoforms


def feature(kind, attributes, start=1):
    return f"chr1\tNCBI\t{kind}\t{start}\t100\t.\t+\t0\t{attributes}\n"


def run_filter(tmp_path, proteins, annotation, compressed=False):
    fasta, gff = tmp_path / "input.faa", tmp_path / "annotation.gff3"
    fasta.write_text(proteins)
    if compressed:
        # Magic-byte detection also works after Nextflow stageAs removes .gz.
        with gzip.open(gff, "wt") as handle:
            handle.write(annotation)
    else:
        gff.write_text(annotation)
    return filter_proteome(fasta, gff, tmp_path / "out.fa", tmp_path / "ledger.tsv",
                           tmp_path / "qc.json", "Test-species")


def test_longest_ties_multiexon_ancestry_and_identical_distinct_genes(tmp_path):
    annotation = (
        feature("CDS", "ID=cds-a;Parent=rna-a;protein_id=XP_a.1", 1)
        + feature("CDS", "ID=cds-a;Parent=rna-a;protein_id=XP_a.1", 50)
        + feature("mRNA", "ID=rna-a;Parent=gene-a")
        + feature("gene", "ID=gene-a;Dbxref=GeneID:1;Name=SHARED")
        + feature("CDS", "Parent=gene-a;protein_id=XP_b.1")
        + feature("CDS", "Parent=gene-a;protein_id=XP_short.1")
        + feature("gene", "ID=gene-b;Dbxref=GeneID:2;Name=SHARED")
        + feature("CDS", "Parent=gene-b;protein_id=XP_other.1")
    )
    result = run_filter(tmp_path, ">XP_b.1\nAAAA\n>XP_a.1 description\nAAAA*\n"
                        ">XP_short.1\nAA\n>XP_other.1\nAAAA\n", annotation, compressed=True)
    assert result["input_proteins"] == 4
    assert result["retained"] == 2
    assert result["removed_isoforms"] == 2
    assert (tmp_path / "out.fa").read_text() == ">XP_a.1 description\nAAAA*\n>XP_other.1\nAAAA\n"
    with (tmp_path / "ledger.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["representative"] == "XP_a.1"
    assert rows[3]["gene_id"] == "GeneID:2"


def test_gff_feature_gene_id_and_escaped_multi_parent(tmp_path):
    assert parse_attributes("ID=a%2Cb;Parent=x,y") == {"ID": ("a,b",), "Parent": ("x", "y")}
    annotation = (feature("gene", "ID=a%2Cb") + feature("mRNA", "ID=t1;Parent=a%2Cb")
                  + feature("mRNA", "ID=t2;Parent=a%2Cb")
                  + feature("CDS", "Parent=t1,t2;protein_id=p"))
    assert run_filter(tmp_path, ">p\nAAA\n", annotation)["retained"] == 1
    assert "gene_feature:a,b" in (tmp_path / "ledger.tsv").read_text()


@pytest.mark.parametrize("protein,annotation,reason", [
    (">p.2\nAAA\n", feature("CDS", "protein_id=p.1;Dbxref=GeneID:1"), "unmapped"),
    (">p\nAAA\n>p\nAAAA\n", feature("CDS", "protein_id=p;Dbxref=GeneID:1"), "duplicate"),
    (">p\nAAA\n", feature("CDS", "protein_id=p;Dbxref=GeneID:1")
     + feature("CDS", "protein_id=p;Dbxref=GeneID:2"), "ambiguous"),
    (">p\nAAA\n", feature("CDS", "Parent=missing;protein_id=p;Dbxref=GeneID:1"), "Missing GFF3 parent"),
    (">p\nAAA\n", feature("mRNA", "ID=t;Parent=t")
     + feature("CDS", "Parent=t;protein_id=p"), "Cycle"),
    (">p\nAAA\n", feature("gene", "ID=g;Dbxref=GeneID:1")
     + feature("CDS", "Parent=g;protein_id=p;Dbxref=GeneID:2"), "conflicting"),
    (">p\n\n", feature("CDS", "protein_id=p;Dbxref=GeneID:1"), "empty_protein"),
])
def test_strict_failures_are_audited(tmp_path, protein, annotation, reason):
    with pytest.raises(ValueError, match=reason):
        run_filter(tmp_path, protein, annotation)
    assert not (tmp_path / "out.fa").exists()
    assert json.loads((tmp_path / "qc.json").read_text())["status"] == "failed"
    assert reason in (tmp_path / "ledger.tsv").read_text()


def test_conflicting_feature_definitions_fail(tmp_path):
    with pytest.raises(ValueError, match="Conflicting definitions"):
        run_filter(tmp_path, ">p\nAA\n", feature("gene", "ID=g;Dbxref=GeneID:1")
                   + feature("gene", "ID=g;Dbxref=GeneID:2"))


def test_ncbi_pair_selection_and_missing_annotation(tmp_path):
    root = tmp_path / "ncbi_dataset" / "data"
    assembly = root / "GCF_123.2"
    assembly.mkdir(parents=True)
    (root / "assembly_data_report.jsonl").write_text('{"accession":"GCF_123.2"}\n')
    (assembly / "protein.faa").write_text(">p\nAA\n")
    paths = (tmp_path / "p.fa", tmp_path / "g.gff", tmp_path / "meta.json")
    with pytest.raises(ValueError, match=r"supplied protein.faa for GCF_123.2.*GFF3 annotation"):
        extract(tmp_path, "GCF_123", *paths)
    (assembly / "genomic.gff").write_text("##gff-version 3\n")
    extract(tmp_path, "GCF_123", *paths)
    assert json.loads(paths[-1].read_text())["resolved_accession"] == "GCF_123.2"
    with pytest.raises(ValueError, match="exactly one"):
        extract(tmp_path, "GCF_123.1", *paths)


def test_samplesheet_quoted_annotations_and_old_columns(tmp_path):
    source, output = tmp_path / "samples.csv", tmp_path / "checked.csv"
    source.write_text('species,input_data,input_type,annotation_gff3,filter_isoforms\n'
                      'Test_species,input.faa,proteins,"s3://bucket/a,b.gff3.gz",yes\nZ-other,input.fa,proteins,,no\n')
    check_samplesheet(source, output)
    with output.open() as handle:
        row = next(csv.DictReader(handle))
    assert row["species"] == "Test-species"
    assert row["annotation_gff3"] == "s3://bucket/a,b.gff3.gz"
    source.write_text("species,input_data,input_type\nTest-species,input.fa,proteins\nZ-other,input.fa,proteins\n")
    check_samplesheet(source, output)
    with output.open() as handle:
        assert next(csv.DictReader(handle))["annotation_gff3"] == ""


def test_annotation_with_transcriptome_is_rejected(tmp_path):
    source = tmp_path / "samples.csv"
    source.write_text("species,input_data,input_type,transdecoder,annotation_gff3\n"
                      "Test-species,input.fna,transcriptome,yes,genes.gff3\n")
    with pytest.raises(SystemExit):
        check_samplesheet(source, tmp_path / "checked.csv")


def test_legacy_brackets_gzip_and_missing_gene_warning(tmp_path, capsys):
    assert extract_gene_id("XP_1 [gene=LOC1]") == "LOC1"
    source = tmp_path / "proteins.data"
    with gzip.open(source, "wt") as handle:
        handle.write(">p1 [gene=LOC1]\nAAAA\n>p2 gene=LOC1\nAA\n>unknown\nAAA\n")
    output = tmp_path / "out.fa"
    filter_isoforms(source, output)
    assert output.read_text().count(">") == 2
    assert "1 proteins have no recognized" in capsys.readouterr().err


def test_split_cds_on_both_strands(tmp_path):
    from translate_gff_cds import translate

    genome = tmp_path / "assembly.fa"
    annotation = tmp_path / "features.gff3"
    output = tmp_path / "proteins.fa"
    genome.write_text(">forward\nATGACCCCAAATAA\n>reverse\nTTATTTGGGGTCAT\n")
    annotation.write_text(
        "forward\tx\tCDS\t1\t4\t.\t+\t0\tprotein_id=p\n"
        "forward\tx\tCDS\t10\t14\t.\t+\t2\tprotein_id=p\n"
        "reverse\tx\tCDS\t1\t5\t.\t-\t2\tprotein_id=q\n"
        "reverse\tx\tCDS\t11\t14\t.\t-\t0\tprotein_id=q\n"
    )
    assert translate(genome, annotation, output)["translated_proteins"] == 2
    assert output.read_text() == ">p\nMK\n>q\nMK\n"


def test_missing_proteome_uses_cds_ids_and_records_source(tmp_path):
    root = tmp_path / "ncbi_dataset" / "data"
    assembly = root / "GCF_123.2"
    assembly.mkdir(parents=True)
    (root / "assembly_data_report.jsonl").write_text('{"accession":"GCF_123.2"}\n')
    (assembly / "genomic.fna").write_text(">chr\nATGAAATAA\n")
    (assembly / "genomic.gff").write_text(
        "chr\t.\tCDS\t1\t9\t.\t+\t0\tID=cds1;Dbxref=GeneID:1\n"
    )
    protein, annotation, metadata = [tmp_path / n for n in ("p.fa", "g.gff", "meta.json")]
    extract(tmp_path, "GCF_123.2", protein, annotation, metadata)
    assert protein.read_text() == ">cds1\nMK\n"
    assert json.loads(metadata.read_text())["protein_source"] == "translated_cds"
    report = filter_proteome(protein, annotation, tmp_path / "selected.fa",
                             tmp_path / "ledger.tsv", tmp_path / "qc.json", "sp")
    assert report["retained"] == 1

    (assembly / "protein.faa").write_text(">published\nMGT\n")
    extract(tmp_path, "GCF_123.2", protein, annotation, metadata)
    assert protein.read_text() == ">published\nMGT\n"
    assert json.loads(metadata.read_text())["protein_source"] == "distributed"

@pytest.mark.parametrize(("genome", "gff", "expected"), [
    (False, False, ("GFF3 annotation", "genome FASTA")),
    (True, False, ("GFF3 annotation",)),
    (False, True, ("genome FASTA",)),
    (True, True, ("No translatable annotated CDS",)),
])
def test_missing_protein_explains_fallback_failure(tmp_path, genome, gff, expected):
    root = tmp_path / "ncbi_dataset" / "data"
    assembly = root / "GCA_123.1"
    assembly.mkdir(parents=True)
    (root / "assembly_data_report.jsonl").write_text('{"accession":"GCA_123.1"}\n')
    (assembly / "protein.faa").touch()
    if genome:
        (assembly / "genomic.fna").write_text(">chr\nATGAAATAA\n")
    if gff:
        (assembly / "genomic.gff").write_text("##gff-version 3\n")
    with pytest.raises(ValueError) as failure:
        extract(tmp_path, "GCA_123", tmp_path / "out.fa", tmp_path / "out.gff", tmp_path / "meta")
    message = str(failure.value)
    assert all(part in message for part in ("GCA_123.1", "no nonempty protein.faa", *expected))


@pytest.mark.parametrize("accession", ["WP_123456789.1", "shared-product"])
def test_shared_accession_maps_to_two_loci_on_both_routes(tmp_path, accession):
    from translate_gff_cds import translate
    annotation = tmp_path / "features.gff"
    annotation.write_text(
        "chr\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n"
        "chr\t.\tgene\t10\t18\t.\t-\t.\tID=g2\n"
        f"chr\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=g1;protein_id={accession}\n"
        f"chr\t.\tCDS\t10\t18\t.\t-\t0\tID=c2;Parent=g2;protein_id={accession}\n"
    )
    genome, translated, distributed = [tmp_path / p for p in ("genome", "translated", "published")]
    genome.write_text(">chr\nATGAAATAATTATTTCAT\n")
    distributed.write_text(f">{accession}\nMK\n")
    translate(genome, annotation, translated)
    for src in (distributed, translated):
        out = tmp_path / "out"
        report = filter_proteome(src, annotation, out, tmp_path / "ledger", tmp_path / "qc", "sp")
        assert report["retained"] == report["mapped_genes"] == 2
        assert out.read_text().count("\nMK\n") == 2
        with (tmp_path / "ledger").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert {row["source_protein_id"] for row in rows} == {accession}
        assert {row["protein_id"] for row in rows} == {accession + ".locus.c1", accession + ".locus.c2"}
    genome.write_text(">chr\nATGAAATAATTACCCCAT\n")
    original = translated.read_bytes()
    with pytest.raises(ValueError, match="translate to different proteins"):
        translate(genome, annotation, translated)
    assert translated.read_bytes() == original


@pytest.mark.parametrize("strand,dna,ranges", [
    ("+", "GTGAAATAA", "end_range=9,."),
    ("-", "TTATTTCAC", "start_range=.,1"),
])
def test_three_prime_partial_cds_preserves_alternative_start(tmp_path, strand, dna, ranges):
    from translate_gff_cds import translate
    genome, annotation, output = [tmp_path / x for x in ("genome", "gff", "out")]
    genome.write_text(f">chr\n{dna}\n")
    annotation.write_text(f"chr\t.\tCDS\t1\t9\t.\t{strand}\t0\tID=c;transl_table=11;partial=true;{ranges}\n")
    translate(genome, annotation, output)
    assert output.read_text() == ">c\nMK\n"

def test_extraction_preserves_isoforms_and_copies_before_optional_filtering(tmp_path):
    from filter_isoforms_gff3 import fasta_records

    root = tmp_path / "ncbi_dataset" / "data"
    accession = "GCF_123.2"
    assembly = root / accession
    assembly.mkdir(parents=True)
    (root / "assembly_data_report.jsonl").write_text(json.dumps({"accession": accession}) + "\n")
    (assembly / "genomic.fna").write_text(">chr\nATGAAATAAATGAAATAAATGAAACCCTAA\n")
    override = tmp_path / "override.gff3.gz"
    with gzip.open(override, "wt") as handle:
        for start, end, protein, gene in [(1, 9, "p", 1), (10, 18, "p", 2), (19, 30, "q", 1)]:
            handle.write(f"chr\t.\tCDS\t{start}\t{end}\t.\t+\t0\t"
                         f"ID=c{start};protein_id={protein};Dbxref=GeneID:{gene}\n")
    published = assembly / "protein.faa"
    published.write_text(">p\nMK\n>q\nMKP\n")
    output, metadata = tmp_path / "proteins.fa", tmp_path / "metadata.json"
    for route in ("distributed", "translated_cds"):
        extract(tmp_path, accession, output, None, metadata, annotation_override=override)
        assert json.loads(metadata.read_text())["protein_source"] == route
        assert {h.split()[0]: s for h, s in fasta_records(output)} == {
            "p.locus.c1": "MK", "p.locus.c10": "MK", "q": "MKP",
        }
        selected = tmp_path / "selected.fa"
        filter_proteome(output, override, selected, tmp_path / "ledger", tmp_path / "qc", "sp")
        assert {h.split()[0] for h, _ in fasta_records(selected)} == {"q", "p.locus.c10"}
        published.unlink(missing_ok=True)


def test_separate_cds_ids_on_one_transcript_form_one_protein(tmp_path):
    from filter_isoforms_gff3 import expand_distributed, fasta_records
    from translate_gff_cds import translate

    gff = tmp_path / "genes.gff3"
    gff.write_text(
        "chr\t.\tgene\t1\t14\t.\t+\t.\tID=g\n"
        "chr\t.\tmRNA\t1\t14\t.\t+\t.\tID=t;Parent=g\n"
        "chr\t.\tCDS\t1\t4\t.\t+\t0\tID=e1;protein_id=p;Parent=t\n"
        "chr\t.\tCDS\t10\t14\t.\t+\t2\tID=e2;protein_id=p;Parent=t\n"
    )
    genome, protein = tmp_path / "genome", tmp_path / "protein"
    genome.write_text(">chr\nATGACCCCAAATAA\n")
    protein.write_text(">p\nMK\n")
    for run, source in ((expand_distributed, protein), (translate, genome)):
        output = tmp_path / "out"
        run(source, gff, output)
        assert list(fasta_records(output)) == [("p", "MK")]
