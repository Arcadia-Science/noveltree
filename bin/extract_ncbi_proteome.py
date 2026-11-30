#!/usr/bin/env python3
"""Extract a matched NCBI protein/GFF3 pair using the package assembly report."""
import argparse
import json
from pathlib import Path
import re
import shutil

from filter_isoforms_gff3 import checksum


def extract(directory, accession, protein_output, annotation_output, metadata_output):
    if not re.fullmatch(r'GC[AF]_\d+(\.\d+)?', accession):
        raise ValueError(f'Invalid NCBI assembly accession: {accession}')
    root = directory / 'ncbi_dataset' / 'data'
    with (root / 'assembly_data_report.jsonl').open() as handle:
        reports = [json.loads(line) for line in handle if line.strip()]
    matches = [report for report in reports if report.get('accession') == accession or
               ('.' not in accession and report.get('accession', '').split('.')[0] == accession)]
    if len(matches) != 1:
        raise ValueError(f'Expected exactly one assembly report for {accession}; found {len(matches)}')
    resolved = matches[0]['accession']
    if not re.fullmatch(r'GC[AF]_\d+\.\d+', resolved):
        raise ValueError(f'Invalid resolved assembly accession: {resolved}')
    protein = root / resolved / 'protein.faa'
    annotation = root / resolved / 'genomic.gff'
    has_protein = protein.is_file() and protein.stat().st_size > 0
    has_annotation = annotation.is_file() and annotation.stat().st_size > 0
    metadata = dict(requested_accession=accession, resolved_accession=resolved,
                    assembly_report=matches[0])
    if has_protein:
        if not has_annotation:
            raise ValueError(
                f"NCBI supplied protein.faa for {resolved}, but its GFF3 annotation "
                "(genomic.gff) is missing or empty. Isoform filtering requires a matching GFF3."
            )
        shutil.copyfile(protein, protein_output)
        metadata["protein_source"] = "distributed"
    else:
        from translate_gff_cds import translate

        reason = f"Could not obtain proteins for {resolved}. The NCBI package has no nonempty protein.faa."
        assemblies = [p for p in (root / resolved).glob("*genomic.fna")
                      if p.is_file() and p.stat().st_size > 0]
        missing = []
        if not has_annotation:
            missing.append("GFF3 annotation (genomic.gff)")
        if not assemblies:
            missing.append("genome FASTA (*genomic.fna)")
        if missing:
            raise ValueError(f"{reason} Translation requires the following missing or empty files: "
                             + " and ".join(missing) + ".")
        if len(assemblies) != 1:
            raise ValueError(f"{reason} Translation requires one genome FASTA, "
                             f"but the package contains {len(assemblies)}.")
        try:
            metadata.update(translate(assemblies[0], annotation, protein_output))
        except (ValueError, KeyError) as error:
            raise ValueError(f"{reason} Could not translate the annotated CDS: {error}") from error
        metadata.update(protein_source="translated_cds", genome_sha256=checksum(assemblies[0]))
    metadata["annotation_sha256"] = checksum(annotation)
    metadata["protein_sha256"] = checksum(protein_output)
    shutil.copyfile(annotation, annotation_output)
    metadata_output.write_text(json.dumps(metadata, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    parser.add_argument('--accession', required=True)
    for flag in ('protein-output', 'annotation-output', 'metadata-output'):
        parser.add_argument('--' + flag, type=Path, required=True)
    try:
        extract(**vars(parser.parse_args()))
    except (ValueError, OSError) as error:
        parser.exit(1, f'ERROR: {error}\n')
