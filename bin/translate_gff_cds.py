"""Recover proteins from NCBI genomic sequence and annotated coding features."""

from collections import defaultdict
from filter_isoforms_gff3 import (cds_key, check_copy_assignment, locus_names, open_text,
                                 parse_attributes, protein_gene_mapping)
from pathlib import Path
from tempfile import NamedTemporaryFile


def translate(assembly, annotation, output):
    try:
        from Bio import SeqIO
        from Bio.Data import CodonTable
        from Bio.Seq import Seq
    except ImportError as error:
        raise ValueError("CDS translation requires Biopython in the translation container") from error

    segments = defaultdict(list)
    excluded = {}
    with open_text(annotation) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            seqid, _, feature, start, end, _, strand, phase, tags = line.rstrip().split(
                "\t"
            )
            if feature != "CDS":
                continue
            attrs = parse_attributes(tags)
            identifiers = attrs.get("protein_id") or attrs.get("ID")
            if not identifiers or len(identifiers) != 1:
                raise ValueError(
                    f"CDS has no unambiguous identifier at {seqid}:{start}"
                )
            (protein,) = identifiers
            key = cds_key(attrs, protein)
            reasons = [f"{tag}={','.join(attrs[tag])}"
                       for tag in ("pseudo", "pseudogene", "exception", "transl_except")
                       if tag in attrs]
            if reasons:
                excluded[key] = "; ".join(reasons)
                continue
            segments[key].append(
                (
                    seqid,
                    strand,
                    int(start),
                    int(end),
                    int(phase),
                    int(attrs.get("transl_table", ("1",))[0]),
                    "partial" in attrs,
                    ("start_range" if strand == "+" else "end_range") in attrs
                    or ("partial" in attrs and "start_range" not in attrs and "end_range" not in attrs),
                )
            )
    names = locus_names(segments.keys() | excluded.keys())
    mapping, problems, _, _ = protein_gene_mapping(annotation)
    for key in segments.keys() - excluded.keys():
        check_copy_assignment(names[key], key[0], mapping, problems)
    genome = SeqIO.index(str(assembly), "fasta")
    shared_sequences = {}
    count = 0
    temp = None
    try:
        with NamedTemporaryFile(mode="w", dir=output.parent, delete=False) as handle:
            temp = Path(handle.name)
            cached_id, seq = None, None
            for key, cds in sorted(
                segments.items(), key=lambda entry: entry[1][0][0]
            ):
                if key in excluded:
                    continue
                protein = names[key]
                seqid, strand, table = cds[0][0], cds[0][1], cds[0][5]
                if strand not in ("+", "-") or any(
                    (r[0], r[1], r[5]) != (seqid, strand, table) for r in cds
                ):
                    raise ValueError(
                        f"Inconsistent CDS coordinates or code for {protein}"
                    )
                if seqid != cached_id:
                    seq = genome[seqid].seq
                    cached_id = seqid
                length = 0
                pieces = []
                partial = any(row[-2] for row in cds)
                cds.sort(key=lambda r: r[2], reverse=strand == "-")
                complete_start = not cds[0][-1] and cds[0][4] == 0
                for i, (_, _, start, end, phase, _, _, _) in enumerate(cds):
                    if not (1 <= start <= end <= len(seq)) or phase not in (0, 1, 2):
                        raise ValueError(f"Invalid coordinates or frame for {protein}")
                    piece = seq[start - 1 : end]
                    if strand == "-":
                        piece = piece.reverse_complement()
                    if i == 0:
                        piece = piece[phase:]
                    elif phase != (-length) % 3:
                        raise ValueError(f"Inconsistent CDS phase for {protein}")
                    pieces.append(str(piece))
                    length += len(piece)
                dna = Seq("".join(pieces))
                if length % 3 and not partial:
                    raise ValueError(f"Incomplete reading frame for {protein}")
                aa = str(
                    dna[: length - length % 3].translate(table=table)
                ).removesuffix("*")
                if not aa or "*" in aa:
                    raise ValueError(
                        f"Internal stop or empty translation for {protein}"
                    )
                if (
                    complete_start
                    and str(dna[:3]).upper()
                    in CodonTable.unambiguous_dna_by_id[table].start_codons
                ):
                    aa = "M" + aa[1:]
                accession, _ = key
                if protein != accession and shared_sequences.setdefault(accession, aa) != aa:
                    raise ValueError(f"CDS features for {accession} translate to different proteins")
                handle.write(f">{protein}\n{aa}\n")
                count += 1
        if not count:
            raise ValueError("No translatable annotated CDS")
        temp.replace(output)
    finally:
        genome.close()
        if temp is not None:
            temp.unlink(missing_ok=True)
    return {"translated_proteins": count,
            "excluded_cds": {names[key]: reason for key, reason in excluded.items()}}
