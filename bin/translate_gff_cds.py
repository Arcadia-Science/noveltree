"""Recover proteins from NCBI genomic sequence and annotated coding features."""

from collections import defaultdict
from filter_isoforms_gff3 import parse_attributes


def translate(assembly, annotation, output):
    from Bio import SeqIO
    from Bio.Data import CodonTable
    from Bio.Seq import Seq

    segments = defaultdict(list)
    excluded = {}
    with annotation.open() as handle:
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
            if any(
                key in attrs
                for key in ("pseudo", "pseudogene", "exception", "transl_except")
            ):
                excluded[protein] = "pseudogene or exceptional translation"
                continue
            segments[protein].append(
                (
                    seqid,
                    strand,
                    int(start),
                    int(end),
                    int(phase),
                    int(attrs.get("transl_table", ("1",))[0]),
                    "partial" in attrs,
                )
            )
    genome = SeqIO.index(str(assembly), "fasta")
    count = 0
    try:
        with output.open("w") as handle:
            cached_id, seq = None, None
            for protein, cds in sorted(
                segments.items(), key=lambda entry: entry[1][0][0]
            ):
                if protein in excluded:
                    continue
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
                partial = any(row[-1] for row in cds)
                for i, (_, _, start, end, phase, _, _) in enumerate(
                    sorted(cds, key=lambda r: r[2], reverse=strand == "-")
                ):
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
                    not partial
                    and str(dna[:3]).upper()
                    in CodonTable.unambiguous_dna_by_id[table].start_codons
                ):
                    aa = "M" + aa[1:]
                handle.write(f">{protein}\n{aa}\n")
                count += 1
    finally:
        genome.close()
    if not count:
        raise ValueError("No translatable annotated CDS")
    return {"translated_proteins": count, "excluded_cds": excluded}
