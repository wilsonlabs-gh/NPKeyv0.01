"""Protein-word profiles for exploratory searches of a compact BGC catalog."""

import hashlib
import re

from Bio import SeqIO

METHOD = "translated-cds-7mer-jaccard-v1"
WORD_SIZE = 7
STANDARD_AMINO_ACIDS = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")


def read_profiles(path):
    with path.open(encoding="utf-8") as handle:
        record = SeqIO.read(handle, "genbank")
    genes = [(feature.location, proteins[0].upper()) for feature in record.features
             if feature.type == "CDS" and feature.location is not None
             and (proteins := feature.qualifiers.get("translation"))]
    yield _profile("region", record.seq, [[0, len(record)]], [protein for _, protein in genes])
    seen = set()
    for feature in record.features:
        if feature.type != "protocluster" or feature.location is None:
            continue
        parts = tuple((int(part.start), int(part.end)) for part in feature.location.parts)
        if parts in seen:
            continue
        seen.add(parts)
        proteins = [protein for location, protein in genes if all(
            any(start <= int(part.start) and int(part.end) <= end for start, end in parts)
            for part in location.parts)]
        yield _profile("protocluster", feature.extract(record.seq), [list(part) for part in parts], proteins)


def _profile(scope, sequence, segments, proteins):
    words = set()
    for protein in proteins:
        for match in STANDARD_AMINO_ACIDS.finditer(protein):
            words.update(protein[start:start + WORD_SIZE]
                         for start in range(match.start(), match.end() - WORD_SIZE + 1))
    digest = hashlib.sha256(str(sequence).upper().encode("ascii")).hexdigest()
    return {"scope": scope, "segments": segments, "sequence_sha256": digest, "words": words}
