"""Parse antiSMASH 8 regions and verify the BGC files passed to BiG-SLiCE."""

from collections import defaultdict
import hashlib
import json
from pathlib import Path
from Bio import SeqIO
from .antismash_evidence import region_annotations
from .io_utils import checksum, digest


def parse_results(results_dir, genome):
    results_dir = Path(results_dir).expanduser().resolve()
    candidates = []
    for path in results_dir.rglob("*.json"):
        raw = path.read_bytes()
        data = json.loads(raw)
        if isinstance(data, dict) and "records" in data and "version" in data:
            candidates.append((path, data, hashlib.sha256(raw).hexdigest()))
    if len(candidates) != 1:
        raise ValueError("Expected one antiSMASH results JSON file.")
    result_path, data, result_sha256 = candidates[0]
    if data.get("schema") != 4 or not str(data["version"]).startswith("8."):
        raise ValueError("Unsupported antiSMASH format; expected version 8, schema 4.")
    if checksum(genome["genbank_path"]) != genome["checksum"]:
        raise ValueError("GenBank no longer matches the stage-1 checksum.")
    with Path(genome["genbank_path"]).open(encoding="utf-8") as handle:
        originals = SeqIO.to_dict(SeqIO.parse(handle, "genbank"))
    evidence = {"regions": [], "gcf_matches": [], "issues": [], "provenance": {
        "genome": genome, "results_dir": str(results_dir), "result_json": str(result_path),
        "antismash_version": data["version"], "result_json_sha256": result_sha256,
        "detector_settings": {}}}
    # Indexed once by filename. This used to be an `rglob` per region, so a genome with 40
    # regions walked the whole results tree 40 times -- seconds each over a mounted drive.
    genbanks = defaultdict(list)
    for path in results_dir.rglob("*.gbk"):
        genbanks[path.name].append(path)
    seen = set()
    try:
        for record in data["records"]:
            sequence_id = record.get("original_id") or record["id"]
            if sequence_id not in originals or sequence_id in seen:
                raise ValueError(f"Unexpected or duplicate result sequence: {sequence_id}")
            if record["seq"]["data"].upper() != str(originals[sequence_id].seq).upper():
                raise ValueError(f"Result sequence differs from the input: {sequence_id}")
            seen.add(sequence_id)
            _regions(record, sequence_id, genome["checksum"], data["version"], genbanks, evidence)
    except (KeyError, TypeError, IndexError) as exc:
        raise ValueError(f"Malformed antiSMASH structured results: {exc}") from exc
    if seen != set(originals):
        raise ValueError("antiSMASH results do not contain every input sequence.")
    return evidence


def _regions(record, sequence_id, genome_checksum, version, genbanks, evidence):
    detector = record["modules"].get("antismash.detection.hmm_detection", {})
    settings = {"strictness": detector.get("strictness"),
                "enabled_types": sorted(detector.get("enabled_types", [])),
                "multipliers": detector.get("rule_results", {}).get("multipliers")}
    evidence["provenance"]["detector_settings"][sequence_id] = settings
    qualifiers = {}
    for feature in record["features"]:
        if feature["type"] == "region":
            details = feature["qualifiers"]
            qualifiers[int(details["region_number"][0])] = details
    sequence = record["seq"]["data"]
    sequence_sha256 = hashlib.sha256(sequence.upper().encode()).hexdigest()
    annotations = region_annotations(record)
    for number, area in enumerate(record["areas"], start=1):
        start, end = area["start"], area["end"]
        if not (0 <= start < len(sequence) and 0 < end <= len(sequence)) or start == end:
            raise ValueError(f"Invalid region coordinates in {sequence_id}.")
        segments = [[start, end]] if start < end else [[start, len(sequence)], [0, end]]
        details = qualifiers.get(number, {})
        identity = [genome_checksum, sequence_id, segments, version, settings,
                    details.get("rules", [])]
        region_id = digest(identity)
        files = genbanks[f"{record['id']}.region{number:03d}.gbk"]
        if len(files) != 1:
            raise ValueError(f"Expected one region GenBank for {sequence_id}, region {number}.")
        with files[0].open(encoding="utf-8") as handle:
            bgc = SeqIO.read(handle, "genbank")
        expected = "".join(sequence[left:right] for left, right in segments)
        if str(bgc.seq).upper() != expected.upper():
            raise ValueError(f"BGC sequence differs from its region: {files[0]}")
        if not any(f.type == "region" for f in bgc.features):
            raise ValueError(f"Missing antiSMASH region annotation: {files[0]}")
        edge = details.get("contig_edge", [None])[0]
        locus_id = digest([sequence_id, sequence_sha256, segments])
        evidence["regions"].append({
            "region_id": region_id, "locus_id": locus_id, "sequence_id": sequence_id, "region_number": number,
            "start": start, "end": end, "segments": segments, "classes": area["products"],
            "crosses_origin": start > end, "contig_edge": None if edge is None else edge == "True",
            "bgc_path": str(files[0]), "bgc_checksum": checksum(files[0]),
            "bgc_sequence_sha256": hashlib.sha256(expected.upper().encode()).hexdigest(),
            "protoclusters": area.get("protoclusters", {}),
            "candidate_clusters": area.get("candidates", []),
            "annotations": annotations(number, bgc),
        })
