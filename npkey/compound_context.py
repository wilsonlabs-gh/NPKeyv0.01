"""Stage 4: reference BGCs, documented compounds and explicit-CID InChIKeys."""

from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import tarfile
import time
import requests
from .io_utils import checksum, get, record_issue, write_json
from .measures import rests_on_a_distance



def add_compounds(evidence, metadata_archive, output_dir):
    model = evidence["provenance"]["gcf"]
    archive_path = Path(metadata_archive).expanduser().resolve()
    digest = checksum(archive_path)
    links = [(region["region_id"], accession, relation)
             for region in evidence["regions"] for family, relation in [_family(region)]
             if family is not None for accession in model["families"][family]]
    records = {}
    with tarfile.open(archive_path) as archive:
        for accession in sorted({accession for _, accession, _ in links}):
            member = f"mibig_json_{model['mibig_release']}/{accession}.json"
            records[accession] = json.load(archive.extractfile(member))
            if records[accession]["accession"] != accession:
                raise ValueError(f"MIBiG accession mismatch: {member}")
        _add_reference_candidates(evidence["regions"], archive, model["mibig_release"], records)
    cache = Path(output_dir).expanduser().resolve() / "pubchem"
    cache.mkdir(parents=True, exist_ok=True)
    lookups = {}
    evidence.update(reference_bgcs={}, compounds={}, bgc_compounds=[], region_bgcs=links)
    for accession, record in records.items():
        evidence["reference_bgcs"][accession] = {key: record.get(key) for key in ("version", "status", "quality")}
        for index, compound in enumerate(record.get("compounds", [])):
            cids = sorted({value.split(":")[1] for value in compound.get("databaseIds", [])
                           if re.fullmatch(r"pubchem:[0-9]+", value)})
            for cid in cids:
                if cid not in lookups:
                    lookups[cid] = _inchikey(cid, cache)
            keys = {lookups[cid]["inchikey"] for cid in cids if "inchikey" in lookups[cid]}
            key = keys.pop() if len(keys) == 1 else None
            identity = key or f"mibig:{digest}:{accession}:{index}"
            evidence["compounds"][identity] = key
            evidence["bgc_compounds"].append([accession, identity, index, compound])
    statuses, observed = Counter(), set()
    for region in evidence["regions"]:
        known = region.get("annotations", {}).get("knownclusterblast", {})
        if known.get("hits"):
            observed.add(known.get("data_version"))
        statuses.update(hit["compound_lookup_status"] for hit in known.get("hits", []))
    evidence["provenance"]["compounds"] = {"mibig_release": model["mibig_release"],
        "archive": str(archive_path), "sha256": digest, "pubchem": lookups,
        "reference_lookup": {"status_counts": dict(sorted(statuses.items())),
                             "knownclusterblast_data_versions": sorted(observed, key=str)}}
    # One string equality decides whether any candidate product can be read from MIBiG.
    unverified = statuses.get("unverified_reference_release", 0)
    record_issue(evidence, "knownclusterblast_release_mismatch",
                 {"hits_without_reference_compounds": unverified,
                  "expected_release": model["mibig_release"],
                  "observed_data_versions": sorted(observed, key=str)} if unverified else None)
    return evidence


def _family(region):
    """The family whose chemistry this region may be read against, and on what footing.

    An accepted assignment transfers documented chemistry. A nearest neighbour the measurement
    does not support still has chemistry worth reading — a near-identical cluster is the most
    useful thing to know about an uncalibrated hit — but it is a neighbour, not an assignment,
    so it is labelled as one rather than entering the ledger as the same kind of claim.
    """
    nearest = region["gcf_nearest"]
    if region["gcf_id"] is not None:
        return str(region["gcf_id"]), "assigned_family"
    # A region carrying no biosynthetic domain, or one whose nearest sits in the noise, has no
    # measurement to read a neighbour from. Its nearest family is an artifact of the search.
    if nearest["nearest_gcf_id"] is None or not rests_on_a_distance(nearest["decision"]):
        return None, None
    return str(nearest["nearest_gcf_id"]), "nearest_family"


def _add_reference_candidates(regions, archive, release, accepted_records):
    records = dict(accepted_records)
    for region in regions:
        known = region.get("annotations", {}).get("knownclusterblast", {})
        # Keep transferred compound hypotheses separate from accepted-family links.
        for hit in known.get("hits", []):
            hit["reference_compounds"] = []
            if known.get("data_version") != release:
                hit["compound_lookup_status"] = "unverified_reference_release"
                continue
            identifier = re.fullmatch(r"(BGC[0-9]+)(?:\.([0-9]+))?", hit["accession"])
            if identifier is None:
                hit["compound_lookup_status"] = "unrecognized_accession"
                continue
            accession, version = identifier.groups()
            if accession not in records:
                try:
                    with archive.extractfile(f"mibig_json_{release}/{accession}.json") as handle:
                        records[accession] = json.load(handle)
                except KeyError:
                    records[accession] = {}
            record = records[accession]
            if record.get("accession") != accession or (version and str(record.get("version")) != version):
                hit["compound_lookup_status"] = "reference_record_unavailable"
                continue
            hit["reference_compounds"] = record.get("compounds", [])
            hit["compound_lookup_status"] = "documented_reference_products"


def _inchikey(cid, cache):
    path = cache / f"{cid}.json"
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/InChIKey/JSON"
    try:
        if path.exists():
            data = json.loads(path.read_text(encoding="utf-8"))
        else:
            time.sleep(0.21)
            data = dict(get(url).json(), url=url, retrieved_at=datetime.now(timezone.utc).isoformat())
        properties = data["PropertyTable"]["Properties"]
        if len(properties) != 1 or properties[0]["CID"] != int(cid):
            raise ValueError("PubChem CID mismatch")
        key = properties[0]["InChIKey"]
        if not isinstance(key, str) or not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key):
            raise ValueError("Invalid PubChem InChIKey")
        if not path.exists():
            write_json(path, data)
        return {"inchikey": key, "snapshot": str(path), "sha256": checksum(path),
                "url": data["url"], "retrieved_at": data["retrieved_at"]}
    except (requests.RequestException, ValueError, KeyError, TypeError) as exc:
        return {"url": url, "error": str(exc)}
