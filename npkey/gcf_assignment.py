"""Stage 3: query BGCs against a frozen MIBiG-derived BiG-SLiCE reference."""

import json
from pathlib import Path
import shutil
from .bigslice_results import domain_names, read_matches
from .comparison_units import SCHEMA, UNITS, prepare_units
from .io_utils import (checksum, digest, finite_number, record_issue, whole_number,
                       write_json)
from .measures import SUMMARY_METRICS, read_primary_axes
from .reference_selftest import query_reference, self_retrieval_status

# How many nearest families each unit keeps a distance to. The engine scores every centroid
# whichever number this is, so a rank costs one ledger row and one evidence entry, not compute,
# and three numbers are too few to say where a unit sits.
RANKS = 10

def assign_gcfs(evidence, reference_dir, output_dir, *, cutoff=None, ranks=RANKS, unit="region",
                executable="bigslice"):
    reference = Path(reference_dir).expanduser().resolve()
    model = json.loads((reference / "reference.json").read_text(encoding="utf-8"))
    if unit not in UNITS:
        raise ValueError(f"Comparison unit must be one of {UNITS}.")
    verification = self_retrieval_status(model)
    calibration = calibration_of(model)
    # Whether a distance may *name* a family, as against merely being reported. The
    # reference's build threshold is the line BiG-SLiCE drew clustering MIBiG against
    # itself; carried across to query-against-reference it has never been measured, and on
    # B. subtilis 168 all nine documented clusters fell outside it while the nearest family
    # was right for seven. It still bands distances, because a band needs a landmark and the
    # distance/KnownClusterBlast disagreement is read off one. It no longer claims a family,
    # because that claim is what transfers the family's documented compounds onto a locus.
    # An operator who sets a cutoff explicitly has made that choice and keeps the claim.
    assign = cutoff is not None or calibration is not None
    if cutoff is None:
        cutoff = calibration["floor"] if calibration else model["threshold"]
    if not finite_number(cutoff, minimum=0) or not whole_number(ranks, minimum=1):
        raise ValueError("Use a finite non-negative cutoff and a positive integer ranks.")
    source_db = reference / "engine/result/data.db"
    if checksum(source_db) != model["model_id"]:
        raise ValueError("Reference database checksum changed.")
    source_cache = reference / "engine/result/cache" / model["cache_file"]
    if checksum(source_cache) != model["cache_checksum"]:
        raise ValueError("Reference model cache checksum changed.")
    ranks = min(ranks, len(model["families"]))
    if not ranks:
        raise ValueError("Reference has no families.")
    regions = evidence["regions"]
    for region in regions:
        if checksum(region["bgc_path"]) != region["bgc_checksum"]:
            raise ValueError(f"BGC file changed: {region['bgc_path']}")
    root = Path(output_dir).expanduser().resolve() / "gcf"
    (root / "units").mkdir(parents=True, exist_ok=True)
    units = [one for region in regions for one in prepare_units(region, root / "units")]
    candidates = [one for one in units if one["scope"] != "region"]
    inputs = [(one["unit_id"], one["checksum"]) for one in units]
    identity = [model["model_id"], cutoff, ranks, SCHEMA, sorted(inputs)]
    query_id = digest(identity)
    work = root / query_id
    work.mkdir(parents=True, exist_ok=True)
    query_db = work / "query.db"
    domains = domain_names(reference, evidence)
    matches = []
    if units and not query_db.exists():
        staged = {one["unit_id"]: one["path"] for one in units}
        with query_reference(reference, model, work, staged, name="query", ranks=ranks,
                             executable=executable) as raw:
            # Validate before committing: a cached query.db must never hold unchecked results.
            # `query.db` is a byte copy of `raw`, so reading it again would give these same
            # matches; the result is kept rather than the file re-read.
            matches = read_matches(raw, regions, model, cutoff, units=candidates,
                                   domains=domains, assign=assign)
            shutil.copyfile(raw, work / "query.tmp")
        (work / "query.tmp").replace(query_db)
    elif units:
        matches = read_matches(query_db, regions, model, cutoff, units=candidates,
                               domains=domains, assign=assign)
    evidence["gcf_matches"] = matches
    nearest = {hit["region_id"]: hit for hit in matches if hit["rank"] == 1}
    for region in regions:
        region["comparison_units"] = [one for one in candidates
                                      if one["region_id"] == region["region_id"]]
        _decide(region, nearest.get(region["region_id"]), unit, calibration)
    # The two primary measures are read together here: after the distance has been decided on
    # its own terms, and before anything downstream sees either. `_decide` above does not read
    # the KnownClusterBlast axis, so promoting that axis cannot disturb the measurement.
    agreement = read_primary_axes(evidence, cutoff)
    evidence["provenance"]["gcf"] = dict(
        model, cutoff=cutoff, ranks=ranks, comparison_unit=unit,
        calibration_status="calibrated" if calibration else "uncalibrated",
        assigns_families=assign,
        self_retrieval_status=verification, primary_measures_agreement=agreement,
        metrics=SUMMARY_METRICS, query_db=str(query_db) if units else None)
    _report(evidence, model, reference, cutoff, calibration, verification, assign)
    write_json(work / "evidence.json", evidence)
    return evidence


def _report(evidence, model, reference, cutoff, calibration, verification, assign=True):
    """Say what the measurement does not support. Decides nothing and is read by nothing here.

    Separated from `assign_gcfs` because none of it feeds anything above: the measurement is
    finished by the time this runs, and a reader looking for what decides an assignment was
    reading thirty lines that decide none of it.
    """
    regions = evidence["regions"]
    # Whether the reference can retrieve its own members is reported, never enforced: a run
    # must not be blocked by a check the operator has not had the chance to make yet.
    record_issue(evidence, "reference_self_retrieval_unverified",
                 None if verification == "passed" else
                 {"reference": str(reference), "status": verification,
                  "detail": "Distances are unverified against the reference's own members."})
    # A centroid can sit within the cutoff while none of its MIBiG records met the build
    # threshold. The assignment is real; there is simply no documented chemistry to transfer.
    bare = sorted(region["region_id"] for region in regions if region["gcf_status"] == "assigned"
                  and not model["families"][str(region["gcf_id"])])
    record_issue(evidence, "assigned_family_has_no_reference_members",
                 {"region_ids": bare, "reference_compounds_available": False} if bare else None)
    # The build threshold was measured clustering the reference against itself, so carried
    # across to query-against-reference it is an assumption rather than a decision.
    record_issue(evidence, "reference_not_calibrated",
                 None if calibration else {"reference": str(reference), "cutoff": cutoff,
                                           "accept_reject_is_advisory": True,
                                           "families_assigned": assign,
                                           "detail": "Distances and nearest families are "
                                                     "reported; the cutoff bands them but "
                                                     "names no family until calibration "
                                                     "measures one."})
    # A nearest-neighbour query always returns a nearest item, so above the measured null
    # distribution's low tail that item is noise reported as a hit.
    noise = sorted(region["region_id"] for region in regions
                   if region["gcf_nearest"]["decision"] == "no_usable_nearest_family")
    record_issue(evidence, "nearest_family_above_noise_floor",
                 {"region_ids": noise, "noise_floor": calibration["noise_floor"]} if noise else None)
    # What destabilises a distance is a sparse feature vector, so the gate is the measured count
    # below which correct and unrelated distances stop separating, never a class label for it.
    sparse = sorted(region["region_id"] for region in regions if calibration
                    and region["gcf_nearest"]["decision"] == "uncalibrated")
    record_issue(evidence, "domain_features_below_calibrated_floor",
                 {"region_ids": sparse, "minimum_domain_features":
                  calibration["minimum_domain_features"]} if sparse else None)


def calibration_of(model):
    """The recorded calibration, or None. An uncalibrated reference may still be queried."""
    calibration = model.get("calibration")
    if calibration is None:
        return None
    if not isinstance(calibration, dict):
        raise ValueError("Reference calibration must be an object or absent.")
    floor, noise = calibration.get("floor"), calibration.get("noise_floor")
    if not finite_number(floor, minimum=0) or not finite_number(noise) or floor > noise:
        raise ValueError("Reference calibration needs a finite floor at or below its noise floor.")
    features = calibration.get("minimum_domain_features")
    if features is not None and not whole_number(features):
        raise ValueError("Reference calibration's minimum_domain_features counts domains.")
    return calibration


def _decide(region, hit, unit, calibration):
    """Record which unit the region's flag came from and what the measurement supports."""
    chosen = region["comparison_units"] if unit == "candidate_cluster" else []
    source = region
    if chosen:
        # A slice can carry no biosynthetic domain at all; it must not shadow one that does.
        source = min(chosen, key=lambda one: (one["gcf_status"] == "no_features",
                                              one["matches"][0]["distance"], one["unit_id"]))
        region.update(gcf_id=source["gcf_id"], gcf_status=source["gcf_status"])
        hit = dict(source["matches"][0], unit_id=source["unit_id"])
    elif hit is not None:
        hit = dict(hit, unit_id=region["region_id"])
    if source["gcf_status"] == "no_features":
        decision = "no_features"
    elif hit is None:
        decision = "no_result"
    elif calibration is None:
        decision = "uncalibrated"
    elif hit["distance"] > calibration["noise_floor"]:
        decision = "no_usable_nearest_family"
    elif _sparse(source, calibration):
        decision = "uncalibrated"
    else:
        decision = "within_cutoff" if hit["within_cutoff"] else "outside_cutoff"
    # gcf_id stays a yes/no: within the cutoff in use, or absent. What it does not carry is the
    # footing that yes rests on, so `decision` travels beside it everywhere the claim goes —
    # into the ledger row and onto the compound link — rather than living only in the CSV.
    region["gcf_nearest"] = {
        "unit_id": None if hit is None else hit["unit_id"],
        "scope": "candidate_cluster" if chosen else "region",
        "nearest_gcf_id": None if hit is None else hit["gcf_id"],
        "distance": None if hit is None else hit["distance"],
        "domain_features": source["domain_features"],
        "within_cutoff": None if hit is None else hit["within_cutoff"], "decision": decision}


def _sparse(source, calibration):
    """Below the measured feature count, a distance is not a confident accept or reject."""
    floor = calibration.get("minimum_domain_features")
    return bool(floor) and source["domain_features"] < floor
