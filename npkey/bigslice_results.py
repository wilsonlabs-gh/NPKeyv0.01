"""Read one BiG-SLiCE query database: which family each unit landed in, and where it sits.

Separated from `gcf_assignment` the way `antismash_results` is separated from `antismash`:
the stage stages the query and decides what the numbers support, this reads what the tool
returned. The cutoff is applied while reading because the accepted family and the ranked
distances come out of the same rows.

`bgc_features` is a sparse vector per BGC over its biosynthetic domain HMMs, and that is the
space every distance is computed in, so the whole vector is kept rather than one scalar out of
it. Its axis names live in the reference's own `hmm` table, not in the query database.
"""

import sqlite3
from .comparison_units import unit_id_from
from .io_utils import finite_number, record_issue, rows


def domain_names(reference, evidence):
    """The reference's own HMM names, so the feature vector's axes read as named domains.

    A reference whose database does not expose them still runs: the ids stay and the run
    reports why, because a check the operator cannot have made must never block work.
    """
    try:
        names = {row["id"]: row["name"] for row in
                 rows(reference / "engine/result/data.db", "SELECT id, name FROM hmm")}
    except sqlite3.OperationalError as exc:
        record_issue(evidence, "reference_hmm_names_unavailable",
                     {"reference": str(reference), "detail": str(exc)})
        return {}
    record_issue(evidence, "reference_hmm_names_unavailable", None)
    return names


def read_matches(query_db, regions, model, cutoff, units=(), domains=(), assign=True):
    # The vector's length is how much evidence the distance rests on — a two-domain
    # lanthipeptide and a forty-domain NRPS produce distances of very different stability —
    # and its named axes say where the unit sits, which no single number can.
    queries = rows(query_db, "SELECT id, orig_filename FROM bgc")
    names = dict(domains)
    vectors = {}
    for row in rows(query_db, "SELECT bgc_id, hmm_id, value FROM bgc_features WHERE value>0 "
                              "ORDER BY bgc_id, hmm_id"):
        vectors.setdefault(row["bgc_id"], []).append(
            {"hmm_id": row["hmm_id"], "domain": names.get(row["hmm_id"]), "value": row["value"]})
    mapping = {q["id"]: unit_id_from(q["orig_filename"]) for q in queries}
    by_id = {region["region_id"]: region for region in regions}
    by_unit = {one["unit_id"]: one for one in units}
    expected = set(by_id) | set(by_unit)
    if len(queries) != len(regions) + len(units) or set(mapping.values()) != expected:
        raise ValueError("BiG-SLiCE did not return every input BGC exactly once.")
    featured = set(vectors)
    profiles = {name: vectors.get(identity, []) for identity, name in mapping.items()}
    for name, target in (*by_id.items(), *by_unit.items()):
        target.update(gcf_id=None, gcf_status="unassigned", domain_features=len(profiles[name]),
                      domain_vector=profiles[name])
    for one in units:
        one["matches"] = []
    matches = []
    first_hits = set()
    for hit in rows(query_db, "SELECT * FROM gcf_membership ORDER BY bgc_id, rank"):
        name = mapping[hit["bgc_id"]]
        target = by_id[name] if name in by_id else by_unit[name]
        family, distance = str(hit["gcf_id"]), hit["membership_value"]
        if family not in model["families"] or not finite_number(distance, minimum=0):
            raise ValueError("Invalid GCF identifier or distance in BiG-SLiCE output.")
        accepted = hit["bgc_id"] in featured and distance <= cutoff
        # `accepted` is the reading against the cutoff and is always reported; `claimed` is
        # whether that reading is allowed to name a family. They separate because an
        # uncalibrated reference still has a scale to band distances on, but a number never
        # measured for this comparison must not transfer a reference family's chemistry onto
        # a locus as fact. See `assign_gcfs`.
        claimed = accepted and assign
        if hit["rank"] == 0:
            first_hits.add(name)
            status = "assigned" if claimed else "unassigned"
            if hit["bgc_id"] not in featured:
                status = "no_features"
            target.update(gcf_id=hit["gcf_id"] if claimed else None, gcf_status=status)
        entry = {"gcf_id": hit["gcf_id"], "rank": hit["rank"] + 1, "distance": distance,
                 "within_cutoff": accepted}
        if name in by_id:
            matches.append({"region_id": name, **entry})
        else:
            target["matches"].append(entry)
    if first_hits != expected:
        raise ValueError("Missing nearest-family results in BiG-SLiCE output.")
    return sorted(matches, key=lambda hit: (hit["region_id"], hit["rank"]))
