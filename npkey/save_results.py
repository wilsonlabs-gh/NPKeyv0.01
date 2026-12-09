"""Stage 5: persist BGC/compound nodes, relationships and provenance."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3
from .io_utils import digest, write_json
from .measures import SUMMARY_METRICS, axes
from .readout import write_shortlist
from .summary_csv import write_summary


# The ledger's shape, lifted out of `save_results` so it is greppable and so the
# function reads as the eleven writes it performs.
SCHEMA = """
CREATE TABLE IF NOT EXISTS runs (
    run_id TEXT PRIMARY KEY, provenance TEXT, issues TEXT);
CREATE TABLE IF NOT EXISTS run_isolates (
    run_id TEXT PRIMARY KEY, isolate_id TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS regions (
    run_id TEXT, region_id TEXT, sequence_id TEXT, start INTEGER, end INTEGER,
    gcf_id INTEGER, status TEXT, decision TEXT, nearest_gcf_id INTEGER,
    distance REAL, domain_features INTEGER, details TEXT,
    PRIMARY KEY(run_id, region_id));
CREATE TABLE IF NOT EXISTS families (
    model_id TEXT, gcf_id INTEGER, mibig_accessions TEXT,
    PRIMARY KEY(model_id, gcf_id));
CREATE TABLE IF NOT EXISTS gcf_matches (
    run_id TEXT, region_id TEXT, unit_id TEXT, scope TEXT, model_id TEXT,
    gcf_id INTEGER, rank INTEGER, distance REAL, within_cutoff INTEGER,
    PRIMARY KEY(run_id, unit_id, rank));
CREATE TABLE IF NOT EXISTS unit_domains (
    run_id TEXT, unit_id TEXT, hmm_id INTEGER, domain TEXT, value INTEGER,
    PRIMARY KEY(run_id, unit_id, hmm_id));
CREATE TABLE IF NOT EXISTS reference_bgcs (
    run_id TEXT, accession TEXT, metadata TEXT, PRIMARY KEY(run_id, accession));
CREATE TABLE IF NOT EXISTS compounds (
    compound_id TEXT PRIMARY KEY, inchikey TEXT);
CREATE TABLE IF NOT EXISTS bgc_compounds (
    run_id TEXT, accession TEXT, compound_id TEXT, source_index INTEGER, evidence TEXT,
    PRIMARY KEY(run_id, accession, source_index));
CREATE TABLE IF NOT EXISTS region_bgcs (
    run_id TEXT, region_id TEXT, accession TEXT, relation TEXT, PRIMARY KEY(run_id, region_id, accession));
CREATE TABLE IF NOT EXISTS region_measures (
    run_id TEXT, region_id TEXT, measure TEXT, value TEXT, direction TEXT,
    PRIMARY KEY(run_id, region_id, measure));
"""


def save_results(evidence, output_dir):
    run_id = digest(evidence)
    root = Path(output_dir).expanduser().resolve()
    folder = root / "results" / run_id
    folder.mkdir(parents=True, exist_ok=True)
    model = evidence["provenance"]["gcf"]
    database = root / "ledger.sqlite"
    with closing(sqlite3.connect(database)) as db, db:
        db.executescript(SCHEMA)
        db.execute("INSERT OR REPLACE INTO runs VALUES (?,?,?)",
                   (run_id, json.dumps(evidence["provenance"]), json.dumps(evidence["issues"])))
        if isolate_id := evidence["provenance"].get("isolate_id"):
            db.execute("INSERT OR REPLACE INTO run_isolates VALUES (?,?)", (run_id, isolate_id))
        for region in evidence["regions"]:
            # The decision and the distance travel with the row. Anything built on the ledger
            # then sees what the measurement supports, not just the accepted/not-accepted flag.
            near = region["gcf_nearest"]
            db.execute("INSERT OR REPLACE INTO regions VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                       (run_id, region["region_id"], region["sequence_id"], region["start"],
                        region["end"], region["gcf_id"], region["gcf_status"], near["decision"],
                        near["nearest_gcf_id"], near["distance"], near["domain_features"],
                        json.dumps(region)))
        db.executemany("INSERT OR REPLACE INTO families VALUES (?,?,?)",
                       [(model["model_id"], int(family), json.dumps(members)) for family, members in model["families"].items()])
        # The whole distance profile and the vector it was computed from, per comparison unit:
        # named reference families and named domains, so a position reads as a sentence.
        db.executemany("INSERT OR REPLACE INTO gcf_matches VALUES (?,?,?,?,?,?,?,?,?)",
                       [(run_id, region_id, unit_id, scope, model["model_id"], hit["gcf_id"],
                         hit["rank"], hit["distance"], hit["within_cutoff"])
                        for unit_id, region_id, scope, hits, _ in _units(evidence) for hit in hits])
        db.executemany("INSERT OR REPLACE INTO unit_domains VALUES (?,?,?,?,?)",
                       [(run_id, unit_id, entry["hmm_id"], entry["domain"], entry["value"])
                        for unit_id, _, _, _, vector in _units(evidence) for entry in vector])
        db.executemany("INSERT OR REPLACE INTO reference_bgcs VALUES (?,?,?)",
                       [(run_id, accession, json.dumps(record)) for accession, record in evidence.get("reference_bgcs", {}).items()])
        db.executemany("INSERT OR REPLACE INTO compounds VALUES (?,?)", evidence.get("compounds", {}).items())
        db.executemany("INSERT OR REPLACE INTO bgc_compounds VALUES (?,?,?,?,?)",
                       [(run_id, accession, compound, index, json.dumps(detail)) for accession, compound, index, detail in evidence.get("bgc_compounds", [])])
        db.executemany("INSERT OR REPLACE INTO region_bgcs VALUES (?,?,?,?)",
                       [(run_id, region, accession, relation)
                        for region, accession, relation in evidence.get("region_bgcs", [])])
        db.executemany("INSERT OR REPLACE INTO region_measures VALUES (?,?,?,?,?)",
                       [(run_id, region["region_id"], measure, str(value), direction)
                        for region in evidence["regions"]
                        for measure, value, direction in _measures(region, model)])
    write_json(folder / "evidence.json", evidence)
    summary = write_summary(evidence, folder / "summary.csv", model)
    # Every locus is in summary.csv; only the ones something is true of are here. A filter,
    # never a ranking: the reason is named on each row and the rows are not ordered by any
    # measure.
    shortlist = folder / "shortlist.csv"
    listed = write_shortlist(evidence, shortlist, model["cutoff"])
    return {"run_id": run_id, "status": "complete", "database": str(database),
            "evidence": str(folder / "evidence.json"), "summary": str(summary),
            "shortlist": str(shortlist), "shortlisted": listed,
            "loci": len(evidence["regions"])}


def _measures(region, model):
    """Each primary measure as its own row, so adding one needs no schema change.

    Deliberately not extra columns on `regions`: `CREATE TABLE IF NOT EXISTS` cannot widen a
    table that already exists, so a new column would silently break every ledger written
    before it and buy a migration step nobody wants to maintain. A second measurement tool
    lands here instead, in its own named rows, without touching what is already stored.
    """
    reading = axes(region, model["cutoff"])
    for measure, value in (("gcf_distance", reading["gcf_distance"]),
                           ("gcf_distance_band", reading["gcf_distance_band"]),
                           ("knownclusterblast_similarity", reading["knownclusterblast_similarity"]),
                           ("primary_measures_agreement", reading["agreement"]),
                           ("domain_features", region["gcf_nearest"]["domain_features"])):
        if value is not None:
            yield measure, value, SUMMARY_METRICS[measure]["direction"]


def _units(evidence):
    """Every comparison unit with its distance profile and feature vector, region scope first."""
    by_region = {}
    for hit in evidence["gcf_matches"]:
        by_region.setdefault(hit["region_id"], []).append(hit)
    for region in evidence["regions"]:
        yield (region["region_id"], region["region_id"], "region",
               by_region.get(region["region_id"], []), region.get("domain_vector", []))
        for unit in region.get("comparison_units", []):
            yield (unit["unit_id"], region["region_id"], unit["scope"], unit["matches"],
                   unit.get("domain_vector", []))


