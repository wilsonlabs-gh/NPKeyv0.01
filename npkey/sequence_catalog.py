"""Compare each new isolate with BGCs previously indexed by NPKey."""

import json
from pathlib import Path

from .io_utils import checksum, digest
from .project_store import project, validate_identifier
from .sequence_profiles import METHOD, read_profiles


def compare_and_register(evidence, project_db, isolate_id, *, add_to_collection=False):
    """Compare to previous isolates and register the genome, with opt-in profile indexing."""
    validate_identifier(isolate_id, "isolate_id")
    if not isinstance(add_to_collection, bool):
        raise ValueError("add_to_collection must be True or False.")
    genome = evidence["provenance"]["genome"]
    with project(project_db) as db:
        previous = db.execute("SELECT profile_id FROM sequence_profiles WHERE source='private' "
                              "AND NOT (isolate_id=? AND release=?) AND method=? ORDER BY profile_id",
                              (isolate_id, genome["checksum"], METHOD)).fetchall()
        db.execute("INSERT OR IGNORE INTO isolates VALUES (?)", (isolate_id,))
        db.execute("CREATE TEMP TABLE query_words (word TEXT PRIMARY KEY) WITHOUT ROWID")
        for region in evidence["regions"]:
            path = Path(region["bgc_path"])
            if checksum(path) != region["bgc_checksum"]:
                raise ValueError(f"BGC file changed: {path}")
            # Every locus is registered whether or not its sequence joins the searchable
            # collection: knowing a locus existed is what a later finding attaches to, and
            # that must not depend on having opted into indexing at the time.
            _register_locus(db, isolate_id, genome["checksum"], region)
            profiles = list(read_profiles(path))
            known_hits = region.get("annotations", {}).get("knownclusterblast", {}).get("hits")
            inspect_loci = len(profiles) > 2 or (region.get("gcf_status") == "unassigned" and known_hits)
            region["sequence_comparisons"] = [
                _compare_profile(db, profile, isolate_id, genome["checksum"])
                for profile in profiles if profile["scope"] == "region" or inspect_loci
            ]
            if add_to_collection:
                for profile in profiles:
                    if profile["words"]:
                        _store(db, genome["checksum"], isolate_id, region, profile)
        db.execute("INSERT OR IGNORE INTO isolate_genomes VALUES (?,?,?,?)",
                   (isolate_id, genome["checksum"], genome["genbank_path"], genome.get("accession")))
    evidence["provenance"]["isolate_id"] = isolate_id
    evidence["provenance"]["sequence_catalog"] = {
        "method": METHOD,
        "private": {"profiles_searched": len(previous), "sha256": digest([row[0] for row in previous]),
                    "add_to_collection": add_to_collection},
    }
    return evidence


def _register_locus(db, isolate_id, genome_checksum, region):
    """Record that this locus was observed on this assembly, so a finding can point at it."""
    location = json.dumps({field: region.get(field) for field in (
        "start", "end", "region_number", "segments", "contig_edge", "bgc_sequence_sha256")})
    db.execute("INSERT OR IGNORE INTO loci VALUES (?,?,?,?,?,?)",
               (isolate_id, genome_checksum, region["locus_id"], region["region_id"],
                region.get("sequence_id"), location))
    # A pair review compares the two loci's own chemistry, so the neighbour's travels with it:
    # the earlier run's evidence.json is not reachable from a later run's project database.
    facts = region.get("annotations", {}).get("chemistry")
    if facts:
        db.execute("INSERT OR IGNORE INTO locus_chemistry VALUES (?,?,?,?)",
                   (isolate_id, genome_checksum, region["locus_id"], json.dumps(facts)))


def _store(db, genome_checksum, isolate_id, region, profile):
    locus = json.dumps(profile["segments"])
    identity = digest([METHOD, "private", genome_checksum, isolate_id, region["region_id"], region["bgc_checksum"],
                        profile["scope"], locus])
    location = json.dumps({field: region.get(field) for field in (
        "bgc_path", "bgc_checksum", "locus_id", "sequence_id", "region_number", "segments", "contig_edge")})
    result = db.execute("INSERT OR IGNORE INTO sequence_profiles VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                        (identity, "private", genome_checksum, isolate_id, region["region_id"], profile["scope"], locus,
                         location, profile["sequence_sha256"], len(profile["words"]), METHOD))
    if result.rowcount:
        db.executemany("INSERT INTO sequence_words VALUES (?,?)",
                       ((word, identity) for word in sorted(profile["words"])))


def _compare_profile(db, profile, isolate_id, genome_checksum):
    words = profile["words"]
    result = {field: profile[field] for field in ("scope", "segments", "sequence_sha256")}
    result.update(word_count=len(words), status="searched" if words else "no_translated_protein_words",
                  private_hits=[])
    if not words:
        return result
    db.execute("DELETE FROM query_words")
    db.executemany("INSERT INTO query_words VALUES (?)", ((word,) for word in sorted(words)))
    # Jaccard ranks a truncated locus low however well it matches, so rank on whichever of
    # Jaccard and containment is higher: a fragment scores on containment, a full-length
    # neighbour on either. SQLite's two-argument max() is the scalar one.
    hits = db.execute("""
        SELECT p.profile_id, p.isolate_id, p.region_id, p.release AS genome_sha256,
            p.scope, p.locus, p.location, p.sequence_sha256, p.word_count, p.method,
            count(*) AS shared_words,
            1.0 * count(*) / (? + p.word_count - count(*)) AS similarity,
            1.0 * count(*) / min(?, p.word_count) AS containment
        FROM query_words AS q CROSS JOIN sequence_words AS w ON w.word=q.word
        JOIN sequence_profiles AS p USING (profile_id)
        WHERE p.source='private' AND p.scope=? AND p.method=?
            AND NOT (p.isolate_id=? AND p.release=?)
        GROUP BY p.profile_id
        ORDER BY max(similarity, containment) DESC, shared_words DESC, p.profile_id LIMIT 3
    """, (len(words), len(words), profile["scope"], METHOD, isolate_id, genome_checksum))
    for row in hits:
        hit = dict(row)
        hit.update(location=json.loads(hit["location"]), locus=json.loads(hit["locus"]),
                   relation="prior_genome_same_isolate" if hit["isolate_id"] == isolate_id
                   else "other_isolate")
        result["private_hits"].append(hit)
    return result
