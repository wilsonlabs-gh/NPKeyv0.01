"""A shared SQLite catalog for genome versions, isolate IDs and paired observations."""

from contextlib import contextmanager
import json
from pathlib import Path
import re
import sqlite3

from .io_utils import checksum, digest

ARTIFACT_KINDS = ("spectra", "transcriptomics", "assay")
FINDING_KINDS = ("spectrum", "structure", "assay", "prediction")
EVIDENCE_STRENGTHS = ("measured", "predicted")
FINDING_RESULTS = ("not_measured", "not_detected_under_conditions", "observed_in_sample",
                   "confirmed_bgc_product_link")
DOCUMENTED_RESULTS = ("observed_in_sample", "confirmed_bgc_product_link")


@contextmanager
def project(path):
    path = Path(path).expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(path, timeout=60)
    db.row_factory = sqlite3.Row
    try:
        db.execute("PRAGMA foreign_keys=ON")
        db.executescript("""
            CREATE TABLE IF NOT EXISTS isolates (isolate_id TEXT PRIMARY KEY);
            CREATE TABLE IF NOT EXISTS isolate_genomes (
                isolate_id TEXT REFERENCES isolates, sha256 TEXT, path TEXT, accession TEXT,
                PRIMARY KEY (isolate_id, sha256));
            CREATE TABLE IF NOT EXISTS loci (
                isolate_id TEXT REFERENCES isolates, genome_sha256 TEXT, locus_id TEXT,
                region_id TEXT NOT NULL, sequence_id TEXT, location TEXT NOT NULL,
                PRIMARY KEY (isolate_id, genome_sha256, locus_id));
            CREATE TABLE IF NOT EXISTS locus_chemistry (
                isolate_id TEXT, genome_sha256 TEXT, locus_id TEXT, facts TEXT NOT NULL,
                PRIMARY KEY (isolate_id, genome_sha256, locus_id),
                FOREIGN KEY (isolate_id, genome_sha256, locus_id)
                    REFERENCES loci (isolate_id, genome_sha256, locus_id));
            CREATE TABLE IF NOT EXISTS findings (
                finding_id TEXT PRIMARY KEY, isolate_id TEXT REFERENCES isolates,
                genome_sha256 TEXT, locus_id TEXT, sample_id TEXT, kind TEXT NOT NULL,
                evidence TEXT NOT NULL, result TEXT NOT NULL, source TEXT NOT NULL,
                detail TEXT NOT NULL,
                FOREIGN KEY (isolate_id, genome_sha256, locus_id)
                    REFERENCES loci (isolate_id, genome_sha256, locus_id));
            CREATE TABLE IF NOT EXISTS observations (
                isolate_id TEXT REFERENCES isolates, sample_id TEXT, kind TEXT, sha256 TEXT,
                path TEXT, metadata TEXT, PRIMARY KEY (isolate_id, sample_id, kind, sha256));
            CREATE TABLE IF NOT EXISTS sequence_profiles (
                profile_id TEXT PRIMARY KEY, source TEXT NOT NULL, release TEXT, isolate_id TEXT,
                region_id TEXT NOT NULL, scope TEXT NOT NULL, locus TEXT NOT NULL, location TEXT NOT NULL,
                sequence_sha256 TEXT NOT NULL, word_count INTEGER NOT NULL, method TEXT NOT NULL);
            CREATE INDEX IF NOT EXISTS sequence_profiles_source
                ON sequence_profiles (source, release, isolate_id);
            CREATE TABLE IF NOT EXISTS sequence_words (
                word TEXT NOT NULL, profile_id TEXT NOT NULL REFERENCES sequence_profiles,
                PRIMARY KEY (word, profile_id)) WITHOUT ROWID;
        """)
        with db:
            db.execute("BEGIN IMMEDIATE")
            yield db
    finally:
        db.close()


def validate_identifier(value, field):
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}", value):
        raise ValueError(f"{field} must begin with a letter or number and use only letters, numbers, . _ : or -.")


def register_artifact(project_db, isolate_id, sample_id, kind, path, *, metadata=None):
    """Register an observation file by digest. The caller retains the original file."""
    validate_identifier(isolate_id, "isolate_id")
    validate_identifier(sample_id, "sample_id")
    if kind not in ARTIFACT_KINDS:
        raise ValueError(f"Artifact kind must be one of: {', '.join(ARTIFACT_KINDS)}.")
    path = Path(path).expanduser().resolve()
    digest = checksum(path)
    if metadata is not None and not isinstance(metadata, dict):
        raise ValueError("Artifact metadata must be a JSON object.")
    detail = json.dumps(metadata or {}, sort_keys=True, allow_nan=False)
    key = (isolate_id, sample_id, kind, digest)
    with project(project_db) as db:
        db.execute("INSERT OR IGNORE INTO isolates VALUES (?)", (isolate_id,))
        db.execute("INSERT OR IGNORE INTO observations VALUES (?,?,?,?,?,?)", (*key, str(path), detail))
        existing = db.execute("SELECT metadata FROM observations WHERE "
                              "isolate_id=? AND sample_id=? AND kind=? AND sha256=?", key).fetchone()
        if existing["metadata"] != detail:
            raise ValueError("This artifact was already registered with different metadata.")
    return digest


def register_finding(project_db, isolate_id, genome_sha256, locus_id, kind, evidence, result,
                     source, *, sample_id=None, detail=None):
    """Attach a finding to the DNA it was observed on, never to the strain in the abstract.

    A reference to a locus this project has not recorded is refused rather than turned into a
    link, and a measured finding has to name the sample it was measured on, so a measurement
    and a model call can never be read for one another.
    """
    for value, field in ((isolate_id, "isolate_id"), (genome_sha256, "genome_sha256"),
                         (locus_id, "locus_id")):
        validate_identifier(value, field)
    if sample_id is not None:
        validate_identifier(sample_id, "sample_id")
    _one_of(kind, FINDING_KINDS, "Finding kind")
    _one_of(evidence, EVIDENCE_STRENGTHS, "Evidence strength")
    _one_of(result, FINDING_RESULTS, "Finding result")
    if kind == "prediction" and evidence != "predicted":
        raise ValueError("A model prediction is predicted evidence, not a measurement.")
    if evidence == "measured" and sample_id is None:
        raise ValueError("A measured finding must name the sample_id it was measured on.")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("Record the source: a file, accession, spectrum ID or model version.")
    if detail is not None and not isinstance(detail, dict):
        raise ValueError("Finding detail must be a JSON object.")
    key = (isolate_id, genome_sha256, locus_id)
    # Column order of `findings` after its content-addressed ID.
    row = {"isolate_id": isolate_id, "genome_sha256": genome_sha256, "locus_id": locus_id,
           "sample_id": sample_id, "kind": kind, "evidence": evidence, "result": result,
           "source": source, "detail": json.dumps(detail or {}, sort_keys=True, allow_nan=False)}
    finding_id = digest(row)
    with project(project_db) as db:
        if db.execute("SELECT 1 FROM loci WHERE isolate_id=? AND genome_sha256=? AND locus_id=?",
                      key).fetchone() is None:
            raise ValueError("This project records no such locus; run that genome with this "
                             "isolate_id first, or check locus_id in its summary.csv.")
        db.execute("INSERT OR IGNORE INTO findings VALUES (?,?,?,?,?,?,?,?,?,?)",
                   (finding_id, *row.values()))
    return finding_id


def _one_of(value, allowed, field):
    if value not in allowed:
        raise ValueError(f"{field} must be one of: {', '.join(allowed)}.")


def isolate_history(project_db, isolate_id):
    validate_identifier(isolate_id, "isolate_id")
    with project(project_db) as db:
        genomes = [dict(row) for row in db.execute("SELECT * FROM isolate_genomes WHERE isolate_id=? ORDER BY sha256",
                                                   (isolate_id,))]
        observations = [dict(row) for row in db.execute("SELECT * FROM observations WHERE isolate_id=? "
                                                       "ORDER BY sample_id, kind, sha256", (isolate_id,))]
        loci = [dict(row) for row in db.execute("SELECT genome_sha256, locus_id, region_id, sequence_id "
                                                "FROM loci WHERE isolate_id=? ORDER BY genome_sha256, locus_id",
                                                (isolate_id,))]
        findings = [dict(row) for row in db.execute("SELECT * FROM findings WHERE isolate_id=? "
                                                    "ORDER BY finding_id", (isolate_id,))]
    for observation in observations:
        observation["metadata"] = json.loads(observation["metadata"])
    for finding in findings:
        finding["detail"] = json.loads(finding["detail"])
    return {"isolate_id": isolate_id, "genomes": genomes, "loci": loci, "findings": findings,
            "observations": observations}
