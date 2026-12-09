"""Reference chemistry, identifier resolution and ledger integration."""

from contextlib import closing
from copy import deepcopy
import csv
from io import BytesIO
import json
from pathlib import Path
import sqlite3
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch
import requests

from npkey.compound_context import add_compounds
from npkey.io_utils import checksum
from npkey.save_results import save_results

KEY = "BSYNRYMUTXBXSQ-UHFFFAOYSA-N"
OTHER_KEY = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"


def write_metadata(path, records, release="4.0"):
    with tarfile.open(path, "w:gz") as archive:
        for accession, record in records.items():
            content = json.dumps(record).encode()
            member = tarfile.TarInfo(f"mibig_json_{release}/{accession}.json")
            member.size = len(content)
            archive.addfile(member, BytesIO(content))


class CompoundTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.archive = self.root / "mibig.tar.gz"
        self.records = {
            "BGC0000001": {"accession": "BGC0000001", "version": 5, "quality": "questionable",
                           "status": "active", "compounds": [
                               {"name": "first label", "structure": "CC", "databaseIds": ["pubchem:2244"]},
                               {"name": "unresolved", "databaseIds": []}]},
            "BGC0000002": {"accession": "BGC0000002", "version": 3, "compounds": [
                {"name": "second label", "databaseIds": ["pubchem:2244"]},
                {"name": "unresolved", "databaseIds": []}]},
            # The nearest family of an unassigned region: its record must exist, since the
            # metadata archive has to cover every family the reference names.
            "BGC9999999": {"accession": "BGC9999999", "version": 1, "compounds": [
                {"name": "neighbour label", "databaseIds": []}]}}
        self.evidence = {"regions": [
            {"region_id": "r1", "sequence_id": "seq", "start": 0, "end": 100,
             "gcf_id": 10, "gcf_status": "assigned", "comparison_units": [],
             "gcf_nearest": {"unit_id": "r1", "scope": "region", "nearest_gcf_id": 10,
                             "distance": 0.2, "domain_features": 38, "within_cutoff": True,
                             "decision": "uncalibrated"}},
            {"region_id": "r2", "sequence_id": "seq", "start": 100, "end": 200,
             "gcf_id": None, "gcf_status": "unassigned", "comparison_units": [],
             "gcf_nearest": {"unit_id": "r2", "scope": "region", "nearest_gcf_id": 20,
                             "distance": 0.6, "domain_features": 4, "within_cutoff": False,
                             "decision": "uncalibrated"}}], "gcf_matches": [], "issues": [],
            "provenance": {"gcf": {"mibig_release": "4.0", "model_id": "fixture-model", "cutoff": 0.4,
                "families": {"10": ["BGC0000001", "BGC0000002"], "20": ["BGC9999999"]}}}}
        self.sleep = patch("npkey.compound_context.time.sleep")
        self.sleep.start()
        self.addCleanup(self.sleep.stop)
        write_metadata(self.archive, self.records)

    def response(self, cid=2244, key=KEY):
        response = Mock()
        response.json.return_value = {"PropertyTable": {"Properties": [{"CID": cid, "InChIKey": key}]}}
        return response

    def enrich(self):
        return add_compounds(deepcopy(self.evidence), self.archive, self.root)

    def test_explicit_cid_deduplication_preserves_source_labels_and_unresolved_nodes(self):
        with patch("npkey.compound_context.get", return_value=self.response()) as get:
            result = self.enrich()
        get.assert_called_once_with("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2244/property/InChIKey/JSON")
        self.assertEqual(len(result["compounds"]), 4)
        self.assertEqual(result["compounds"][KEY], KEY)
        self.assertEqual(sum(value is None for value in result["compounds"].values()), 3)
        self.assertEqual(result["reference_bgcs"]["BGC0000001"]["version"], 5)
        self.assertEqual(result["region_bgcs"], [("r1", "BGC0000001", "assigned_family"),
                                                 ("r1", "BGC0000002", "assigned_family"),
                                                 ("r2", "BGC9999999", "nearest_family")])
        for accession, identity, index, compound in result["bgc_compounds"]:
            self.assertEqual(compound, self.records[accession]["compounds"][index])
        provenance = result["provenance"]["compounds"]
        self.assertEqual(provenance["sha256"], checksum(self.archive))
        lookup = provenance["pubchem"]["2244"]
        self.assertEqual(lookup["sha256"], checksum(lookup["snapshot"]))
        self.assertIn("retrieved_at", lookup)

    def test_cached_replay_and_ledger_links_are_repeatable(self):
        with patch("npkey.compound_context.get", return_value=self.response()):
            first = self.enrich()
        with patch("npkey.compound_context.get", side_effect=AssertionError("Must use cache")):
            self.assertEqual(self.enrich(), first)
        saved = save_results(first, self.root)
        self.assertEqual(saved, save_results(self.enrich(), self.root))
        with closing(sqlite3.connect(saved["database"])) as db:
            self.assertEqual(db.execute("SELECT count(*) FROM runs").fetchone()[0], 1)
            self.assertEqual(db.execute("SELECT count(*) FROM reference_bgcs").fetchone()[0], 3)
            self.assertEqual(db.execute("SELECT count(*) FROM bgc_compounds").fetchone()[0], 5)
            links = db.execute('''SELECT r.region_id, r.accession, r.relation, c.inchikey
                FROM region_bgcs r JOIN bgc_compounds b ON r.run_id=b.run_id AND r.accession=b.accession
                JOIN compounds c ON c.compound_id=b.compound_id WHERE c.inchikey IS NOT NULL''').fetchall()
            self.assertEqual(links, [("r1", "BGC0000001", "assigned_family", KEY),
                                     ("r1", "BGC0000002", "assigned_family", KEY)])
            self.assertEqual(json.loads(db.execute("SELECT provenance FROM runs").fetchone()[0]), first["provenance"])
        self.assertEqual(json.loads(Path(saved["evidence"]).read_text())["compounds"], first["compounds"])

    def test_multiple_identifiers_require_consistent_keys(self):
        self.records["BGC0000001"]["compounds"][0]["databaseIds"] = ["pubchem:2244", "pubchem:2519"]
        write_metadata(self.archive, self.records)
        with patch("npkey.compound_context.get", side_effect=[self.response(), self.response(2519, OTHER_KEY)]):
            result = self.enrich()
        self.assertIsNone(result["compounds"][result["bgc_compounds"][0][1]])
        (self.root / "pubchem/2519.json").unlink()
        with patch("npkey.compound_context.get", return_value=self.response(2519, KEY)):
            consistent = self.enrich()
        self.assertEqual(consistent["bgc_compounds"][0][1], KEY)

    def test_service_failure_is_recorded_without_discarding_bgcs_and_can_be_retried(self):
        with patch("npkey.compound_context.get", side_effect=requests.Timeout("service unavailable")):
            result = self.enrich()
        self.assertEqual(len(result["reference_bgcs"]), 3)
        self.assertTrue(all(key is None for key in result["compounds"].values()))
        self.assertIn("service unavailable", result["provenance"]["compounds"]["pubchem"]["2244"]["error"])
        self.assertFalse((self.root / "pubchem/2244.json").exists())
        save_results(result, self.root)
        with patch("npkey.compound_context.get", return_value=self.response()):
            recovered = self.enrich()
        saved = save_results(recovered, self.root)
        with closing(sqlite3.connect(saved["database"])) as db:
            self.assertEqual(db.execute("SELECT count(*) FROM runs").fetchone()[0], 2)

    def test_failed_secondary_identifier_keeps_successful_key_and_error(self):
        self.records["BGC0000001"]["compounds"][0]["databaseIds"] = ["pubchem:2244", "pubchem:2519"]
        write_metadata(self.archive, self.records)
        with patch("npkey.compound_context.get", side_effect=[self.response(), requests.Timeout("timeout")]):
            result = self.enrich()
        self.assertEqual(result["bgc_compounds"][0][1], KEY)
        self.assertEqual(result["provenance"]["compounds"]["pubchem"]["2519"]["error"], "timeout")

    def test_bad_cid_or_key_is_not_persisted_as_a_resolved_compound(self):
        for response in [self.response(cid=999), self.response(key="invalid")]:
            with self.subTest(response=response), patch("npkey.compound_context.get", return_value=response):
                result = self.enrich()
            self.assertTrue(all(key is None for key in result["compounds"].values()))
            self.assertIn("error", result["provenance"]["compounds"]["pubchem"]["2244"])

    def test_no_assignment_makes_no_compound_claims_or_requests(self):
        self.evidence["regions"][0].update(gcf_id=None, gcf_status="no_features")
        self.evidence["regions"][0]["gcf_nearest"]["decision"] = "no_features"
        self.evidence["regions"][1]["gcf_nearest"]["decision"] = "no_usable_nearest_family"
        with patch("npkey.compound_context.get") as get:
            result = self.enrich()
        get.assert_not_called()
        self.assertEqual(result["reference_bgcs"], {})
        self.assertEqual(result["compounds"], {})
        self.assertEqual(result["region_bgcs"], [])

    def test_metadata_release_and_accession_must_match_reference(self):
        write_metadata(self.archive, self.records, release="3.1")
        with self.assertRaises(KeyError):
            self.enrich()
        self.records["BGC0000001"]["accession"] = "BGC0000002"
        write_metadata(self.archive, self.records)
        with self.assertRaisesRegex(ValueError, "accession mismatch"):
            self.enrich()

    def test_summary_exposes_nearest_family_without_assigning_it(self):
        self.evidence["regions"][1]["region_number"] = 2
        self.evidence["gcf_matches"] = [
            {"region_id": "r2", "gcf_id": 20, "rank": 1, "distance": 0.6, "within_cutoff": False}
        ]
        with patch("npkey.compound_context.get", return_value=self.response()):
            evidence = self.enrich()
        saved = save_results(evidence, self.root)
        with Path(saved["summary"]).open(newline="", encoding="utf-8") as handle:
            _, unassigned = list(csv.DictReader(handle))
        self.assertEqual(unassigned["region_number"], "2")
        self.assertEqual(unassigned["nearest_mibig_accessions"], "BGC9999999")
        self.assertEqual(unassigned["gcf_distance_lower_is_closer"], "0.6")
        self.assertEqual(unassigned["gcf_status"], "unassigned")
        self.assertEqual(unassigned["mibig_accessions"], "")
        self.assertIn(("r2", "BGC9999999", "nearest_family"), evidence["region_bgcs"])
        self.assertNotIn(("r2", "BGC9999999", "assigned_family"), evidence["region_bgcs"])
        self.assertEqual(unassigned["domain_features"], "4")

    def test_the_ledger_carries_the_footing_an_assignment_rests_on(self):
        """An advisory accept and a decided one must not be indistinguishable in the database.

        `gcf_id` answers whether the family was accepted; it cannot also say on what basis. So
        the decision, the distance and the domain-feature count travel with the row, and the
        compound link states whether the family was assigned or merely nearest. Reading the
        ledger alone is then enough to tell an uncalibrated accept from a measured one.
        """
        with patch("npkey.compound_context.get", return_value=self.response()):
            saved = save_results(self.enrich(), self.root)
        with closing(sqlite3.connect(saved["database"])) as db:
            rows = db.execute("SELECT region_id, gcf_id, status, decision, nearest_gcf_id, "
                              "distance, domain_features FROM regions ORDER BY region_id").fetchall()
            relations = db.execute("SELECT DISTINCT region_id, relation FROM region_bgcs "
                                   "ORDER BY region_id").fetchall()
        self.assertEqual(rows, [("r1", 10, "assigned", "uncalibrated", 10, 0.2, 38),
                                ("r2", None, "unassigned", "uncalibrated", 20, 0.6, 4)])
        self.assertEqual(relations, [("r1", "assigned_family"), ("r2", "nearest_family")])
