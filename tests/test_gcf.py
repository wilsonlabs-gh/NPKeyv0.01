"""Synthetic SQLite contracts from BiG-SLiCE e622dabf; external HMM work is mocked."""

from contextlib import closing
from copy import deepcopy
import csv
from io import BytesIO
import json
from pathlib import Path
import sqlite3
import subprocess
import tarfile
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from npkey.antismash import run_antismash
from npkey.gcf_assignment import RANKS, assign_gcfs
from npkey.gcf_reference import prepare_reference
from npkey.io_utils import checksum
from npkey.project_store import isolate_history
from main import run
from npkey.save_results import save_results
from test_antismash import result_data, region_files


def arts_tables(root, *, contig="TEST.1", start=10, end=80):
    """A minimal ARTS result tree, in the shape ARTS's own writers produce.

    The cluster overlaps the synthetic region (contig TEST.1, 3-90), so the interval join
    matches and the functional call lands on the locus.
    """
    (root / "tables").mkdir(parents=True, exist_ok=True)
    (root / "assembly.clust.tsv").write_text(
        "#cluster_number\tproduct\tscaffold/record_number\tstart\tend\n"
        f"1_1\tNRPS\t{contig}\t{start}\t{end}\n", encoding="utf-8")
    (root / "tables/coretable.tsv").write_text(
        "#Core_gene\tDescription\tFunction\tDuplication\tBGC_Proximity\tPhylogeny\t"
        "Known_target\t[Hits_listed]\n"
        "TIGR00001\tgyrB: DNA gyrase\tUnclassified\tYes\tYes\tYes\tNo\t[a]\n", encoding="utf-8")
    (root / "tables/bgctable.json").write_text(json.dumps({
        "cluster-1_1": {"row": ["cluster-1_1", "NRPS", contig, f"{start} - {end}"],
                        "hits": [[41, "TIGR00001", 20, 40, "Core", "gyrB homolog", "fn"]]},
        "data": []}), encoding="utf-8")
    return root
from test_ingest import genbank, record
from test_compounds import write_metadata

VERSION = "BiG-SLiCE version 2.0.0\nHMM databases version: synthetic"
DOMAINS = {13: "PKS_KS", 84: "AMP-binding"}  # The reference's own `hmm` table: id -> name.


def model_database(path, filenames, threshold=0.4, status=7):
    path.parent.mkdir(parents=True, exist_ok=True)
    with closing(sqlite3.connect(path)) as db, db:
        db.executescript('''
            CREATE TABLE run (id INTEGER, status INTEGER, hmm_db_id INTEGER);
            CREATE TABLE hmm_db (id INTEGER, md5_biosyn_pfam TEXT, md5_sub_pfam TEXT);
            CREATE TABLE hmm (id INTEGER, hmm_db_id INTEGER, name TEXT);
            CREATE TABLE clustering (id INTEGER, run_id INTEGER, threshold REAL, random_seed INTEGER);
            CREATE TABLE bgc (id INTEGER, orig_filename TEXT);
            CREATE TABLE gcf (id INTEGER, clustering_id INTEGER);
            CREATE TABLE gcf_membership (gcf_id INTEGER, bgc_id INTEGER, rank INTEGER, membership_value REAL);
        ''')
        db.execute("INSERT INTO run VALUES (1,?,7)", (status,))
        db.execute("INSERT INTO hmm_db VALUES (7,'synthetic-pfam','synthetic-subpfam')")
        db.executemany("INSERT INTO hmm VALUES (?,7,?)", DOMAINS.items())
        db.execute("INSERT INTO clustering VALUES (1,1,?,123)", (threshold,))
        for number, filename in enumerate(filenames, 1):
            db.execute("INSERT INTO bgc VALUES (?,?)", (number, filename))
            db.execute("INSERT INTO gcf VALUES (?,1)", (number,))
            db.execute("INSERT INTO gcf_membership VALUES (?,?,0,0.0)", (number, number))


def query_report(reports, name, inputs, distances, has_features=True, families=None):
    """One BiG-SLiCE query-mode report database for the GenBank files staged in `inputs`."""
    (reports / "1").mkdir(parents=True)
    with closing(sqlite3.connect(reports / "reports.db")) as db, db:
        db.execute("CREATE TABLE reports (id INTEGER, type TEXT, name TEXT)")
        db.execute("INSERT INTO reports VALUES (1,'query',?)", (name,))
    with closing(sqlite3.connect(reports / "1/data.db")) as db, db:
        db.executescript('''
            CREATE TABLE bgc (id INTEGER, orig_filename TEXT);
            CREATE TABLE bgc_features (bgc_id INTEGER, hmm_id INTEGER, value INTEGER);
            CREATE TABLE gcf_membership (bgc_id INTEGER, gcf_id INTEGER,
                                        rank INTEGER, membership_value REAL);
        ''')
        for number, path in enumerate(sorted(inputs.glob("*.gbk")), 1):
            db.execute("INSERT INTO bgc VALUES (?,?)", (number, path.name))
            if has_features(path.name) if callable(has_features) else has_features:
                db.executemany("INSERT INTO bgc_features VALUES (?,?,?)",
                               [(number, hmm_id, 255) for hmm_id in DOMAINS])
            for rank, distance in enumerate(distances):
                family = rank + 1 if families is None else families(path.name)
                db.execute("INSERT INTO gcf_membership VALUES (?,?,?,?)",
                           (number, family, rank, distance))


class ReferenceFixture:
    """A synthetic MIBiG reference, antiSMASH handoff and mocked BiG-SLiCE commands."""

    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.reference = self.root / "reference"
        self.archive = self.root / "release.tar.bz2"
        self.hmm = self.root / "hmms"
        self.hmm.mkdir()
        self.output = self.root / "output"
        self.distances = [0.2, 0.6]
        self.has_features = True
        self.status = 7
        self.candidates = ()
        self.self_retrieval_distance = 0.0
        engine = patch("npkey.reference_selftest.execute", side_effect=self.bigslice_command)
        engine.start()
        self.addCleanup(engine.stop)
        self.release()

    def release(self, prefix="mibig_antismash_4.0_gbk_as8b1"):
        with tarfile.open(self.archive, "w:bz2") as archive:
            for accession in ("BGC0000001", "BGC0000002"):
                content = genbank(record(accession))
                info = tarfile.TarInfo(f"{prefix}/{accession}.gbk")
                info.size = len(content)
                archive.addfile(info, BytesIO(content))

    def build_command(self, command, log):
        if "--version" in command:
            Path(log).write_text(VERSION)
            return
        self.assertEqual(command[command.index("--n_ranks") + 1], "1")
        self.assertNotIn("--complete", command)  # MIBiG subregions can be labelled edge=True.
        self.assertIn("--early_dumping", command)
        inputs = self.reference / "input/mibig/records"
        files = sorted(path.name for path in inputs.glob("*.gbk"))
        database = Path(command[-1]) / "result/data.db"
        if "--resume" in command:
            with closing(sqlite3.connect(database)) as db, db:
                db.execute("UPDATE run SET status=?", (self.status,))
        else:
            model_database(database, files, status=self.status)
        cache = Path(command[-1]) / "result/cache"
        cache.mkdir(exist_ok=True)
        (cache / "gcf_models_1.pkl").write_bytes(b"synthetic centroid cache")
        Path(log).write_text("Synthetic reference build")

    def build(self):
        with patch("npkey.gcf_reference.execute", side_effect=self.build_command):
            return prepare_reference(self.archive, self.reference, self.hmm)

    def evidence(self):
        source = self.root / "genome.gbk"
        source.write_bytes(genbank(record("TEST.1", "ATG" * 40)))
        saved = self.root / "antismash"
        saved.mkdir(exist_ok=True)
        data = result_data()
        (saved / "genome.json").write_text(json.dumps(data))
        for name, contents in region_files(data, self.candidates).items():
            (saved / name).write_text(contents)
        from npkey.ingest import ingest_genome
        genome = ingest_genome(source, self.output)
        return run_antismash(genome, self.output, saved_results=saved)

    def _staged(self, command, name):
        self.assertIn("--run_id", command)
        self.assertEqual(command[command.index("--run_id") + 1], "1")
        engine = Path(command[-1])
        self.assertNotEqual(engine, self.reference / "engine")
        self.assertEqual((engine / "result/cache/gcf_models_1.pkl").read_bytes(), b"synthetic centroid cache")
        self.assertEqual(command[command.index("--query_name") + 1], name)
        return Path(command[command.index("--query") + 1]), engine / "reports"

    def bigslice_command(self, command, log):
        """Stage 3 and the build's self-check share one query helper, so one mock serves both."""
        if "--version" in command:
            Path(log).write_text(VERSION)
            return
        name = command[command.index("--query_name") + 1]
        inputs, reports = self._staged(command, name)
        if name == "self_retrieval":
            # A reference record returns its own family: BGC000000N staged as gcf N.
            query_report(reports, name, inputs, [self.self_retrieval_distance],
                         families=lambda stem: int(stem.split(".region")[0]
                                                   .removeprefix("BGC").lstrip("0")))
        else:
            query_report(reports, name, inputs, self.distances, self.has_features)
        Path(log).write_text(f"Synthetic {name}")

    def assign(self, evidence, **options):
        # These references are uncalibrated, where a distance no longer names a family on
        # its own. Tests whose subject is something else state the cutoff, which is what an
        # operator does to keep the claim. `UncalibratedTests` covers the default.
        options.setdefault("cutoff", 0.4)
        return assign_gcfs(evidence, self.reference, self.output, **options)


class GcfTests(ReferenceFixture, unittest.TestCase):
    def test_reference_records_families_version_hmm_and_exact_source(self):
        self.assertEqual(self.build(), self.reference)
        manifest = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(manifest["mibig_release"], "4.0")
        self.assertEqual(manifest["archive_checksum"], checksum(self.archive))
        self.assertEqual(manifest["run_id"], 1)
        self.assertEqual(manifest["clustering"]["id"], 7)
        self.assertEqual(manifest["families"], {"1": ["BGC0000001"], "2": ["BGC0000002"]})
        for path in (self.reference / "input/mibig/records").glob("*.gbk"):
            self.assertEqual(path.read_bytes(), genbank(record(path.stem)))

    def test_reference_reuse_and_changed_inputs(self):
        self.build()
        with patch("npkey.gcf_reference.execute", side_effect=self.build_command) as engine:
            self.assertEqual(prepare_reference(self.archive, self.reference, self.hmm), self.reference)
        self.assertEqual(engine.call_count, 1)  # Version check only.
        with patch("npkey.gcf_reference.execute", side_effect=self.build_command):
            with self.assertRaisesRegex(ValueError, "inputs changed"):
                prepare_reference(self.archive, self.reference, self.hmm, threshold=0.5)

    def test_incomplete_reference_is_not_published(self):
        self.status = 5
        with self.assertRaisesRegex(ValueError, "completed"):
            self.build()
        self.assertFalse((self.reference / "reference.json").exists())
        self.status = 7
        with patch("npkey.gcf_reference.execute", side_effect=self.build_command) as engine:
            prepare_reference(self.archive, self.reference, self.hmm)
        self.assertIn("--resume", engine.call_args.args[0])
        self.assertTrue((self.reference / "reference.json").exists())

    def test_completed_engine_records_exclusions_without_discarding_reference(self):
        original = self.build_command

        def omit_one(command, log):
            original(command, log)
            if "--version" not in command:
                database = self.reference / "engine/result/data.db"
                with closing(sqlite3.connect(database)) as db, db:
                    db.execute("DELETE FROM bgc WHERE orig_filename='BGC0000002.gbk'")

        with patch("npkey.gcf_reference.execute", side_effect=omit_one):
            self.assertEqual(prepare_reference(self.archive, self.reference, self.hmm), self.reference)
        manifest = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(manifest["input_record_count"], 2)
        self.assertEqual(manifest["parsed_record_count"], 1)
        self.assertEqual(manifest["excluded_records"], ["BGC0000002.gbk"])
        self.assertEqual(manifest["family_member_record_count"], 1)
        self.assertEqual(manifest["parsed_without_family"], [])

    def test_parsed_reference_above_cutoff_is_reported_separately_from_skips(self):
        def distant_member(command, log):
            self.build_command(command, log)
            if "--version" not in command:
                database = self.reference / "engine/result/data.db"
                with closing(sqlite3.connect(database)) as db, db:
                    db.execute("UPDATE gcf_membership SET membership_value=0.6 WHERE bgc_id=2")

        with patch("npkey.gcf_reference.execute", side_effect=distant_member):
            prepare_reference(self.archive, self.reference, self.hmm)
        manifest = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(manifest["excluded_records"], [])
        self.assertEqual(manifest["family_member_record_count"], 1)
        self.assertEqual(manifest["parsed_without_family"], ["BGC0000002.gbk"])
        self.assertEqual(manifest["families"]["2"], [])

    def test_centroid_cache_integrity_is_checked(self):
        self.build()
        cache = self.reference / "engine/result/cache/gcf_models_1.pkl"
        cache.write_bytes(b"changed centroids")
        with self.assertRaisesRegex(ValueError, "cache checksum"):
            self.assign(self.evidence())
        with self.assertRaisesRegex(ValueError, "cache checksum"):
            self.build()

    def test_multiple_bgcs_are_linked_by_id_without_duplicate_family_records(self):
        self.build()
        evidence = self.evidence()
        second = deepcopy(evidence["regions"][0])
        second["region_id"] = "independent-query"
        second["sequence_id"] = "OTHER.2"
        evidence["regions"].append(second)
        result = self.assign(evidence)
        self.assertEqual({hit["region_id"] for hit in result["gcf_matches"]},
                         {region["region_id"] for region in evidence["regions"]})
        self.assertEqual(len(result["gcf_matches"]), 4)
        saved = save_results(result, self.output)
        with closing(sqlite3.connect(saved["database"])) as db:
            self.assertEqual(db.execute("SELECT count(*) FROM regions").fetchone()[0], 2)
            self.assertEqual(db.execute("SELECT count(*) FROM families").fetchone()[0], 2)

    def test_raw_mibig_export_is_rejected(self):
        self.release(prefix="mibig_gbk_4.0")
        with self.assertRaisesRegex(ValueError, "antiSMASH-processed"):
            self.build()

    def test_handoff_assigns_by_distance_keeps_candidates_and_reference_frozen(self):
        self.build()
        evidence = self.evidence()
        original = deepcopy(evidence)
        database = self.reference / "engine/result/data.db"
        before = checksum(database)
        result = self.assign(evidence)
        self.assertEqual(checksum(database), before)
        region = result["regions"][0]
        self.assertEqual(region["gcf_status"], "assigned")
        self.assertEqual(region["gcf_id"], 1)
        for key, value in original["regions"][0].items():
            self.assertEqual(region[key], value)
        self.assertEqual([hit["rank"] for hit in result["gcf_matches"]], [1, 2])
        self.assertEqual([hit["within_cutoff"] for hit in result["gcf_matches"]], [True, False])
        self.assertEqual(result["provenance"]["gcf"]["ranks"], 2)
        first = deepcopy(result)
        with patch("npkey.reference_selftest.execute") as engine:
            self.assertEqual(assign_gcfs(result, self.reference, self.output, cutoff=0.4), first)
        engine.assert_not_called()  # The cached query database is reused without re-running.

    def test_unassigned_and_no_features_keep_all_bgc_candidates(self):
        self.build()
        self.distances = [0.41, 0.9]
        result = self.assign(self.evidence())
        self.assertEqual(result["regions"][0]["gcf_status"], "unassigned")
        self.assertIsNone(result["regions"][0]["gcf_id"])
        self.assertEqual(len(result["gcf_matches"]), 2)
        self.has_features = False
        self.distances = [0.0, 0.0]
        result = self.assign(self.evidence(), cutoff=0.5)
        self.assertEqual(result["regions"][0]["gcf_status"], "no_features")
        self.assertTrue(all(not hit["within_cutoff"] for hit in result["gcf_matches"]))

    def test_exact_cutoff_is_accepted_and_changes_have_separate_cache(self):
        self.build()
        self.distances = [0.4, 0.8]
        first = deepcopy(self.assign(self.evidence()))
        second = self.assign(self.evidence(), cutoff=0.39)
        self.assertEqual(first["regions"][0]["gcf_status"], "assigned")
        self.assertEqual(second["regions"][0]["gcf_status"], "unassigned")
        self.assertNotEqual(first["provenance"]["gcf"]["query_db"], second["provenance"]["gcf"]["query_db"])

    def test_no_bgcs_is_valid_without_invoking_engine(self):
        self.build()
        evidence = self.evidence()
        evidence["regions"] = []
        with patch("npkey.reference_selftest.execute") as engine:
            result = assign_gcfs(evidence, self.reference, self.output, cutoff=0.4)
        engine.assert_not_called()
        self.assertEqual(result["gcf_matches"], [])
        self.assertIsNone(result["provenance"]["gcf"]["query_db"])
        self.assertEqual(save_results(result, self.output)["status"], "complete")

    def test_changed_bgc_or_model_is_rejected(self):
        self.build()
        evidence = self.evidence()
        with Path(evidence["regions"][0]["bgc_path"]).open("a") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(ValueError, "BGC file changed"):
            self.assign(evidence)
        evidence = self.evidence()
        with (self.reference / "engine/result/data.db").open("ab") as handle:
            handle.write(b"modified")
        with self.assertRaisesRegex(ValueError, "database checksum"):
            self.assign(evidence)

    def test_failed_command_keeps_prediction_and_has_no_completed_query(self):
        self.build()
        evidence = self.evidence()
        original = deepcopy(evidence)
        def fail(command, log):
            if "--version" in command:
                Path(log).write_text(VERSION)
            else:
                raise subprocess.CalledProcessError(1, command)
        with patch("npkey.reference_selftest.execute", side_effect=fail):
            with self.assertRaises(subprocess.CalledProcessError):
                assign_gcfs(evidence, self.reference, self.output, cutoff=0.4)
        self.assertEqual(evidence, original)
        self.assertEqual(list(self.output.rglob("query.db")), [])
        self.assertTrue(list(self.output.glob("antismash/*/evidence.json")))
        self.assertEqual(self.assign(evidence)["regions"][0]["gcf_status"], "assigned")

    def test_bad_memberships_and_missing_query_rows_are_explicit(self):
        self.build()
        result = self.assign(self.evidence())
        path = Path(result["provenance"]["gcf"]["query_db"])
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("UPDATE gcf_membership SET gcf_id=999 WHERE rank=0")
        with self.assertRaisesRegex(ValueError, "Invalid GCF"):
            self.assign(self.evidence())
        with closing(sqlite3.connect(path)) as db, db:
            db.execute("DELETE FROM bgc")
        with self.assertRaisesRegex(ValueError, "every input BGC"):
            self.assign(self.evidence())

    def test_a_functional_call_is_additive_and_never_moves_the_measurement(self):
        """The entire basis for adding functional predictors at all.

        If an ARTS result could change a distance, a decision or a band, then every
        functional tool added later would quietly rewrite the measurement it was supposed to
        sit beside. So this runs the same genome twice -- once without ARTS, once with -- and
        requires every measurement column to be identical while the functional columns fill in.
        """
        self.build()
        self.evidence()
        metadata = self.root / "metadata.tar.gz"
        write_metadata(metadata, {"BGC0000001": {"accession": "BGC0000001", "version": 1,
                       "compounds": [{"name": "unresolved reference compound",
                                      "databaseIds": []}]}})
        shared = dict(saved_results=self.root / "antismash", mibig_metadata=metadata)
        plain = run(self.root / "genome.gbk", self.output, self.reference, **shared)
        with_arts = run(self.root / "genome.gbk", self.output, self.reference, **shared,
                        arts_dir=arts_tables(self.root / "arts"))

        def row_of(result):
            with Path(result["summary"]).open(newline="", encoding="utf-8") as handle:
                return next(iter(csv.DictReader(handle)))

        before, after = row_of(plain), row_of(with_arts)
        for column in ("region_id", "gcf_id", "gcf_status", "gcf_decision",
                       "gcf_distance_lower_is_closer", "gcf_distance_band",
                       "gcf_distance_cutoff", "nearest_gcf_id", "domain_features",
                       "primary_measures_agreement", "mibig_accessions"):
            with self.subTest(column=column):
                self.assertEqual(before[column], after[column])
        # The functional call arrived, and said nothing before it was run.
        self.assertEqual(before["arts_criteria_met"], "")
        self.assertEqual(after["arts_criteria_met"], "3")
        self.assertEqual(after["arts_criteria"], "bgc_proximity;duplication;phylogeny")
        self.assertEqual(after["arts_core_genes"], "TIGR00001:3")
        self.assertIn("gyrB", after["readout"])
        self.assertIn("target_hypothesis", after["shortlist_reasons"])
        self.assertEqual(before["shortlist_reasons"], "")
        # A reader can tell "ARTS was not run" from "ARTS ran and found nothing here".
        saved = json.loads(Path(with_arts["evidence"]).read_text(encoding="utf-8"))
        self.assertEqual(saved["provenance"]["arts"]["regions_with_a_hypothesis"], 1)
        self.assertNotIn("arts", json.loads(
            Path(plain["evidence"]).read_text(encoding="utf-8"))["provenance"])
        # And only the locus something is true of reaches the shortlist.
        with Path(with_arts["shortlist"]).open(newline="", encoding="utf-8") as handle:
            listed = list(csv.DictReader(handle))
        self.assertEqual([one["region_id"] for one in listed], [after["region_id"]])
        self.assertEqual(plain["shortlisted"], 0)

    def test_full_controller_saves_reference_compounds_repeatably(self):
        self.build()
        self.evidence()
        metadata = self.root / "metadata.tar.gz"
        write_metadata(metadata, {"BGC0000001": {"accession": "BGC0000001", "version": 1,
                       "compounds": [{"name": "unresolved reference compound", "databaseIds": []}]}})
        first = run(self.root / "genome.gbk", self.output, self.reference,
                    saved_results=self.root / "antismash", mibig_metadata=metadata)
        second = run(self.root / "genome.gbk", self.output, self.reference,
                     saved_results=self.root / "antismash", mibig_metadata=metadata)
        self.assertEqual(first, second)
        with closing(sqlite3.connect(first["database"])) as db:
            self.assertEqual(db.execute("SELECT count(*) FROM runs").fetchone()[0], 1)
            self.assertEqual(db.execute("SELECT count(*) FROM regions").fetchone()[0], 1)
            self.assertEqual(db.execute("SELECT count(*) FROM gcf_matches").fetchone()[0], 2)
            self.assertEqual(db.execute("SELECT count(*) FROM bgc_compounds").fetchone()[0], 1)
        saved = json.loads(Path(first["evidence"]).read_text())
        self.assertEqual(len(saved["compounds"]), 1)
        self.assertIn("BGC0000001", saved["reference_bgcs"])
        self.assertIn("BGC0000001", Path(first["summary"]).read_text())

    def test_project_run_preserves_chemical_evidence_on_unassigned_region(self):
        self.build()
        evidence = self.evidence()
        self.distances = [0.5, 0.6]
        path = Path(evidence["provenance"]["result_json"])
        data = json.loads(path.read_text())
        modules = data["records"][0]["modules"]
        modules["antismash.modules.clusterblast"] = {"knowncluster": {
            "data_version": "4.0", "results": [{"region_number": 1, "ranking": [
                [{"accession": "BGC0000001.5", "description": "reference product"}, {"similarity": 70}]]}]}}
        modules["antismash.modules.nrps_pks"] = {
            "region_predictions": {"1": [{"smiles": "CC", "polymer": "(Ala)", "ordering": ["gene_1"]}]},
            "domain_predictions": {"nrpspksdomains_gene_1_AMP-binding.1": {"prediction": "Ala"}},
            "consensus": {"nrpspksdomains_gene_1_AMP-binding.1": "ala"},
        }
        path.write_text(json.dumps(data))
        metadata = self.root / "metadata.tar.gz"
        write_metadata(metadata, {"BGC0000001": {"accession": "BGC0000001", "version": 5,
                                                "compounds": [{"name": "reference compound"}]}})
        db = self.root / "project.sqlite"
        result = run(self.root / "genome.gbk", self.output, self.reference, saved_results=path.parent,
                     mibig_metadata=metadata, project_db=db, isolate_id="isolate-1", private_genome=True)
        exported = json.loads(Path(result["evidence"]).read_text())
        region = exported["regions"][0]
        self.assertEqual(region["gcf_status"], "unassigned")
        self.assertEqual(region["annotations"]["nrps_pks"]["scaffold_predictions"][0]["smiles"], "CC")
        self.assertIn("nrpspksdomains_gene_1_AMP-binding.1", region["annotations"]["nrps_pks"]["domain_predictions"])
        # Unassigned, so its nearest family's chemistry is readable as a neighbour and labelled
        # as one. The region keeps no accepted family, which is what the status reports.
        self.assertEqual([link[2] for link in exported["region_bgcs"]], ["nearest_family"])
        with Path(result["summary"]).open(newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["knownclusterblast_reference_compounds"], "reference compound")
        self.assertEqual(row["mibig_accessions"], "")
        self.assertEqual(row["isolate_id"], "isolate-1")
        # Task 8: the parsed chemistry reaches the summary instead of only evidence.json.
        self.assertEqual(row["substrate_calls"], "gene_1:AMP-binding.1=ala")
        self.assertEqual((row["nrps_pks_polymer"], row["nrps_pks_smiles"]), ("(Ala)", "CC"))
        self.assertEqual(row["annotated_gene_functions"], "biosynthetic NRPS: Condensation")
        self.assertEqual(row["chemistry_evidence"], "model_call:4")
        # Task 7 compares the two loci's own facts, so a full run leaves this locus's behind.
        with closing(sqlite3.connect(db)) as project:
            stored = project.execute("SELECT facts FROM locus_chemistry").fetchall()
        self.assertEqual(len(stored), 1)
        self.assertEqual(json.loads(stored[0][0]), region["annotations"]["chemistry"])
        self.assertEqual(len(isolate_history(db, "isolate-1")["genomes"]), 1)

    def test_production_files_stay_within_their_declared_budget(self):
        """The only mechanical brake on the pipeline accreting welded-on fixes.

        An overrun must be a decision: raise the number here, or name the file in BUDGETS,
        rather than deleting the test. `calibration.py` is a measurement harness over the
        engine, not a pipeline stage, which is why it gets its own larger ceiling.
        `gcf_assignment.py` held a raised ceiling of 210 and then 260 while it both read
        BiG-SLiCE's output and decided what the numbers support. Reading that output moved
        to `bigslice_results.py`, as `antismash_results.py` is separate from `antismash.py`,
        and the exemption was given back rather than kept: an overrun is a reason to look
        for the boundary the file is missing before it is a reason to raise a number.
        """
        budgets = {"calibration.py": 380}
        root = Path(__file__).resolve().parents[1]
        for path in [root / "main.py", *sorted((root / "npkey").glob("*.py"))]:
            with self.subTest(file=path.name):
                lines = len(path.read_text(encoding="utf-8").splitlines())
                self.assertLessEqual(lines, budgets.get(path.name, 200))

    def test_assignment_to_a_family_without_reference_members_is_reported(self):
        self.build()
        manifest_path = self.reference / "reference.json"
        manifest = json.loads(manifest_path.read_text())
        manifest["families"]["1"] = []  # A centroid whose MIBiG records all missed the threshold.
        manifest_path.write_text(json.dumps(manifest))
        result = self.assign(self.evidence())
        region = result["regions"][0]
        self.assertEqual(region["gcf_status"], "assigned")
        self.assertEqual(region["gcf_id"], 1)
        issue = next(row for row in result["issues"]
                     if row["issue"] == "assigned_family_has_no_reference_members")
        self.assertEqual(issue["region_ids"], [region["region_id"]])
        self.assertFalse(issue["reference_compounds_available"])
        self.assertEqual(self.assign(deepcopy(result))["issues"], result["issues"])

    def test_knownclusterblast_release_mismatch_is_reported_not_silent(self):
        self.build()
        evidence = self.evidence()
        path = Path(evidence["provenance"]["result_json"])
        data = json.loads(path.read_text())
        data["records"][0]["modules"]["antismash.modules.clusterblast"] = {"knowncluster": {
            "data_version": "4.1", "results": [{"region_number": 1, "ranking": [
                [{"accession": "BGC0000001.5", "description": "reference product"},
                 {"similarity": 70}]]}]}}
        path.write_text(json.dumps(data))
        metadata = self.root / "metadata.tar.gz"
        write_metadata(metadata, {"BGC0000001": {"accession": "BGC0000001", "version": 5,
                                                 "compounds": [{"name": "reference compound"}]}})
        result = run(self.root / "genome.gbk", self.output, self.reference,
                     saved_results=path.parent, mibig_metadata=metadata)
        exported = json.loads(Path(result["evidence"]).read_text())
        lookup = exported["provenance"]["compounds"]["reference_lookup"]
        self.assertEqual(lookup["knownclusterblast_data_versions"], ["4.1"])
        self.assertEqual(lookup["status_counts"], {"unverified_reference_release": 1})
        issue = next(row for row in exported["issues"]
                     if row["issue"] == "knownclusterblast_release_mismatch")
        self.assertEqual(issue["expected_release"], "4.0")
        self.assertEqual(issue["hits_without_reference_compounds"], 1)
        with Path(result["summary"]).open(newline="") as handle:
            self.assertEqual(next(csv.DictReader(handle))["knownclusterblast_reference_compounds"], "")

    def test_invalid_settings_are_not_silently_coerced(self):
        self.build()
        for options in ({"cutoff": float("nan")}, {"cutoff": -1}, {"ranks": 0}, {"ranks": 1.5},
                        {"unit": "protocluster"}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.assign(self.evidence(), **options)

    def manifest(self, **changes):
        path = self.reference / "reference.json"
        manifest = dict(json.loads(path.read_text()), **changes)
        path.write_text(json.dumps(manifest))
        return manifest

    # Task 2: one comparison unit on both sides.

    def test_candidate_clusters_are_queried_beside_the_region_without_neighbouring(self):
        self.candidates = [(1, "single", 0, 45), (2, "neighbouring", 0, 87)]
        self.build()
        result = self.assign(self.evidence())
        region = result["regions"][0]
        self.assertEqual([one["scope"] for one in region["comparison_units"]], ["candidate_cluster"])
        unit = region["comparison_units"][0]
        self.assertEqual(unit["unit_id"], f"{region['region_id']}-cand001")
        self.assertEqual((unit["start"], unit["end"]), (0, 45))
        self.assertEqual([hit["rank"] for hit in unit["matches"]], [1, 2])
        self.assertEqual([hit["distance"] for hit in unit["matches"]], self.distances)
        self.assertEqual(unit["dropped_cds"], ["cand2", "gene_1"])  # Genes straddling the cut.
        self.assertEqual([hit["region_id"] for hit in result["gcf_matches"]],
                         [region["region_id"]] * 2)
        self.assertEqual(result["provenance"]["gcf"]["comparison_unit"], "region")
        self.assertEqual(region["gcf_nearest"]["scope"], "region")
        self.assertEqual(self.assign(deepcopy(result)), result)

    def test_the_chosen_unit_drives_the_region_flag_and_is_recorded(self):
        self.candidates = [(1, "single", 0, 45)]
        self.build()
        self.distances = [0.45, 0.9]
        region = self.assign(self.evidence(), unit="candidate_cluster")["regions"][0]
        self.assertEqual(region["gcf_status"], "unassigned")
        self.assertEqual(region["gcf_nearest"]["unit_id"], f"{region['region_id']}-cand001")
        self.assertEqual(region["gcf_nearest"]["scope"], "candidate_cluster")
        result = self.assign(self.evidence(), unit="candidate_cluster", cutoff=0.5)
        self.assertEqual(result["regions"][0]["gcf_status"], "assigned")
        self.assertEqual(result["regions"][0]["gcf_id"], 1)
        self.assertEqual(result["provenance"]["gcf"]["comparison_unit"], "candidate_cluster")

    def test_a_candidate_cluster_run_repeats_byte_for_byte(self):
        self.candidates = [(1, "single", 0, 45)]
        self.build()
        self.evidence()
        metadata = self.root / "metadata.tar.gz"
        write_metadata(metadata, {"BGC0000001": {"accession": "BGC0000001", "version": 1,
                                                 "compounds": [{"name": "reference compound"}]}})
        first = run(self.root / "genome.gbk", self.output, self.reference,
                    saved_results=self.root / "antismash", mibig_metadata=metadata,
                    unit="candidate_cluster")
        second = run(self.root / "genome.gbk", self.output, self.reference,
                     saved_results=self.root / "antismash", mibig_metadata=metadata,
                     unit="candidate_cluster")
        self.assertEqual(first, second)
        self.assertEqual(Path(first["summary"]).read_bytes(), Path(second["summary"]).read_bytes())
        exported = json.loads(Path(first["evidence"]).read_text())
        unit = exported["regions"][0]["comparison_units"][0]
        self.assertEqual(unit["kind"], "single")
        self.assertEqual(exported["regions"][0]["gcf_nearest"]["scope"], "candidate_cluster")
        with Path(first["summary"]).open(newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["comparison_unit"], "candidate_cluster")
        self.assertEqual(row["comparison_unit_id"], unit["unit_id"])
        self.assertEqual(row["gcf_decision"], "uncalibrated")

    def test_a_region_without_candidate_clusters_falls_back_to_the_region(self):
        self.build()
        region = self.assign(self.evidence(), unit="candidate_cluster")["regions"][0]
        self.assertEqual(region["comparison_units"], [])
        self.assertEqual(region["gcf_nearest"]["scope"], "region")
        self.assertEqual(region["gcf_status"], "assigned")

    def test_a_candidate_slice_with_no_domains_is_not_assigned(self):
        self.candidates = [(1, "single", 0, 45)]
        self.build()
        self.has_features = lambda name: "-cand" not in name
        result = self.assign(self.evidence(), unit="candidate_cluster")
        region = result["regions"][0]
        self.assertEqual(region["comparison_units"][0]["gcf_status"], "no_features")
        self.assertEqual(region["gcf_status"], "no_features")
        self.assertIsNone(region["gcf_id"])
        self.assertEqual(region["gcf_nearest"]["decision"], "no_features")
        self.assertFalse(region["gcf_nearest"]["within_cutoff"])
        # The whole-region query is unaffected and keeps its own candidates.
        self.assertEqual([hit["within_cutoff"] for hit in result["gcf_matches"]], [True, False])

    def test_a_candidate_unit_missing_from_the_results_is_explicit(self):
        self.candidates = [(1, "single", 0, 45)]
        self.build()
        result = self.assign(self.evidence())
        with closing(sqlite3.connect(result["provenance"]["gcf"]["query_db"])) as db, db:
            db.execute("DELETE FROM bgc WHERE orig_filename LIKE '%-cand001%'")
        with self.assertRaisesRegex(ValueError, "every input BGC"):
            self.assign(self.evidence())

    # Task 3: thresholds calibrated in the regime they are used.

    def test_an_uncalibrated_reference_is_advisory_not_a_decision(self):
        self.build()
        result = self.assign(self.evidence())
        self.assertIsNone(result["provenance"]["gcf"]["calibration"])
        self.assertEqual(result["provenance"]["gcf"]["calibration_status"], "uncalibrated")
        self.assertEqual(result["regions"][0]["gcf_nearest"]["decision"], "uncalibrated")
        issue = next(row for row in result["issues"] if row["issue"] == "reference_not_calibrated")
        self.assertTrue(issue["accept_reject_is_advisory"])
        self.assertEqual(self.assign(deepcopy(result))["issues"], result["issues"])

    def test_a_recorded_calibration_supplies_the_cutoff_and_the_decision(self):
        self.build()
        self.manifest(calibration={"floor": 0.3, "noise_floor": 0.8, "per_class_support": {}})
        self.distances = [0.35, 0.9]
        result = self.assign(self.evidence(), cutoff=None)  # Let the reference supply it.
        self.assertEqual(result["provenance"]["gcf"]["cutoff"], 0.3)
        self.assertEqual(result["provenance"]["gcf"]["calibration_status"], "calibrated")
        self.assertEqual(result["regions"][0]["gcf_nearest"]["decision"], "outside_cutoff")
        self.assertNotIn("reference_not_calibrated", [row["issue"] for row in result["issues"]])
        self.manifest(calibration={"floor": 0.4, "noise_floor": 0.8, "per_class_support": {}})
        result = self.assign(self.evidence(), cutoff=None)
        self.assertEqual(result["provenance"]["gcf"]["cutoff"], 0.4)
        self.assertEqual(result["regions"][0]["gcf_nearest"]["decision"], "within_cutoff")

    def test_an_uncalibrated_reference_reports_a_distance_but_names_no_family(self):
        """The build threshold bands a distance; on its own it no longer identifies a family.

        It is the line BiG-SLiCE drew clustering MIBiG against itself. Carried across to
        query-against-reference nothing has measured it, and naming a family is what
        transfers that family's documented compounds onto a locus. On B. subtilis 168 all
        nine documented clusters fell outside it while the nearest family was right for
        seven, so the distance and the nearest family are still reported in full.
        """
        self.build()
        self.distances = [0.2, 0.9]
        result = assign_gcfs(self.evidence(), self.reference, self.output)
        region = result["regions"][0]
        self.assertEqual(region["gcf_status"], "unassigned")
        self.assertIsNone(region["gcf_id"])
        self.assertEqual(region["gcf_nearest"]["nearest_gcf_id"], 1)
        self.assertEqual(region["gcf_nearest"]["distance"], 0.2)
        self.assertEqual(region["gcf_nearest"]["decision"], "uncalibrated")
        # Banding is untouched: the disagreement with KnownClusterBlast is read off it.
        self.assertTrue(region["gcf_nearest"]["within_cutoff"])
        self.assertFalse(result["provenance"]["gcf"]["assigns_families"])
        issue = next(row for row in result["issues"]
                     if row["issue"] == "reference_not_calibrated")
        self.assertFalse(issue["families_assigned"])
        # An operator who states a cutoff has taken that decision, and keeps the claim.
        kept = self.assign(self.evidence(), cutoff=0.4)
        self.assertEqual(kept["regions"][0]["gcf_status"], "assigned")
        self.assertTrue(kept["provenance"]["gcf"]["assigns_families"])

    def test_an_unusable_calibration_is_refused_rather_than_ignored(self):
        self.build()
        for calibration in ({"floor": 0.9, "noise_floor": 0.4}, {"floor": None, "noise_floor": 1.0},
                            {"noise_floor": 1.0}, {"floor": float("inf"), "noise_floor": 2.0}):
            self.manifest(calibration=calibration)
            with self.subTest(calibration=calibration):
                with self.assertRaisesRegex(ValueError, "calibration"):
                    self.assign(self.evidence())

    # Task 4: self-describing metrics and suppressed noise.

    def test_noise_above_the_calibrated_floor_is_not_reported_as_a_nearest_family(self):
        self.build()
        self.manifest(calibration={"floor": 0.3, "noise_floor": 0.5, "per_class_support": {}})
        self.distances = [0.7, 0.9]
        result = self.assign(self.evidence())
        region = result["regions"][0]
        self.assertEqual(region["gcf_nearest"]["decision"], "no_usable_nearest_family")
        self.assertEqual(region["gcf_nearest"]["distance"], 0.7)  # Raw values stay in evidence.
        issue = next(row for row in result["issues"]
                     if row["issue"] == "nearest_family_above_noise_floor")
        self.assertEqual(issue["region_ids"], [region["region_id"]])
        self.assertEqual(issue["noise_floor"], 0.5)
        with Path(save_results(result, self.output)["summary"]).open(newline="") as handle:
            row = next(csv.DictReader(handle))
        self.assertEqual(row["gcf_decision"], "no_usable_nearest_family")
        self.assertEqual(row["nearest_gcf_id"], "")
        self.assertEqual(row["nearest_mibig_accessions"], "")
        self.assertEqual(row["gcf_distance_lower_is_closer"], "0.7")

    def test_summary_columns_state_direction_and_provenance_states_scale(self):
        self.build()
        result = self.assign(self.evidence())
        metrics = result["provenance"]["gcf"]["metrics"]
        self.assertEqual(metrics["gcf_distance"]["direction"], "lower_is_closer")
        self.assertEqual(metrics["gcf_distance"]["range"], [0, 2])
        self.assertEqual(metrics["knownclusterblast_similarity"]["direction"], "higher_is_closer")
        self.assertEqual(metrics["knownclusterblast_similarity"]["range"], [0, 100])
        with Path(save_results(result, self.output)["summary"]).open(newline="") as handle:
            columns = next(csv.reader(handle))
        for metric in metrics.values():
            self.assertIn(metric["column"], columns)
        self.assertNotIn("distance", columns)
        self.assertEqual(next(row for row in columns if row.startswith("gcf_distance_cutoff")),
                         "gcf_distance_cutoff")

    # Task 6: the gate is the measured feature count, never a class label standing in for it.

    def test_a_sparse_feature_vector_reports_uncalibrated_not_a_confident_accept(self):
        self.build()
        calibration = {"floor": 0.3, "noise_floor": 0.8, "per_class_support": {},
                       "minimum_domain_features": 3}
        self.manifest(calibration=calibration)
        self.distances = [0.2, 0.9]
        result = self.assign(self.evidence())
        region = result["regions"][0]
        self.assertEqual(region["domain_features"], 2)  # Below the measured floor of three.
        self.assertEqual(region["gcf_nearest"]["decision"], "uncalibrated")
        self.assertEqual(region["gcf_status"], "assigned")  # The flag still states the distance rule.
        issue = next(row for row in result["issues"]
                     if row["issue"] == "domain_features_below_calibrated_floor")
        self.assertEqual(issue["region_ids"], [region["region_id"]])
        self.assertEqual(issue["minimum_domain_features"], 3)
        self.assertEqual(self.assign(deepcopy(result))["issues"], result["issues"])
        self.manifest(calibration=dict(calibration, minimum_domain_features=2))
        result = self.assign(self.evidence())
        self.assertEqual(result["regions"][0]["gcf_nearest"]["decision"], "within_cutoff")
        self.assertNotIn("domain_features_below_calibrated_floor",
                         [row["issue"] for row in result["issues"]])

    # Task 9: the coordinates every distance was computed from, not just the scalar.

    def test_the_feature_space_is_kept_per_unit_not_just_its_count(self):
        self.candidates = [(1, "single", 0, 45)]
        self.build()
        result = self.assign(self.evidence())
        region = result["regions"][0]
        self.assertEqual(region["domain_vector"],
                         [{"hmm_id": 13, "domain": "PKS_KS", "value": 255},
                          {"hmm_id": 84, "domain": "AMP-binding", "value": 255}])
        self.assertEqual(region["domain_features"], 2)
        self.assertEqual(region["comparison_units"][0]["domain_vector"], region["domain_vector"])
        saved = save_results(result, self.output)
        with closing(sqlite3.connect(saved["database"])) as db:
            profile = db.execute("SELECT unit_id, scope, rank, distance FROM gcf_matches "
                                 "ORDER BY unit_id, rank").fetchall()
            domains = db.execute("SELECT unit_id, hmm_id, domain FROM unit_domains "
                                 "ORDER BY unit_id, hmm_id").fetchall()
        self.assertEqual({row[1] for row in profile}, {"region", "candidate_cluster"})
        self.assertEqual(len(profile), 4)  # Two comparison units, each with its two ranks.
        self.assertEqual({row[2] for row in domains}, set(DOMAINS.values()))
        self.assertEqual(len(domains), 4)
        self.assertEqual(save_results(deepcopy(result), self.output), saved)

    def test_the_default_distance_profile_is_more_than_three_numbers(self):
        self.build()
        families = dict(json.loads((self.reference / "reference.json").read_text())["families"])
        families.update({str(number): [] for number in range(3, 14)})
        self.manifest(families=families)
        self.assertEqual(self.assign(self.evidence())["provenance"]["gcf"]["ranks"], RANKS)

    def test_a_reference_without_hmm_names_keeps_the_ids_and_says_so(self):
        self.build()
        with closing(sqlite3.connect(self.reference / "engine/result/data.db")) as db, db:
            db.execute("DROP TABLE hmm")
        self.manifest(model_id=checksum(self.reference / "engine/result/data.db"))
        result = self.assign(self.evidence())
        vector = result["regions"][0]["domain_vector"]
        self.assertEqual([entry["hmm_id"] for entry in vector], sorted(DOMAINS))
        self.assertEqual({entry["domain"] for entry in vector}, {None})
        issue = next(row for row in result["issues"]
                     if row["issue"] == "reference_hmm_names_unavailable")
        self.assertIn("hmm", issue["detail"])
        self.assertEqual(result["regions"][0]["gcf_status"], "assigned")  # Never a blocked run.

    # Task 5: the reference build verifies itself and records the result.

    def test_the_build_stamps_a_passing_self_retrieval_of_its_own_records(self):
        self.build()
        stamp = json.loads((self.reference / "reference.json").read_text())["self_retrieval"]
        self.assertEqual(stamp["status"], "passed")
        self.assertEqual([sample["accession"] for sample in stamp["samples"]],
                         ["BGC0000001", "BGC0000002"])
        self.assertEqual([sample["expected_gcf_id"] for sample in stamp["samples"]], ["1", "2"])
        self.assertTrue(all(sample["returned_own_family"] for sample in stamp["samples"]))
        self.assertEqual(stamp["records_missing"], [])

    def test_a_failing_self_retrieval_is_recorded_and_still_publishes(self):
        self.self_retrieval_distance = 0.9
        self.assertEqual(self.build(), self.reference)  # A check must not block the build.
        stamp = json.loads((self.reference / "reference.json").read_text())["self_retrieval"]
        self.assertEqual(stamp["status"], "failed")
        self.assertEqual(stamp["failures"], ["BGC0000001", "BGC0000002"])
        result = self.assign(self.evidence())
        self.assertEqual(result["provenance"]["gcf"]["self_retrieval_status"], "failed")
        issue = next(row for row in result["issues"]
                     if row["issue"] == "reference_self_retrieval_unverified")
        self.assertEqual(issue["status"], "failed")

    def test_a_reference_built_before_the_gate_is_stamped_without_rebuilding(self):
        self.build()
        manifest = self.manifest()
        del manifest["self_retrieval"], manifest["calibration"]
        (self.reference / "reference.json").write_text(json.dumps(manifest))
        with patch("npkey.gcf_reference.execute", side_effect=self.build_command) as engine:
            self.assertEqual(prepare_reference(self.archive, self.reference, self.hmm), self.reference)
        self.assertEqual(engine.call_count, 1)  # Version check only; no rebuild.
        stamped = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(stamped["self_retrieval"]["status"], "passed")
        self.assertIsNone(stamped["calibration"])
        self.assertEqual(self.assign(self.evidence())["regions"][0]["gcf_status"], "assigned")

    def test_an_unverified_reference_still_runs_and_says_so(self):
        self.build()
        for stamp, expected in ((None, "unverified"), ({"status": "failed"}, "failed"),
                                ("passed", "unverified")):  # A non-dict stamp is not a pass.
            self.manifest(self_retrieval=stamp)
            with self.subTest(stamp=stamp):
                result = self.assign(self.evidence())
                self.assertEqual(result["regions"][0]["gcf_status"], "assigned")
                self.assertEqual(result["provenance"]["gcf"]["self_retrieval_status"], expected)
                self.assertTrue(any(row["issue"] == "reference_self_retrieval_unverified"
                                    for row in result["issues"]))

    def test_record_accounting_balances_and_a_material_drop_is_recorded(self):
        def omit_one(command, log):
            self.build_command(command, log)
            if "--version" not in command:
                with closing(sqlite3.connect(self.reference / "engine/result/data.db")) as db, db:
                    db.execute("DELETE FROM bgc WHERE orig_filename='BGC0000002.gbk'")

        with patch("npkey.gcf_reference.execute", side_effect=omit_one):
            prepare_reference(self.archive, self.reference, self.hmm)
        manifest = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(manifest["input_record_count"],
                         manifest["parsed_record_count"] + len(manifest["excluded_records"]))
        self.assertEqual(manifest["dropped_record_fraction"], 0.5)
        issue = next(row for row in manifest["issues"]
                     if row["issue"] == "reference_records_dropped")
        self.assertEqual(issue["excluded_record_count"], 1)
        self.assertEqual(json.loads((self.reference / "reference.json").read_text()), manifest)

    def test_a_complete_reference_records_no_dropped_records(self):
        self.build()
        manifest = json.loads((self.reference / "reference.json").read_text())
        self.assertEqual(manifest["dropped_record_fraction"], 0.0)
        self.assertEqual(manifest["issues"], [])
