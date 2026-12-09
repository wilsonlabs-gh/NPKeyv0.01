"""The harness: organism-matched ground truth, recall@1 and the four distributions."""

from contextlib import redirect_stdout
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from npkey.calibration import (_distribution, _feature_floor, _quantile, expected_for,
                               genome_organism, main, measure, organism_index, write_calibration)

from test_antismash import region_files, result_data
from test_compounds import write_metadata
from test_gcf import ReferenceFixture
from test_ingest import genbank, record

ORGANISM = "Bacillus subtilis subsp. subtilis str. 168"
SAME_SPECIES = "Bacillus subtilis subsp. natto BEST195"

ENTRIES = {
    "BGC0000001": {"accession": "BGC0000001", "version": 1, "taxonomy": {"name": ORGANISM},
                   "biosynthesis": {"classes": [{"class": "NRPS"}]}},
    "BGC0000002": {"accession": "BGC0000002", "version": 1,
                   "cluster": {"organism_name": SAME_SPECIES, "biosyn_class": ["RiPP"]}},
    "BGC0000003": {"accession": "BGC0000003", "version": 1,
                   "taxonomy": {"name": "Nocardia unrelated sp. XYZ"},
                   "biosynthesis": {"classes": [{"class": "PKS"}]}},
}


def genome_bytes(organism, identifier="TEST.1", sequence="ATG" * 40):
    item = record(identifier, sequence)
    item.annotations["organism"] = organism
    return genbank(item)


class GroundTruthTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.archive = self.root / "mibig_json_4.0.tar.gz"
        write_metadata(self.archive, ENTRIES)
        self.index = organism_index(self.archive, "4.0")

    def test_expectations_come_from_the_organism_each_record_names(self):
        expected, near = expected_for(ORGANISM, self.index)
        self.assertEqual(sorted(expected), ["BGC0000001"])
        self.assertEqual(expected["BGC0000001"]["classes"], ["NRPS"])
        self.assertEqual(expected["BGC0000001"]["organism"], ORGANISM)
        # Same species, different strain: reported so a spelling difference is visible, not matched.
        self.assertEqual(near, {"BGC0000002": SAME_SPECIES})

    def test_matching_ignores_spacing_and_punctuation_only(self):
        expected, _ = expected_for("bacillus  subtilis subsp subtilis  str 168", self.index)
        self.assertEqual(sorted(expected), ["BGC0000001"])
        for organism in (None, "", "Bacillus", "Escherichia coli K-12"):
            with self.subTest(organism=organism):
                self.assertEqual(expected_for(organism, self.index)[0], {})

    def test_an_unmatched_genus_reports_neither_expected_nor_near(self):
        self.assertEqual(expected_for("Escherichia coli K-12", self.index), ({}, {}))

    def test_the_index_is_stamped_and_a_release_mismatch_indexes_nothing(self):
        self.assertEqual(len(self.index["entries"]), 3)
        self.assertEqual(len(self.index["sha256"]), 64)
        other = self.root / "mibig_json_3.1.tar.gz"
        write_metadata(other, {"BGC0000001": ENTRIES["BGC0000001"]}, release="3.1")
        self.assertEqual(organism_index(other, "4.0")["entries"], [])

    def test_the_organism_is_read_from_the_genome_itself(self):
        path = self.root / "genome.gbk"
        path.write_bytes(genome_bytes(ORGANISM))
        self.assertEqual(genome_organism(path), ORGANISM)


class DistributionTests(unittest.TestCase):
    def test_quantiles_use_nearest_rank_without_interpolating(self):
        values = [round(0.1 * step, 1) for step in range(1, 21)]
        self.assertEqual(_quantile(values, 0.05), 0.1)
        self.assertEqual(_quantile(values, 0.5), 1.0)
        self.assertEqual(_quantile(values, 0.95), 1.9)
        summary = _distribution(reversed(values))
        self.assertEqual(summary["count"], 20)
        self.assertEqual((summary["min"], summary["max"]), (0.1, 2.0))
        self.assertEqual((summary["p05"], summary["median"], summary["p95"]), (0.1, 1.0, 1.9))
        self.assertEqual(_distribution([]), {"count": 0})

    def test_the_feature_floor_is_the_count_at_which_the_distances_start_separating(self):
        """Measure the cause: a sparse vector, not a class name standing in for one."""
        sparse = [[2, 0.9, True], [2, 0.1, False]]
        dense = [[40, 0.1, True], [40, 0.9, False]]
        self.assertEqual(_feature_floor(sparse + dense), 40)
        self.assertEqual(_feature_floor(dense), 40)
        # Nothing separated them at any count, so there is no measured floor to gate on.
        self.assertIsNone(_feature_floor(sparse))
        self.assertIsNone(_feature_floor([]))


class HarnessTests(ReferenceFixture, unittest.TestCase):
    def setUp(self):
        super().setUp()
        self.candidates = [(1, "single", 0, 45), (2, "neighbouring", 0, 87)]
        self.genomes = self.root / "genomes"
        self.metadata = self.root / "mibig_json_4.0.tar.gz"
        write_metadata(self.metadata, ENTRIES)

    def saved_results(self, name, organism=ORGANISM):
        directory = self.genomes / name / "antismash"
        directory.mkdir(parents=True)
        (self.genomes / name / "genome.gbk").write_bytes(genome_bytes(organism))
        data = result_data()
        (directory / "genome.json").write_text(json.dumps(data))
        for filename, contents in region_files(data, self.candidates).items():
            (directory / filename).write_text(contents)

    def run_harness(self, **options):
        return measure(self.reference, self.output / "calibration", self.genomes,
                       self.metadata, executable="bigslice", **options)

    def test_the_harness_reports_both_granularities_and_four_distributions(self):
        self.build()
        self.saved_results("isolate")
        report = self.run_harness()
        entry = report["genomes"][0]
        self.assertEqual(entry["status"], "measured")
        self.assertEqual(entry["organism"], ORGANISM)
        self.assertEqual(entry["expected_accessions"], ["BGC0000001"])
        self.assertEqual(entry["accessions_absent_from_reference"], [])
        self.assertEqual(sorted(entry["granularities"]), ["candidate_cluster", "region"])
        for scope in ("region", "candidate_cluster"):
            with self.subTest(scope=scope):
                block = entry["granularities"][scope]
                self.assertEqual(block["query_units"], 1)
                self.assertEqual(block["recall_at_1"], {
                    "expected": 1, "hits": 1, "value": 1.0,
                    "by_class": {"NRPS": {"expected": 1, "hits": 1, "value": 1.0}}})
                self.assertEqual(block["known_correct"]["median"], 0.2)
                self.assertEqual(block["known_unrelated"]["median"], 0.6)
        # Self-retrieval belongs to the reference, so the build stamps it once, not per genome.
        self.assertEqual(report["reference"]["self_retrieval_status"], "passed")
        self.assertEqual(report["reference"]["calibration_status"], "uncalibrated")
        self.assertEqual(report["ground_truth"]["entries"], 3)
        self.assertTrue((self.output / "calibration/calibration_report.json").is_file())

    def test_the_measured_floor_and_noise_floor_reach_the_reference(self):
        self.build()
        self.saved_results("isolate")
        calibration = self.run_harness()["calibration"]
        self.assertEqual(calibration["comparison_unit"], "region")
        self.assertEqual((calibration["floor"], calibration["noise_floor"]), (0.2, 0.6))
        self.assertTrue(calibration["separable"])
        self.assertEqual(calibration["per_class_support"]["NRPS"],
                         {"correct_pairs": 1, "unrelated_pairs": 1, "recall_at_1": 1.0})
        # The gating number is a feature count, measured where correct and unrelated separate.
        self.assertEqual(calibration["minimum_domain_features"], 2)
        write_calibration(self.reference, calibration)
        result = self.assign(self.evidence(), cutoff=None)  # Let the reference supply it.
        self.assertEqual(result["provenance"]["gcf"]["cutoff"], 0.2)
        self.assertEqual(result["provenance"]["gcf"]["calibration_status"], "calibrated")
        self.assertEqual(result["regions"][0]["gcf_nearest"]["decision"], "within_cutoff")
        self.assertEqual(result["regions"][0]["domain_features"], 2)

    def test_candidate_granularity_is_reported_for_the_same_run(self):
        self.build()
        self.saved_results("isolate")
        report = self.run_harness(unit="candidate_cluster")
        self.assertEqual(report["comparison_unit"], "candidate_cluster")
        self.assertEqual(report["overall"]["candidate_cluster"]["query_units"], 1)
        self.assertEqual(report["overall"]["region"]["query_units"], 1)

    def test_a_single_candidate_corpus_is_reported_rather_than_hidden(self):
        self.candidates = ()
        self.build()
        self.saved_results("isolate")
        candidate = self.run_harness()["overall"]["candidate_cluster"]
        self.assertEqual(candidate["query_units"], 0)
        self.assertEqual(candidate["known_correct"], {"count": 0})
        # Never queried at that granularity, which is not the same as a recall of zero.
        self.assertEqual(candidate["recall_at_1"],
                         {"expected": 0, "hits": 0, "value": None, "by_class": {}})

    def test_unusable_genomes_are_named_rather_than_skipped(self):
        self.build()
        (self.genomes / "no-results").mkdir(parents=True)
        self.saved_results("unknown-organism", organism="Escherichia coli K-12")
        report = self.run_harness()
        statuses = {entry["genome_id"]: entry["status"] for entry in report["genomes"]}
        self.assertEqual(statuses, {"no-results": "no_saved_results",
                                    "unknown-organism": "no_documented_clusters"})
        self.assertIsNone(report["calibration"])

    def test_an_empty_corpus_is_refused_rather_than_reported_as_zero(self):
        self.build()
        self.genomes.mkdir(parents=True)
        with self.assertRaisesRegex(ValueError, "No genome directories"):
            self.run_harness()

    def test_accessions_outside_the_reference_are_not_counted_as_misses(self):
        self.build()
        self.saved_results("isolate")
        absent = dict(ENTRIES, BGC9999999={"accession": "BGC9999999", "version": 1,
                                           "taxonomy": {"name": ORGANISM},
                                           "biosynthesis": {"classes": [{"class": "RiPP"}]}})
        write_metadata(self.metadata, absent)
        entry = self.run_harness()["genomes"][0]
        self.assertEqual(entry["accessions_absent_from_reference"], ["BGC9999999"])
        self.assertEqual(entry["granularities"]["region"]["recall_at_1"]["expected"], 1)
        self.assertEqual(entry["granularities"]["region"]["recall_at_1"]["value"], 1.0)

    def arguments(self, output):
        return ["measure", str(self.reference), str(output), "--results-root", str(self.genomes),
                "--metadata", str(self.metadata)]

    def test_the_command_line_measures_and_writes_the_report(self):
        self.build()
        self.saved_results("isolate")
        output = self.output / "cli"
        printed = io.StringIO()
        with redirect_stdout(printed):
            self.assertEqual(main(self.arguments(output)), 0)
            self.assertEqual(main(self.arguments(output) + ["--write-calibration"]), 0)
        self.assertIn("isolate region: units=1 recall@1=1.0 (1/1)", printed.getvalue())
        report = json.loads((output / "calibration_report.json").read_text())
        self.assertEqual([entry["status"] for entry in report["genomes"]], ["measured"])
        self.assertEqual(json.loads((self.reference / "reference.json").read_text())["calibration"],
                         report["calibration"])

    def test_the_command_line_refuses_to_write_an_unmeasured_calibration(self):
        self.build()
        (self.genomes / "no-results").mkdir(parents=True)
        with self.assertRaisesRegex(ValueError, "Nothing measured"), redirect_stdout(io.StringIO()):
            main(self.arguments(self.output / "cli") + ["--write-calibration"])
        self.assertIsNone(json.loads((self.reference / "reference.json").read_text())["calibration"])
