"""Task 7: findings keyed to the DNA, and a two-BGC review whose verdict is traceable."""

from contextlib import redirect_stdout
import csv
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from npkey.io_utils import checksum
from npkey.project import main as project_main
from npkey.project_store import isolate_history, register_finding
from npkey.review import main as review_main, review
from npkey.sequence_catalog import compare_and_register

PROTEIN = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQ"
FRAGMENT = "ACDEFGHIKLMNPQ"
CONDENSATION = "biosynthetic NRPS: Condensation"
METHYLTRANSFERASE = "biosynthetic-additional SMCOG1062:methyltransferase"


def chemistry(substrate, functions=(CONDENSATION,)):
    """The per-gene facts stage 2 records, in the shape `antismash_evidence` writes them."""
    facts = [{"kind": "substrate", "gene": "gene_1", "position": 0, "label": "AMP-binding.1",
              "value": substrate, "source": "consensus",
              "evidence": "model_call" if substrate else "unknown"}]
    facts.extend({"kind": "gene_function", "gene": "gene_1", "position": 0, "label": label,
                  "value": label, "source": "gene_functions", "evidence": "model_call"}
                 for label in functions)
    return facts


class ReviewTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.db = self.root / "project.sqlite"

    def region_file(self, name, protein):
        path = self.root / f"{name}.region001.gbk"
        record = SeqRecord(Seq("ATG" * 40), id=name)
        record.annotations["molecule_type"] = "DNA"
        record.features = [SeqFeature(SimpleLocation(0, 120), type="CDS",
                                      qualifiers={"locus_tag": ["gene_1"], "translation": [protein]})]
        SeqIO.write(record, path, "genbank")
        return path

    def region(self, name, protein, *, facts, contig_edge=False):
        path = self.region_file(name, protein)
        return {"region_id": f"region-{name}", "locus_id": f"locus-{name}", "sequence_id": "contig",
                "start": 0, "end": 120, "contig_edge": contig_edge, "bgc_path": str(path),
                "bgc_checksum": checksum(path), "annotations": {"chemistry": facts},
                # Stage 3 records a verdict on every region, so any real evidence.json has one.
                "gcf_nearest": {"unit_id": f"region-{name}", "scope": "region",
                                "nearest_gcf_id": None, "distance": None, "domain_features": 0,
                                "within_cutoff": None, "decision": "no_result"}}

    def enrol(self, isolate, genome, regions, *, add_to_collection=False, issues=()):
        evidence = {"provenance": {"genome": {"checksum": genome,
                                              "genbank_path": str(self.root / "assembly.gbk")}},
                    "regions": regions, "issues": list(issues)}
        return compare_and_register(evidence, self.db, isolate, add_to_collection=add_to_collection)

    def neighbour(self, *, facts=None, findings=((("spectrum", "measured", "observed_in_sample"),
                                                  "GNPS:FEATURE-1", "extract-1"),)):
        """One earlier isolate whose locus carries whatever findings the case needs."""
        facts = chemistry("ala") if facts is None else facts
        region = self.region("p17", PROTEIN, facts=facts)
        self.enrol("ISO-P", "genome-p", [region], add_to_collection=True)
        return [register_finding(self.db, "ISO-P", "genome-p", "locus-p17", *kinds, source,
                                 sample_id=sample) for kinds, source, sample in findings]

    def reviewed(self, regions, *, issues=(), **options):
        evidence = self.enrol("ISO-Q", "genome-q", regions, issues=issues)
        path = self.root / "evidence.json"
        path.write_text(json.dumps(evidence), encoding="utf-8")
        summary = review(self.db, path, self.root / "candidate_review.csv", **options)
        with (self.root / "candidate_review.csv").open(newline="", encoding="utf-8") as handle:
            rows = {row["query_region_id"]: row for row in csv.DictReader(handle)}
        self.assertEqual(summary["pairs"], len(rows))
        return rows

    def test_the_three_cases_reach_their_intended_decisions(self):
        """An exact rediscovery, a credible analog, and a locus truncated at a contig break."""
        self.neighbour()
        rows = self.reviewed([
            self.region("q41", PROTEIN, facts=chemistry("ala")),
            self.region("q42", PROTEIN, facts=chemistry("val")),
            self.region("q43", FRAGMENT, facts=chemistry("ala"), contig_edge=True),
        ])
        self.assertEqual(rows["region-q41"]["decision"], "check_rediscovery")
        self.assertEqual(rows["region-q41"]["decision_step"], "3_documented_chemistry_on_neighbour")
        self.assertEqual(rows["region-q41"]["differences"], "")
        self.assertEqual(rows["region-q41"]["neighbour_locus_id"], "locus-p17")
        self.assertEqual(rows["region-q41"]["neighbour_relation"], "other_isolate")
        self.assertEqual(rows["region-q41"]["query_coverage_higher_is_more_complete"], "1.0")
        self.assertEqual(rows["region-q42"]["decision"], "possible_analog")
        self.assertEqual(rows["region-q42"]["decision_step"], "2_module_or_tailoring_difference")
        self.assertEqual(rows["region-q42"]["differences"],
                         "substrate 1: AMP-binding.1=val vs AMP-binding.1=ala")
        # Truncation must never reach `possible_analog`: a contig break would then generate novelty.
        self.assertEqual(rows["region-q43"]["decision"], "unresolved")
        self.assertEqual(rows["region-q43"]["decision_step"], "1_core_coverage")
        self.assertIn("query runs off a contig edge", rows["region-q43"]["reason"])
        self.assertIn("neighbour coverage 0.4 below 0.8", rows["region-q43"]["reason"])
        self.assertEqual(rows["region-q43"]["finding_evidence"], "measured:observed_in_sample")

    def test_a_tailoring_gene_on_one_side_only_is_a_credible_difference(self):
        self.neighbour()
        rows = self.reviewed([self.region("q44", PROTEIN,
                                          facts=chemistry("ala", (CONDENSATION, METHYLTRANSFERASE)))])
        self.assertEqual(rows["region-q44"]["decision"], "possible_analog")
        self.assertEqual(rows["region-q44"]["differences"],
                         f"gene function only in query: {METHYLTRANSFERASE}")

    def test_a_predicted_finding_is_never_read_as_documented_chemistry(self):
        self.neighbour(findings=((("prediction", "predicted", "not_measured"), "model-v1", None),))
        rows = self.reviewed([self.region("q41", PROTEIN, facts=chemistry("ala"))])
        self.assertEqual(rows["region-q41"]["decision"], "related_only")
        self.assertEqual(rows["region-q41"]["finding_evidence"], "predicted:not_measured")
        self.assertEqual(rows["region-q41"]["decision_step"],
                         "5_no_difference_and_no_documented_chemistry")

    def test_an_unknown_substrate_call_is_missing_information_not_a_difference(self):
        self.neighbour(findings=())
        rows = self.reviewed([self.region("q41", PROTEIN, facts=chemistry(None))])
        self.assertEqual(rows["region-q41"]["differences"], "")
        self.assertEqual(rows["region-q41"]["decision"], "related_only")

    def test_an_assigned_family_without_reference_members_gets_its_own_state(self):
        self.neighbour(findings=())
        issue = {"issue": "assigned_family_has_no_reference_members",
                 "region_ids": ["region-q41"], "reference_compounds_available": False}
        rows = self.reviewed([self.region("q41", PROTEIN, facts=chemistry("ala"))], issues=[issue])
        self.assertEqual(rows["region-q41"]["decision"], "assigned_family_undocumented")
        self.assertEqual(rows["region-q41"]["decision_step"],
                         "4_assigned_family_has_no_reference_members")

    def test_a_locus_without_recorded_chemistry_is_not_compared_as_if_it_had_none(self):
        """An unrecorded neighbour would otherwise look like a locus that lost every module."""
        self.neighbour(facts=[], findings=())
        rows = self.reviewed([self.region("q41", PROTEIN, facts=chemistry("ala"))])
        self.assertEqual(rows["region-q41"]["differences"], "")
        self.assertEqual(rows["region-q41"]["decision"], "related_only")
        self.assertIn("chemistry not recorded on both sides", rows["region-q41"]["reason"])

    def test_a_review_of_the_same_inputs_repeats_byte_for_byte(self):
        self.neighbour()
        regions = [self.region("q41", PROTEIN, facts=chemistry("ala"))]
        first = self.reviewed(regions)
        before = (self.root / "candidate_review.csv").read_bytes()
        self.assertEqual(self.reviewed(regions), first)
        self.assertEqual((self.root / "candidate_review.csv").read_bytes(), before)

    def test_a_finding_must_point_at_a_locus_this_project_recorded(self):
        self.neighbour(findings=())
        with self.assertRaisesRegex(ValueError, "no such locus"):
            register_finding(self.db, "ISO-P", "genome-p", "locus-absent", "assay", "measured",
                             "observed_in_sample", "plate-1", sample_id="extract-1")
        with self.assertRaisesRegex(ValueError, "must name the sample_id"):
            register_finding(self.db, "ISO-P", "genome-p", "locus-p17", "assay", "measured",
                             "observed_in_sample", "plate-1")
        with self.assertRaisesRegex(ValueError, "not a measurement"):
            register_finding(self.db, "ISO-P", "genome-p", "locus-p17", "prediction", "measured",
                             "not_measured", "model-v1", sample_id="extract-1")
        with self.assertRaisesRegex(ValueError, "Finding result"):
            register_finding(self.db, "ISO-P", "genome-p", "locus-p17", "assay", "measured",
                             "promising", "plate-1", sample_id="extract-1")

    def test_registering_the_same_finding_twice_records_it_once(self):
        first = self.neighbour()[0]
        self.assertEqual(self.neighbour(), [first])
        history = isolate_history(self.db, "ISO-P")
        self.assertEqual([row["finding_id"] for row in history["findings"]], [first])
        self.assertEqual(history["findings"][0]["evidence"], "measured")
        self.assertEqual(history["findings"][0]["sample_id"], "extract-1")
        self.assertEqual([row["locus_id"] for row in history["loci"]], ["locus-p17"])

    def test_both_commands_run_from_the_command_line(self):
        self.neighbour(findings=())
        evidence = self.enrol("ISO-Q", "genome-q", [self.region("q41", PROTEIN, facts=chemistry("ala"))])
        path = self.root / "evidence.json"
        path.write_text(json.dumps(evidence), encoding="utf-8")
        arguments = ["npkey.project", str(self.db), "register-finding", "ISO-P", "genome-p",
                     "locus-p17", "spectrum", "measured", "observed_in_sample", "GNPS:FEATURE-1",
                     "--sample-id", "extract-1"]
        printed = StringIO()
        with redirect_stdout(printed), patch("sys.argv", arguments):
            project_main()
            self.assertEqual(review_main([str(self.db), str(path)]), 0)
        self.assertIn("check_rediscovery", printed.getvalue())
        with (path.parent / "candidate_review.csv").open(newline="", encoding="utf-8") as handle:
            self.assertEqual(next(csv.DictReader(handle))["decision"], "check_rediscovery")
