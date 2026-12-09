"""Candidate-cluster slices must survive Bio.SeqIO as valid antiSMASH 5+ input."""

from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import warnings
from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from npkey.comparison_units import prepare_units, staged_name, unit_id_from
from npkey.io_utils import checksum

SEQUENCE = "ATGAAACCCGGGTTTCATTGGAAATAA" * 8  # 216 nt, no internal stop before the last codon.


def region_record(*, version="8.0.4", edge="False"):
    record = SeqRecord(Seq(SEQUENCE), id="TEST.1", name="TEST", description="test region")
    record.annotations = {"molecule_type": "DNA", "topology": "linear",
                          "structured_comment": {"antiSMASH-Data": {"Version": version}}}
    whole = SimpleLocation(0, len(SEQUENCE), strand=1)
    record.features = [
        SeqFeature(whole, type="region", qualifiers={
            "region_number": ["1"], "contig_edge": [edge], "product": ["NRPS", "T1PKS"]}),
        SeqFeature(SimpleLocation(0, 108, strand=1), type="cand_cluster", qualifiers={
            "candidate_cluster_number": ["1"], "kind": ["single"], "product": ["NRPS"]}),
        SeqFeature(SimpleLocation(0, 108, strand=1), type="protocluster", qualifiers={
            "protocluster_number": ["1"], "product": ["NRPS"]}),
        SeqFeature(SimpleLocation(108, 216, strand=1), type="cand_cluster", qualifiers={
            "candidate_cluster_number": ["2"], "kind": ["chemical_hybrid"], "product": ["T1PKS"]}),
        SeqFeature(whole, type="cand_cluster", qualifiers={
            "candidate_cluster_number": ["3"], "kind": ["neighbouring"], "product": ["NRPS"]}),
        SeqFeature(SimpleLocation(0, 27, strand=1), type="CDS", qualifiers={
            "locus_tag": ["inside"], "translation": ["MKPGFHWK"]}),
        SeqFeature(SimpleLocation(27, 54, strand=1), type="CDS", qualifiers={"locus_tag": ["needs_translation"]}),
        SeqFeature(SimpleLocation(90, 120, strand=1), type="CDS", qualifiers={"locus_tag": ["straddles"]}),
        SeqFeature(SimpleLocation(135, 162, strand=1), type="CDS", qualifiers={
            "locus_tag": ["second_candidate"], "translation": ["MKPGFHWK"]}),
    ]
    return record


class ComparisonUnitTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.source = self.root / "TEST.1.region001.gbk"
        self.write(region_record())
        self.region = {"region_id": "a" * 64, "bgc_path": str(self.source),
                       "bgc_checksum": checksum(self.source), "classes": ["NRPS", "T1PKS"]}

    def write(self, record):
        handle = StringIO()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", BiopythonWarning)
            SeqIO.write(record, handle, "genbank")
        self.source.write_text(handle.getvalue(), encoding="utf-8", newline="\n")

    def units(self):
        return prepare_units(self.region, self.root)

    def read(self, unit):
        with Path(unit["path"]).open(encoding="utf-8") as handle:
            return SeqIO.read(handle, "genbank")

    def test_region_first_then_candidate_clusters_without_neighbouring(self):
        units = self.units()
        self.assertEqual([one["scope"] for one in units],
                         ["region", "candidate_cluster", "candidate_cluster"])
        self.assertEqual(units[0]["path"], str(self.source))
        self.assertEqual(units[0]["checksum"], self.region["bgc_checksum"])
        self.assertEqual([one["candidate_cluster_number"] for one in units[1:]], [1, 2])
        self.assertEqual([one["kind"] for one in units[1:]], ["single", "chemical_hybrid"])
        self.assertEqual([one["start"] for one in units], [0, 0, 108])
        self.assertEqual([one["end"] for one in units], [216, 108, 216])

    def test_slice_round_trips_with_everything_bigslice_needs(self):
        for unit in self.units()[1:]:
            with self.subTest(unit=unit["unit_id"]):
                record = self.read(unit)
                comment = record.annotations["structured_comment"]["antiSMASH-Data"]
                self.assertEqual(comment["Version"], "8.0.4")
                self.assertEqual(record.annotations["molecule_type"], "DNA")
                regions = [f for f in record.features if f.type == "region"]
                self.assertEqual(len(regions), 1)
                self.assertEqual(int(regions[0].location.start), 0)
                self.assertEqual(int(regions[0].location.end), len(record))
                self.assertEqual(regions[0].qualifiers["contig_edge"], ["False"])
                self.assertEqual(regions[0].qualifiers["product"], unit["classes"])
                self.assertTrue(any(f.type == "protocluster" for f in record.features))
                coding = [f for f in record.features if f.type == "CDS"]
                self.assertTrue(coding)
                self.assertTrue(all(f.qualifiers.get("translation") for f in coding))

    def test_parent_contig_edge_propagates(self):
        self.write(region_record(edge="True"))
        self.region["bgc_checksum"] = checksum(self.source)
        record = self.read(self.units()[1])
        region = next(f for f in record.features if f.type == "region")
        self.assertEqual(region.qualifiers["contig_edge"], ["True"])

    def test_existing_protocluster_survives_and_a_missing_one_is_rebuilt(self):
        first, second = self.units()[1:]
        kept = self.read(first)
        numbers = [f.qualifiers.get("protocluster_number") for f in kept.features
                   if f.type == "protocluster"]
        self.assertEqual(numbers, [["1"]])
        self.assertEqual(first["rebuilt"], ["region", "translation"])
        self.assertEqual(second["rebuilt"], ["protocluster", "region"])
        rebuilt = next(f for f in self.read(second).features if f.type == "protocluster")
        self.assertEqual(int(rebuilt.location.end), 108)

    def test_missing_translation_is_back_filled_from_the_slice(self):
        unit = self.units()[1]
        coding = {f.qualifiers["locus_tag"][0]: f.qualifiers["translation"][0]
                  for f in self.read(unit).features if f.type == "CDS"}
        self.assertEqual(coding["inside"], "MKPGFHWK")
        self.assertEqual(coding["needs_translation"], "MKPGFHWK")
        self.assertEqual(unit["coding_sequences"], 2)

    def test_a_gene_straddling_the_boundary_is_dropped_and_recorded(self):
        unit = self.units()[1]
        tags = [f.qualifiers["locus_tag"][0] for f in self.read(unit).features if f.type == "CDS"]
        self.assertNotIn("straddles", tags)
        self.assertEqual(unit["dropped_cds"], ["straddles"])
        self.assertEqual(self.units()[2]["dropped_cds"], ["straddles"])
        self.assertEqual([one["coding_sequences"] for one in self.units()], [4, 2, 1])

    def test_names_round_trip_through_the_result_mapping(self):
        for unit in self.units():
            self.assertEqual(unit_id_from(staged_name(unit["unit_id"])), unit["unit_id"])
        identifiers = [one["unit_id"] for one in self.units()]
        self.assertEqual(identifiers, ["a" * 64, f"{'a' * 64}-cand001", f"{'a' * 64}-cand002"])
        self.assertEqual(len(set(identifiers)), 3)

    def test_rewriting_the_same_region_is_byte_identical(self):
        first = [checksum(one["path"]) for one in self.units()]
        self.assertEqual([checksum(one["path"]) for one in self.units()], first)
        self.assertEqual([one["checksum"] for one in self.units()], first)

    def test_a_region_without_the_antismash_version_is_refused(self):
        record = region_record()
        del record.annotations["structured_comment"]
        self.write(record)
        self.region["bgc_checksum"] = checksum(self.source)
        with self.assertRaisesRegex(ValueError, "antiSMASH-Data version"):
            self.units()
