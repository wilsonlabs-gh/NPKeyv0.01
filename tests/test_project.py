"""Test one-genome ingestion into a private BGC and assay catalog."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from npkey.antismash import run_antismash
from npkey.io_utils import checksum
from npkey.project_store import isolate_history, project, register_artifact
from npkey.sequence_catalog import compare_and_register


class ProjectTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.db = self.root / "project.sqlite"

    def region_file(self, name, protein="ACDEFGHIKLMNPQ", two_loci=False):
        path = self.root / f"{name}.region001.gbk"
        record = SeqRecord(Seq("ATG" * 30), id=name)
        record.annotations["molecule_type"] = "DNA"
        record.features = [SeqFeature(SimpleLocation(0, 42), type="CDS", qualifiers={"translation": [protein]})]
        if two_loci:
            record.features += [
                SeqFeature(SimpleLocation(0, 42), type="protocluster"),
                SeqFeature(SimpleLocation(42, 90), type="protocluster"),
            ]
        SeqIO.write(record, path, "genbank")
        return path

    def test_compare_and_index_without_self_matches(self):
        original_file = self.region_file("user", two_loci=True)

        def evidence():
            return {"provenance": {"genome": {"checksum": "genome", "genbank_path": str(original_file)}},
                    "regions": [{"region_id": "r1", "locus_id": "locus-1",
                                 "sequence_id": "user", "bgc_path": str(original_file),
                                 "bgc_checksum": checksum(original_file)}]}

        first = compare_and_register(evidence(), self.db, "strain-1", add_to_collection=True)
        first_hits = first["regions"][0]["sequence_comparisons"]
        self.assertEqual(first_hits[0]["private_hits"], [])
        self.assertEqual(first_hits[1]["scope"], "protocluster")
        self.assertEqual(first_hits[2]["status"], "no_translated_protein_words")
        replay = compare_and_register(evidence(), self.db, "strain-1", add_to_collection=True)
        self.assertEqual(replay, first)
        second = compare_and_register(evidence(), self.db, "strain-2")
        nearest = second["regions"][0]["sequence_comparisons"][0]["private_hits"][0]
        self.assertEqual(nearest["isolate_id"], "strain-1")
        self.assertEqual(nearest["similarity"], 1.0)
        self.assertEqual(nearest["genome_sha256"], "genome")
        self.assertEqual(second["provenance"]["sequence_catalog"]["private"]["profiles_searched"], 2)
        self.assertFalse(second["provenance"]["sequence_catalog"]["private"]["add_to_collection"])
        third = compare_and_register(evidence(), self.db, "strain-3")
        hits = third["regions"][0]["sequence_comparisons"][0]["private_hits"]
        self.assertEqual([hit["isolate_id"] for hit in hits], ["strain-1"])
        compare_and_register(evidence(), self.db, "strain-2", add_to_collection=True)
        third = compare_and_register(evidence(), self.db, "strain-3")
        hits = third["regions"][0]["sequence_comparisons"][0]["private_hits"]
        self.assertEqual({hit["isolate_id"] for hit in hits}, {"strain-1", "strain-2"})

    def test_a_locus_is_registered_whether_or_not_its_sequence_is_indexed(self):
        """A finding attaches to a locus, so knowing it existed cannot depend on opting in."""
        path = self.region_file("unindexed")
        evidence = {"provenance": {"genome": {"checksum": "genome-1", "genbank_path": str(path)}},
                    "regions": [{"region_id": "r1", "locus_id": "locus-1", "sequence_id": "contig",
                                 "start": 0, "end": 90, "contig_edge": False,
                                 "bgc_path": str(path), "bgc_checksum": checksum(path)}]}
        compare_and_register(evidence, self.db, "strain-1", add_to_collection=False)
        with project(self.db) as db:
            rows = db.execute("SELECT isolate_id, genome_sha256, locus_id, region_id, location "
                              "FROM loci").fetchall()
            indexed = db.execute("SELECT count(*) FROM sequence_profiles").fetchone()[0]
        self.assertEqual(indexed, 0)
        self.assertEqual([tuple(row)[:4] for row in rows],
                         [("strain-1", "genome-1", "locus-1", "r1")])
        self.assertEqual(json.loads(rows[0]["location"])["end"], 90)

    def test_truncated_locus_and_earlier_genome_stay_retrievable(self):
        full = self.region_file("full", protein="ACDEFGHIKLMNPQRSTVWYACDEFGHIK")
        fragment = self.region_file("fragment", protein="ACDEFGHIKLMNPQ")

        def evidence(path, genome_sha256):
            return {"provenance": {"genome": {"checksum": genome_sha256, "genbank_path": str(path)}},
                    "regions": [{"region_id": "r1", "locus_id": path.stem, "sequence_id": "user",
                                 "bgc_path": str(path), "bgc_checksum": checksum(path)}]}

        compare_and_register(evidence(full, "genome-1"), self.db, "strain-1", add_to_collection=True)
        # Jaccard alone would rank this truncated locus below 0.5 despite a perfect overlap.
        truncated = compare_and_register(evidence(fragment, "genome-2"), self.db, "strain-2")
        hit = truncated["regions"][0]["sequence_comparisons"][0]["private_hits"][0]
        self.assertEqual(hit["isolate_id"], "strain-1")
        self.assertEqual(hit["relation"], "other_isolate")
        self.assertEqual(hit["containment"], 1.0)
        self.assertLess(hit["similarity"], 0.5)
        # A new assembly of the same isolate must still reach its own earlier findings.
        later = compare_and_register(evidence(full, "genome-3"), self.db, "strain-1")
        prior = later["regions"][0]["sequence_comparisons"][0]["private_hits"][0]
        self.assertEqual(prior["relation"], "prior_genome_same_isolate")
        self.assertEqual(prior["genome_sha256"], "genome-1")
        self.assertEqual(prior["similarity"], 1.0)

    def test_stable_isolate_ids_link_observations_and_preserve_versions(self):
        spectrum = self.root / "spectrum.mgf"
        spectrum.write_text("example spectrum")
        assay = self.root / "assay.tsv"
        assay.write_text("example assay")
        rna_counts = self.root / "rna_counts.tsv"
        rna_counts.write_text("gene\tcount\nabc\t42\n")
        metadata = {"condition": "example", "status": "not_detected"}
        register_artifact(self.db, "sample-a", "extract-a", "spectra", spectrum, metadata=metadata)
        register_artifact(self.db, "sample-a", "extract-a", "assay", assay)
        register_artifact(self.db, "sample-a", "extract-a", "transcriptomics", rna_counts,
                          metadata={"assembly": "first"})
        register_artifact(self.db, "sample-a", "extract-a", "spectra", spectrum, metadata=metadata)
        with self.assertRaisesRegex(ValueError, "different metadata"):
            register_artifact(self.db, "sample-a", "extract-a", "spectra", spectrum)
        for digest in ("first", "second"):
            evidence = {"provenance": {"genome": {"checksum": digest, "genbank_path": "assembly.gbk"}},
                        "regions": []}
            compare_and_register(evidence, self.db, "sample-a")
        history = isolate_history(self.db, "sample-a")
        self.assertEqual({row["sha256"] for row in history["genomes"]}, {"first", "second"})
        self.assertEqual([row["kind"] for row in history["observations"]], ["assay", "spectra", "transcriptomics"])
        self.assertEqual(history["observations"][1]["metadata"], metadata)
        self.assertEqual(history["observations"][2]["metadata"], {"assembly": "first"})

    def test_a_private_genome_never_reaches_the_public_service(self):
        """Enforced at the upload, not two layers above it, and recorded either way."""
        genome = {"checksum": "genome", "genbank_path": str(self.region_file("private"))}
        with patch("npkey.antismash.requests.post") as post, patch("npkey.antismash.get") as fetch:
            with self.assertRaisesRegex(ValueError, "forbids sending the genome"):
                run_antismash(genome, self.root, private_genome=True)
            post.assert_not_called()
            fetch.assert_not_called()

    def test_a_local_run_records_that_the_genome_stayed_here(self):
        path = self.region_file("local")
        with patch("npkey.antismash.parse_results",
                   return_value={"provenance": {}, "regions": []}) as parse:
            evidence = run_antismash({"checksum": "genome", "genbank_path": str(path)},
                                     self.root, saved_results=self.root, private_genome=True)
        parse.assert_called_once()
        self.assertTrue(evidence["provenance"]["private_genome"])
        self.assertFalse(evidence["provenance"]["genome_left_this_machine"])
