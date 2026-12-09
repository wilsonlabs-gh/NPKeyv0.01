"""Tasks 10-14: the two primary measures, RiPP masses, BiG-SCAPE, ARTS, the collection view.

The BiG-SCAPE and ARTS fixtures here are built to the schemas those tools actually write,
read off their source. They are the record of that schema: if either tool changes shape, a
test here is what should fail, rather than a run quietly producing nothing.
"""

from contextlib import closing
import csv
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest

from npkey.arts_results import annotate_regions, read_arts
from npkey.bigscape_results import families_by_genbank, read_bigscape
from npkey.collection import collection_report
from npkey.diversity import accumulation_curve, chao2, summarise
from npkey.measures import axes, band, read_primary_axes
from npkey.readout import REASONS, reasons, sentence, write_shortlist
from npkey.review import _differences
from npkey.ripp_peptides import region_peptides
from npkey.summary_csv import _arts_columns


def region(region_id="r1", *, distance=0.2, within=True, decision="within_cutoff",
           similarity=None, contig="contig", start=0, end=100, peptides=(), family=1):
    hits = [] if similarity is None else [
        {"rank": 1, "accession": "BGC0000001", "description": "known thing",
         "similarity": similarity, "core_gene_hits": 3, "pairings": []}]
    return {"region_id": region_id, "sequence_id": contig, "start": start, "end": end,
            "gcf_id": family, "gcf_status": "assigned", "bgc_path": f"{contig}.region001.gbk",
            "bgc_sequence_sha256": f"sha-{region_id}", "classes": ["NRPS"],
            "contig_edge": False,
            "annotations": {"knownclusterblast": {"status": "available", "hits": hits},
                            "ripp": {"peptides": list(peptides)}, "chemistry": []},
            "gcf_nearest": {"unit_id": region_id, "scope": "region", "nearest_gcf_id": family,
                            "distance": distance, "domain_features": 30,
                            "within_cutoff": within, "decision": decision}}


class PrimaryMeasureTests(unittest.TestCase):
    """Task 10. Both measures travel together, and disagreement is reported, not averaged."""

    def test_a_distance_is_banded_against_the_cutoff_in_use(self):
        self.assertEqual(band(0.2, 0.4), "core")
        self.assertEqual(band(0.4, 0.4), "core")  # The cutoff itself is inside the band.
        self.assertEqual(band(0.6, 0.4), "putative")
        self.assertEqual(band(0.8, 0.4), "putative")
        self.assertEqual(band(0.9, 0.4), "orphan")
        self.assertIsNone(band(None, 0.4))
        self.assertIsNone(band(0.2, None))  # An uncalibrated reference bands nothing.

    def test_both_measures_close_or_distant_agree(self):
        self.assertEqual(axes(region(distance=0.2, within=True, similarity=80),
                              0.4)["agreement"], "both_close")
        self.assertEqual(axes(region(distance=0.9, within=False, decision="outside_cutoff",
                                     similarity=5), 0.4)["agreement"], "both_distant")

    def test_no_characterised_relative_is_the_normal_case_not_a_disagreement(self):
        """Most families have none, so this must not be the flagged condition."""
        evidence = {"regions": [region(distance=0.2, within=True, similarity=None)],
                    "issues": []}
        counts = read_primary_axes(evidence, 0.4)
        self.assertEqual(counts, {"domain_vector_only": 1})
        self.assertEqual(evidence["issues"], [])

    def test_a_close_homolog_outside_the_distance_cutoff_is_reported(self):
        """The one direction that matters: a real relative the domain vector missed."""
        evidence = {"regions": [region("far", distance=0.9, within=False,
                                       decision="outside_cutoff", similarity=95)],
                    "issues": []}
        counts = read_primary_axes(evidence, 0.4)
        self.assertEqual(counts, {"characterised_relative_only": 1})
        issue = next(row for row in evidence["issues"]
                     if row["issue"] == "characterised_relative_outside_distance_cutoff")
        self.assertEqual(issue["region_ids"], ["far"])
        self.assertEqual(issue["knownclusterblast_similarity_at_or_above"], 50)
        # The reading is not stored on the region: it is a verdict against a cutoff that
        # calibration has yet to replace, and it is recomputed wherever it is needed.
        self.assertNotIn("primary_axes", evidence["regions"][0])
        reading = axes(evidence["regions"][0], 0.4)
        self.assertEqual(reading["gcf_distance_band"], "orphan")
        self.assertEqual(reading["knownclusterblast_similarity"], 95)

    def test_a_weak_homolog_outside_the_cutoff_is_not_the_reported_condition(self):
        """The boundary of the one flagged direction: a poor hit is not a missed relative."""
        weak = region("weak", distance=0.9, within=False, decision="outside_cutoff",
                      similarity=20)
        self.assertEqual(axes(weak, 0.4)["agreement"], "both_distant")
        evidence = {"regions": [weak], "issues": []}
        read_primary_axes(evidence, 0.4)
        self.assertEqual(evidence["issues"], [])

    def test_the_similarity_threshold_is_a_setting_the_operator_controls(self):
        """It is a reporting choice with no calibration behind it, so it has to be movable."""
        weak = region("weak", distance=0.9, within=False, decision="outside_cutoff",
                      similarity=20)
        self.assertEqual(axes(weak, 0.4, close=10)["agreement"],
                         "characterised_relative_only")
        evidence = {"regions": [weak], "issues": []}
        read_primary_axes(evidence, 0.4, close=10)
        issue = next(row for row in evidence["issues"]
                     if row["issue"] == "characterised_relative_outside_distance_cutoff")
        self.assertEqual(issue["knownclusterblast_similarity_at_or_above"], 10)

    def test_an_unusable_distance_leaves_the_other_measure_readable(self):
        reading = axes(region(distance=0.7, within=False,
                              decision="no_usable_nearest_family", similarity=70), 0.4)
        self.assertIsNone(reading["gcf_distance"])
        self.assertIsNone(reading["gcf_distance_band"])
        self.assertEqual(reading["agreement"], "no_usable_distance")
        self.assertEqual(reading["knownclusterblast_similarity"], 70)

    def test_the_issue_clears_on_a_rerun_rather_than_doubling(self):
        evidence = {"regions": [region("far", distance=0.9, within=False,
                                       decision="outside_cutoff", similarity=95)],
                    "issues": []}
        read_primary_axes(evidence, 0.4)
        first = list(evidence["issues"])
        read_primary_axes(evidence, 0.4)
        self.assertEqual(evidence["issues"], first)


class RippMassTests(unittest.TestCase):
    """Task 11. The masses antiSMASH already computed, kept as a set."""

    def record(self, motifs, module="antismash.modules.lanthipeptides"):
        return {"modules": {module: {"motifs": motifs}}}

    def test_every_candidate_mass_is_kept_not_just_the_first(self):
        motif = {"core": "SCTTCGC", "leader": "MKEL", "peptide_class": "lanthipeptide",
                 "peptide_subclass": "Class I", "molecular_weight": 2000.5,
                 "alternative_weights": [2018.5, 2036.5], "monoisotopic_mass": 1999.1,
                 "score": 20.0, "tool": "lanthipeptides"}
        peptides = region_peptides(self.record({"gene_1": [motif]}), ["gene_1"])
        self.assertEqual(len(peptides), 1)
        found = peptides[0]
        self.assertEqual(found["average_masses"], [2000.5, 2018.5, 2036.5])
        self.assertEqual(found["monoisotopic_mass"], 1999.1)
        self.assertEqual(found["core"], "SCTTCGC")
        self.assertEqual(found["peptide_class"], "lanthipeptide")
        self.assertEqual(found["position"], 0)

    def test_a_monoisotopic_mass_is_never_pooled_with_average_masses(self):
        """Different quantities off different instruments; one list would be unsearchable."""
        motif = {"core": "AAA", "molecular_weight": 500.0, "monoisotopic_mass": 499.2}
        found = region_peptides(self.record({"gene_1": [motif]}), ["gene_1"])[0]
        self.assertNotIn(499.2, found["average_masses"])
        self.assertEqual(found["average_masses"], [500.0])

    def test_a_precursor_outside_this_region_is_not_this_region_s_chemistry(self):
        """`motifs` spans the whole record, which can hold several regions."""
        motifs = {"gene_1": [{"core": "AAA", "molecular_weight": 500.0}],
                  "gene_from_another_region": [{"core": "BBB", "molecular_weight": 900.0}]}
        peptides = region_peptides(self.record(motifs), ["gene_1"])
        self.assertEqual([one["gene"] for one in peptides], ["gene_1"])

    def test_all_four_ripp_modules_are_read_by_the_one_extractor(self):
        modules = {}
        for name in ("lanthipeptides", "thiopeptides", "lassopeptides", "sactipeptides"):
            modules[f"antismash.modules.{name}"] = {
                "motifs": {"gene_1": [{"core": name[:3].upper(), "molecular_weight": 100.0}]}}
        peptides = region_peptides({"modules": modules}, ["gene_1"])
        self.assertEqual(len(peptides), 4)

    def test_a_missing_or_unusable_mass_is_absent_rather_than_zero(self):
        motif = {"core": "AAA", "molecular_weight": None, "alternative_weights": [0, -5, "x"],
                 "monoisotopic_mass": 0}
        found = region_peptides(self.record({"gene_1": [motif]}), ["gene_1"])[0]
        self.assertEqual(found["average_masses"], [])
        self.assertIsNone(found["monoisotopic_mass"])

    def test_a_changed_ripp_core_is_a_difference_not_a_silent_match(self):
        """For a RiPP the core largely is the structure; two products must not read alike."""
        ours = [{"kind": "ripp_core", "gene": "gene_1", "position": 0, "label": "lanthipeptide",
                 "value": "SCTTCGC", "source": "lanthipeptides", "evidence": "model_call"}]
        theirs = [dict(ours[0], value="SCTTCGA")]
        self.assertEqual(_differences(ours, theirs),
                         ["ripp core 1: lanthipeptide=SCTTCGC vs lanthipeptide=SCTTCGA"])
        self.assertEqual(_differences(ours, ours), [])

    def test_an_unknown_core_on_one_side_is_missing_information_not_a_difference(self):
        ours = [{"kind": "ripp_core", "gene": "gene_1", "position": 0, "label": "lanthipeptide",
                 "value": "SCTTCGC", "source": "lanthipeptides", "evidence": "model_call"}]
        theirs = [dict(ours[0], value=None)]
        self.assertEqual(_differences(ours, theirs), [])


class BigscapeTests(unittest.TestCase):
    """Task 12. Built to the schema BiG-SCAPE 2.0's own writers produce."""

    SCHEMA = """
        CREATE TABLE run (id INTEGER PRIMARY KEY AUTOINCREMENT, label TEXT, start_time TEXT,
            end_time TEXT, duration TEXT, mode TEXT, input_dir TEXT, output_dir TEXT,
            reference_dir TEXT, query_path TEXT, mibig_version TEXT, record_type TEXT,
            classify TEXT, weights TEXT, alignment_mode TEXT, extend_strategy TEXT,
            include_singletons TEXT, cutoffs TEXT, min_bgc_length INTEGER,
            include_categories TEXT, exclude_categories TEXT, include_classes TEXT,
            exclude_classes TEXT, config_hash TEXT);
        CREATE TABLE gbk (id INTEGER PRIMARY KEY AUTOINCREMENT, path TEXT, hash TEXT,
            nt_seq TEXT, organism TEXT, taxonomy TEXT, description TEXT);
        CREATE TABLE bgc_record (id INTEGER PRIMARY KEY AUTOINCREMENT, gbk_id INTEGER,
            parent_id INTEGER, record_number INTEGER, contig_edge BOOLEAN, record_type TEXT,
            nt_start INTEGER, nt_stop INTEGER, product TEXT, category TEXT, merged BOOLEAN);
        CREATE TABLE bgc_record_family (record_id INTEGER NOT NULL, family_id INTEGER NOT NULL);
        CREATE TABLE family (id INTEGER PRIMARY KEY AUTOINCREMENT, center_id INTEGER NOT NULL,
            newick TEXT, cutoff REAL NOT NULL, bin_label TEXT NOT NULL, run_id INTEGER NOT NULL);
        CREATE TABLE distance (record_a_id INTEGER NOT NULL, record_b_id INTEGER NOT NULL,
            distance REAL NOT NULL, jaccard REAL NOT NULL, adjacency REAL NOT NULL,
            dss REAL NOT NULL, edge_param_id INTEGER NOT NULL, lcs_a_start INTEGER,
            lcs_a_stop INTEGER, lcs_b_start INTEGER, lcs_b_stop INTEGER, ext_a_start INTEGER,
            ext_a_stop INTEGER, ext_b_start INTEGER, ext_b_stop INTEGER, reverse BOOLEAN,
            lcs_domain_a_start INTEGER, lcs_domain_a_stop INTEGER, lcs_domain_b_start INTEGER,
            lcs_domain_b_stop INTEGER);
        CREATE TABLE edge_params (id INTEGER PRIMARY KEY AUTOINCREMENT, weights TEXT NOT NULL,
            alignment_mode TEXT NOT NULL, extend_strategy TEXT NOT NULL);
        CREATE TABLE connected_component (id INTEGER NOT NULL, record_id INTEGER NOT NULL,
            cutoff REAL NOT NULL, bin_label TEXT NOT NULL, run_id INTEGER NOT NULL);
    """

    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "bigscape_out"
        self.root.mkdir()
        self.database = self.root / f"{self.root.name}.db"

    def build(self, *, cutoffs=((0.3, "NRPS"),), runs=1):
        with closing(sqlite3.connect(self.database)) as db, db:
            db.executescript(self.SCHEMA)
            db.execute("INSERT INTO edge_params (id, weights, alignment_mode, extend_strategy) "
                       "VALUES (1, 'mix', 'GLOCAL', 'LEGACY')")
            for number in range(1, runs + 1):
                db.execute("INSERT INTO run (id, label, mode, record_type, classify, weights, "
                           "cutoffs, alignment_mode, extend_strategy, include_singletons) "
                           "VALUES (?,?,?,?,?,?,?,?,?,?)",
                           (number, f"2026-01-23_10-00-0{number}", "cluster", "Region",
                            "Category Groups", "Mix", "0.3", "Glocal", "Legacy", "No"))
            for index, name in enumerate(("alpha.region001.gbk", "beta.region001.gbk",
                                          "gamma.region002.gbk"), start=1):
                db.execute("INSERT INTO gbk (id, path, hash) VALUES (?,?,?)",
                           (index, f"/abs/input/{name}", f"hash{index}"))
                db.execute("INSERT INTO bgc_record (id, gbk_id, parent_id, record_number, "
                           "contig_edge, record_type, product) VALUES (?,?,0,1,0,'region','NRPS')",
                           (index, index))
            for cutoff, bin_label in cutoffs:
                family = db.execute(
                    "INSERT INTO family (center_id, cutoff, bin_label, run_id) VALUES (1,?,?,?)",
                    (cutoff, bin_label, runs)).lastrowid
                # alpha and beta share a family; gamma sits in its own.
                lone = db.execute(
                    "INSERT INTO family (center_id, cutoff, bin_label, run_id) VALUES (3,?,?,?)",
                    (cutoff, bin_label, runs)).lastrowid
                db.executemany("INSERT INTO bgc_record_family VALUES (?,?)",
                               [(1, family), (2, family), (3, lone)])
            db.execute("INSERT INTO distance (record_a_id, record_b_id, distance, jaccard, "
                       "adjacency, dss, edge_param_id) VALUES (1,2,0.123456,0.9,0.8,0.95,1)")
            db.execute("INSERT INTO distance (record_a_id, record_b_id, distance, jaccard, "
                       "adjacency, dss, edge_param_id) VALUES (1,3,0.95,0.1,0.0,0.05,1)")

    def test_families_are_keyed_on_the_region_genbank_filename(self):
        """The filename is the only join this pipeline and BiG-SCAPE share."""
        self.build()
        result = read_bigscape(self.root)
        self.assertEqual(families_by_genbank(result),
                         {"alpha.region001.gbk": "FAM_00001", "beta.region001.gbk": "FAM_00001",
                          "gamma.region002.gbk": "FAM_00002"})
        self.assertEqual(result["cutoff"], 0.3)
        self.assertEqual(result["bin_label"], "NRPS")

    def test_the_distance_keeps_its_own_namespace_and_scale(self):
        self.build()
        metric = read_bigscape(self.root)["metric"]
        self.assertEqual(metric["namespace"], "bigscape")
        self.assertEqual(metric["range"], [0, 1])
        self.assertEqual(metric["direction"], "lower_is_closer")
        self.assertNotEqual(metric["column"], "gcf_distance_lower_is_closer")
    def test_an_ambiguous_cutoff_or_bin_is_an_error_naming_the_options(self):
        """A family id means nothing without both, so it is never guessed."""
        self.build(cutoffs=((0.3, "NRPS"), (0.5, "NRPS")))
        with self.assertRaises(ValueError) as caught:
            read_bigscape(self.root)
        self.assertIn("cutoff 0.3", str(caught.exception))
        self.assertIn("cutoff 0.5", str(caught.exception))
        self.assertEqual(read_bigscape(self.root, cutoff=0.5)["cutoff"], 0.5)

    def test_the_newest_run_is_used_when_a_database_holds_several(self):
        self.build(runs=3)
        self.assertEqual(read_bigscape(self.root)["run"]["id"], 3)
        self.assertEqual(read_bigscape(self.root, run_id=3)["run"]["label"],
                         "2026-01-23_10-00-03")

    def test_something_that_is_not_a_bigscape_2_database_fails_clearly(self):
        with closing(sqlite3.connect(self.database)) as db, db:
            db.execute("CREATE TABLE hmm (id INTEGER)")  # The shape of an abandoned dev build.
        with self.assertRaises(ValueError) as caught:
            read_bigscape(self.root)
        message = str(caught.exception)
        self.assertIn("missing BiG-SCAPE 2.0 table(s)", message)
        self.assertIn("bgc_record", message)   # Names what is absent,
        self.assertIn("It has: hmm", message)  # and what was found instead.


class ArtsTests(unittest.TestCase):
    """Task 14. Built to the tables ARTS's own writers produce."""

    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name) / "arts"
        (self.root / "tables").mkdir(parents=True)

    def build(self, *, phylogeny="Yes", contig="contig", start=100, end=900):
        (self.root / "assembly.clust.tsv").write_text(
            "#cluster_number\tproduct\tscaffold/record_number\tstart\tend\n"
            f"1_1\tNRPS\t{contig}\t{start}\t{end}\n"
            "1_2\tterpene\tother_contig\t5000\t7000\n", encoding="utf-8")
        (self.root / "tables/coretable.tsv").write_text(
            "#Core_gene\tDescription\tFunction\tDuplication\tBGC_Proximity\tPhylogeny\t"
            "Known_target\t[Hits_listed]\n"
            f"TIGR00001\tgyrB: DNA gyrase\tUnclassified\tYes\tYes\t{phylogeny}\tNo\t[a; b]\n"
            "TIGR00002\tfabB: synthase\tOther\tNo\tNo\tN/A\tNo\t[c]\n", encoding="utf-8")
        (self.root / "tables/duptable.tsv").write_text(
            "#Core_gene\tCount\tRef_median\tRef_stdev\tRef_RSD\tRef_ubiquity\t[Hits_listed]\t"
            "Description\n"
            "TIGR00001\t3.0\t1.0\t0.2\t0.2\t0.99\t[a; b]\tgyrB: DNA gyrase\n", encoding="utf-8")
        (self.root / "tables/bgctable.json").write_text(json.dumps({
            "cluster-1_1": {"row": ["cluster-1_1", "NRPS", "contig", "100 - 900"],
                            "hits": [[41, "TIGR00001", 200, 400, "Core", "gyrB homolog", "fn"],
                                     [42, "TIGR00002", 500, 600, "Core", "fabB homolog", "fn"]]},
            "cluster-1_2": {"row": ["cluster-1_2", "terpene", "other_contig", "5000 - 7000"],
                            "hits": []},
            "data": [["cluster-1_1", "NRPS", "contig", "100 - 900", "2", "0", "[]"]],
        }), encoding="utf-8")

    def test_the_four_criteria_are_read_and_counted(self):
        self.build()
        result = read_arts(self.root)
        gene = result["core_genes"]["TIGR00001"]
        self.assertEqual(gene["criteria"], {"duplication": True, "bgc_proximity": True,
                                            "phylogeny": True, "known_resistance_model": False})
        self.assertEqual(gene["criteria_met"], 3)
        self.assertEqual(gene["copies"], 3.0)
        self.assertEqual(gene["reference_median_copies"], 1.0)

    def test_a_step_that_did_not_run_is_not_a_negative_result(self):
        """ARTS writes N/A when a criterion was skipped; that is not the same as No."""
        self.build(phylogeny="N/A")
        genes = read_arts(self.root)["core_genes"]
        self.assertIsNone(genes["TIGR00001"]["criteria"]["phylogeny"])
        self.assertIs(genes["TIGR00001"]["criteria"]["known_resistance_model"], False)
        self.assertEqual(genes["TIGR00001"]["criteria_met"], 2)  # N/A never counts as met.

    def test_clusters_carry_separate_coordinate_columns_not_a_joined_string(self):
        self.build()
        cluster = next(one for one in read_arts(self.root)["clusters"]
                       if one["cluster"] == "cluster-1_1")
        self.assertEqual((cluster["contig"], cluster["start"], cluster["end"]),
                         ("contig", 100, 900))
        self.assertEqual([gene["model"] for gene in cluster["genes"]],
                         ["TIGR00001", "TIGR00002"])
        self.assertEqual(cluster["criteria_met_max"], 3)

    def test_a_cluster_joins_a_region_by_interval_overlap(self):
        self.build(start=500, end=1500)
        evidence = {"regions": [region("overlapping", start=0, end=1000),
                                region("elsewhere", start=2000, end=3000)]}
        summary = annotate_regions(evidence, self.root)
        hit, miss = evidence["regions"]
        self.assertEqual(hit["annotations"]["arts"]["criteria_met_max"], 3)
        self.assertNotIn("arts", miss["annotations"])
        self.assertEqual(summary["regions_with_a_hypothesis"], 1)

    def test_a_cluster_on_a_contig_we_do_not_know_is_reported_not_dropped(self):
        """A naming difference between the two tools must be visible, not silent."""
        self.build()
        evidence = {"regions": [region("ours", contig="contig", start=0, end=1000)]}
        summary = annotate_regions(evidence, self.root)
        self.assertEqual(summary["clusters_matching_no_region"], ["cluster-1_2"])

    def test_the_measurement_layer_is_untouched_by_an_arts_annotation(self):
        """Additive only: the distance and its decision must read exactly as before."""
        self.build()
        evidence = {"regions": [region("ours", start=0, end=1000)]}
        before = dict(evidence["regions"][0]["gcf_nearest"])
        annotate_regions(evidence, self.root)
        self.assertEqual(evidence["regions"][0]["gcf_nearest"], before)
        self.assertEqual(axes(evidence["regions"][0], 0.4)["gcf_distance_band"], "core")

    def test_a_missing_table_names_the_file_rather_than_failing_obscurely(self):
        self.build()
        (self.root / "tables/coretable.tsv").unlink()
        with self.assertRaises(ValueError) as caught:
            read_arts(self.root)
        self.assertIn("coretable.tsv", str(caught.exception))


def with_arts(one, met, *, model="TIGR00001", description="gyrB: DNA gyrase"):
    criteria = {"duplication": met > 0, "bgc_proximity": met > 1, "phylogeny": met > 2,
                "known_resistance_model": met > 3}
    one["annotations"]["arts"] = {"criteria_met_max": met, "clusters": [{"genes": [
        {"model": model, "description": description, "criteria_met": met,
         "criteria": criteria}]}]}
    return one


def with_ripp(one, *, masses=(2000.5, 2018.5), core="SCTTCGC"):
    one["annotations"]["ripp"]["peptides"] = [{
        "gene": "ctg_14", "position": 3, "tool": "lanthipeptides",
        "peptide_class": "lanthipeptide", "peptide_subclass": "Class I", "core": core,
        "leader": "MKEL", "tail": None, "score": 21.0, "monoisotopic_mass": 1999.1,
        "average_masses": list(masses)}]
    return one


class ReadoutTests(unittest.TestCase):
    """The bottom line per locus, and the filter that stops it being buried."""

    def test_the_ordinary_locus_says_nothing_and_is_not_shortlisted(self):
        """Most loci are this. If they reached the shortlist it would not be one."""
        plain = region("a", distance=0.78, within=False, decision="outside_cutoff")
        self.assertEqual(reasons(plain, 0.4), [])

    def test_a_relative_the_distance_missed_is_shortlisted_as_that_not_as_novelty(self):
        missed = region("b", distance=0.9, within=False, decision="outside_cutoff",
                        similarity=87)
        self.assertEqual(reasons(missed, 0.4),
                         ["characterised_relative_missed_by_the_distance"])
        self.assertIn("87% to BGC0000001", sentence(missed, 0.4))

    def test_a_dereplication_call_is_listed_too_and_names_itself_as_one(self):
        """Pointing away from a locus is as useful as pointing at one."""
        known = region("c", distance=0.1, within=True, similarity=95)
        self.assertEqual(reasons(known, 0.4), ["likely_already_known"])
        self.assertIn("not worth chasing", REASONS["likely_already_known"])

    def test_a_ripp_counts_only_when_it_actually_produced_a_mass(self):
        """A core peptide with no mass cannot be searched, so it is not a lead."""
        self.assertEqual(reasons(with_ripp(region("d")), 0.4), ["candidate_mass_to_search"])
        self.assertEqual(reasons(with_ripp(region("e"), masses=()), 0.4), [])

    def test_one_arts_criterion_is_too_weak_to_list_and_two_is_the_default(self):
        """A core gene found inside a cluster is inside a cluster by construction."""
        self.assertEqual(reasons(with_arts(region("f"), 1), 0.4), [])
        self.assertEqual(reasons(with_arts(region("g"), 2), 0.4), ["target_hypothesis"])
        self.assertEqual(reasons(with_arts(region("h"), 2), 0.4, min_arts_criteria=3), [])

    def test_the_sentence_always_states_whether_the_locus_is_truncated(self):
        """A distance quoted without that caveat is the most misleading number here."""
        whole = region("i", distance=0.9, within=False, decision="outside_cutoff")
        self.assertIn("complete", sentence(whole, 0.4))
        cut = dict(whole, contig_edge=True)
        self.assertIn("runs off a contig edge", sentence(cut, 0.4))
        unknown = dict(whole, contig_edge=None)
        self.assertIn("completeness unknown", sentence(unknown, 0.4))

    def test_an_absent_arts_run_reads_as_absent_not_as_a_negative_result(self):
        self.assertIsNone(_arts_columns(region("j"))["arts_criteria_met"])
        self.assertEqual(_arts_columns(region("k"))["arts_criteria"], "")
        self.assertEqual(_arts_columns(with_arts(region("l"), 3))["arts_criteria"],
                         "bgc_proximity;duplication;phylogeny")

    def test_the_shortlist_holds_only_loci_something_is_true_of(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        evidence = {"regions": [
            region("quiet", distance=0.78, within=False, decision="outside_cutoff"),
            with_arts(region("target", distance=0.8, within=False,
                             decision="outside_cutoff"), 3),
            with_ripp(region("mass", distance=0.8, within=False, decision="outside_cutoff"))]}
        path = Path(temporary.name) / "shortlist.csv"
        self.assertEqual(write_shortlist(evidence, path, 0.4), 2)
        with path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual([row["region_id"] for row in rows], ["mass", "target"])
        self.assertNotIn("quiet", [row["region_id"] for row in rows])
        # Grouped by reason, never ordered by a measure: an ordering would be a ranking.
        self.assertEqual([row["reasons"] for row in rows],
                         ["candidate_mass_to_search", "target_hypothesis"])

    def test_every_named_reason_is_explained_in_words(self):
        for one in ("characterised_relative_missed_by_the_distance", "likely_already_known",
                    "candidate_mass_to_search", "target_hypothesis"):
            self.assertIn(one, REASONS)
            self.assertGreater(len(REASONS[one]), 40)


class DiversityTests(unittest.TestCase):
    """Task 13. Incidence estimators over families across isolates."""

    def test_chao2_is_the_incidence_estimator_and_adds_nothing_without_singletons(self):
        from collections import Counter
        self.assertEqual(chao2(Counter({2: 3}), 4), 3)  # No family in exactly one isolate.
        # Three singletons, one doubleton, four isolates: 4 + (3/4)(9/2).
        self.assertEqual(chao2(Counter({1: 3, 2: 1}), 4), round(4 + 0.75 * 4.5, 3))
        # With nothing seen twice the bias-corrected form is used instead of dividing by zero.
        self.assertEqual(chao2(Counter({1: 3}), 4), round(3 + 0.75 * 3.0, 3))

    def test_the_accumulation_curve_ends_at_every_family_observed(self):
        groups = {"A": {"i1", "i2"}, "B": {"i2"}, "C": {"i3"}}
        curve = accumulation_curve(groups, ["i1", "i2", "i3"], permutations=20)
        self.assertEqual(len(curve), 3)
        self.assertEqual(curve[-1]["mean_families"], 3)
        self.assertLessEqual(curve[0]["mean_families"], curve[1]["mean_families"])

    def test_the_singleton_and_widespread_split_uses_the_stated_threshold(self):
        groups = {"A": {"i1"}, "B": {"i1", "i2"}, "C": {"i1", "i2", "i3"}}
        found = summarise(groups, ["i1", "i2", "i3"], widespread_min=3, permutations=5)
        self.assertEqual(found["observed"], 3)
        self.assertEqual(found["singleton"], 1)
        self.assertEqual(found["widespread"], 1)
        self.assertEqual(found["isolates_per_family"], {1: 1, 2: 1, 3: 1})


class CollectionTests(unittest.TestCase):
    """Task 13 end to end, over a ledger written the way `save_results` writes one."""

    def setUp(self):
        temporary = TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.ledger = self.root / "ledger.sqlite"

    def build(self, runs):
        with closing(sqlite3.connect(self.ledger)) as db, db:
            db.executescript("""
                CREATE TABLE runs (run_id TEXT PRIMARY KEY, provenance TEXT, issues TEXT);
                CREATE TABLE run_isolates (run_id TEXT PRIMARY KEY, isolate_id TEXT NOT NULL);
                CREATE TABLE regions (run_id TEXT, region_id TEXT, sequence_id TEXT,
                    start INTEGER, end INTEGER, gcf_id INTEGER, status TEXT, decision TEXT,
                    nearest_gcf_id INTEGER, distance REAL, domain_features INTEGER,
                    details TEXT, PRIMARY KEY(run_id, region_id));
            """)
            for run_id, isolate, regions in runs:
                db.execute("INSERT INTO runs VALUES (?,?,?)",
                           (run_id, json.dumps({"gcf": {"cutoff": 0.4}}), "[]"))
                db.execute("INSERT INTO run_isolates VALUES (?,?)", (run_id, isolate))
                for one in regions:
                    db.execute("INSERT INTO regions VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                               (run_id, one["region_id"], one["sequence_id"], one["start"],
                                one["end"], one["gcf_id"], one["gcf_status"],
                                one["gcf_nearest"]["decision"], one["gcf_id"],
                                one["gcf_nearest"]["distance"], 30, json.dumps(one)))

    def test_a_family_in_two_isolates_is_not_a_singleton(self):
        self.build([("run1", "isolate-a", [region("r1", family=7, similarity=80)]),
                    ("run2", "isolate-b", [region("r2", family=7),
                                           region("r3", family=9, distance=0.9, within=False,
                                                  decision="outside_cutoff")])])
        report = collection_report(self.ledger, widespread_min_isolates=2)
        self.assertEqual(report["isolates"], 2)
        self.assertEqual(report["loci"], 3)
        families = report["reference_families"]
        self.assertEqual(families["observed"], 2)
        self.assertEqual(families["singleton"], 1)
        self.assertEqual(families["widespread"], 1)
        self.assertEqual(report["distance_bands"], {"core": 2, "orphan": 1})

    def test_an_identical_locus_in_two_isolates_is_flagged_and_never_merged(self):
        """Near-identical isolates are not interchangeable, so redundancy is reported."""
        shared = region("r1", family=7)
        other = dict(region("r2", family=7), bgc_sequence_sha256=shared["bgc_sequence_sha256"])
        self.build([("run1", "isolate-a", [shared]), ("run2", "isolate-b", [other])])
        report = collection_report(self.ledger)
        self.assertEqual(report["repeated_loci"]["identical_loci_shared_by_several_isolates"], 1)
        self.assertEqual(report["repeated_loci"]["isolate_groups"],
                         [["isolate-a", "isolate-b"]])
        self.assertEqual(report["loci"], 2)  # Flagged, still counted separately.

    def test_the_same_locus_rerun_is_not_counted_twice(self):
        same = region("r1", family=7)
        self.build([("run1", "isolate-a", [same]), ("run2", "isolate-a", [same])])
        self.assertEqual(collection_report(self.ledger)["loci"], 1)

    def test_loci_the_curve_cannot_see_are_reported_beside_it(self):
        """Most loci have no family at all, so the count must sit next to the number."""
        neighbour = region("r3", family=5)
        neighbour.update(gcf_id=None, gcf_status="unassigned")  # Nearest readable, never assigned.
        self.build([("run1", "isolate-a",
                     [region("r1", family=None), region("r2", family=7), neighbour])])
        families = collection_report(self.ledger)["reference_families"]
        self.assertEqual(families["loci_with_no_family"], 1)
        # An unassigned locus still counts towards its nearest family, and is counted apart.
        self.assertEqual(families["loci_counted_by_nearest_family"], 1)
        self.assertEqual(families["observed"], 2)

    def test_a_collection_with_no_bigscape_run_says_so_rather_than_inventing_families(self):
        self.build([("run1", "isolate-a", [region("r1", family=7)])])
        self.assertIsNone(collection_report(self.ledger)["collection_families"])


if __name__ == "__main__":
    unittest.main()
