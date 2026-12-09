"""What the whole collection looks like, read back out of the ledger.

    python -m npkey.collection ledger.sqlite --out collection_report.json

Every run writes one genome's loci. This reads all of them back and answers the questions
that only exist at collection scale: how much of what is here recurs, whether further
isolation is still turning up anything new, and how much of the apparent novelty is really
assembly quality.

Two limits are built into what this can say, and both are reported with the numbers rather
than left for the reader to remember.

**It counts reference families, not collection families.** Grouping this collection's own
loci into families needs a within-collection clustering, which is BiG-SCAPE's job and is
not built yet. Until it is, the only families that can be counted are reference ones -- a
minority of loci, because most cluster families have no characterised relative at all. The
count of loci the curve cannot see is reported beside it so the curve is never mistaken for
the whole picture.

A locus counts towards its assigned family, else its nearest where that distance is readable,
counted again apart. Counting assignments alone tied the report to an unmeasured cutoff.

**A family count is genetic diversity, not chemical space.** One published genus yields 305
families against 31 chemically characterised compound families. Calling this chemical space
coverage would overstate what sequence supports, and nothing here measures *gaps*: every
method available measures what is present.
"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from .bigscape_results import families_by_genbank, read_bigscape
from .diversity import PERMUTATIONS, summarise
from .io_utils import ratio, rows, write_json
from .measures import axes, rests_on_a_distance
from .ripp_peptides import candidate_masses

# A reporting setting the operator can change, not a calibrated biology number.
WIDESPREAD_MIN_ISOLATES = 3

NOTES = [
    "Families counted here are reference families, not this collection's own. An unassigned "
    "locus counts towards its nearest where that distance is readable -- a neighbour, never "
    "an identification -- and loci with no family at all are not in the curve.",
    "A family count measures genetic biosynthetic diversity. It is not a measure of "
    "chemical space covered, and nothing here measures gaps.",
    "Redundancy is flagged, never collapsed. Near-identical isolates are not "
    "interchangeable: in one published set of 18 strains above 98% identity, only 18 of 42 "
    "clusters were conserved and the type strain was the best producer of nothing.",
    "A locus running off a contig edge is truncated, so it has fewer domains, so it sits "
    "further from every reference family. Fragmentation manufactures apparent novelty in "
    "one direction only, which is why the contig-edge fraction is reported per band.",
]


def collection_report(ledger, *, bigscape=None, widespread_min_isolates=WIDESPREAD_MIN_ISOLATES,
                      permutations=PERMUTATIONS):
    """Read every run in the ledger and return the collection-level numbers."""
    if not isinstance(widespread_min_isolates, int) or widespread_min_isolates < 2:
        raise ValueError("widespread_min_isolates counts isolates and is at least 2.")
    cutoffs = {row["run_id"]: json.loads(row["provenance"]).get("gcf", {}).get("cutoff")
               for row in rows(ledger, "SELECT run_id, provenance FROM runs")}
    loci, orphaned = _loci(ledger, cutoffs)
    families = defaultdict(set)
    identical = defaultdict(set)
    for locus in loci:
        if locus["family"] is not None:
            families[locus["family"]].add(locus["isolate_id"])
        if locus["sequence_sha256"]:
            identical[locus["sequence_sha256"]].add(locus["isolate_id"])
    isolates = sorted({locus["isolate_id"] for locus in loci})
    return {
        "isolates": len(isolates), "loci": len(loci),
        "loci_with_no_isolate_id": orphaned,
        "distance_bands": _tally(loci, "band"),
        "primary_measures_agreement": _tally(loci, "agreement"),
        "product_classes": dict(sorted(Counter(
            product for locus in loci for product in locus["classes"]).items())),
        "contig_edge": _contig_edge(loci),
        "ripp_loci": sum(1 for locus in loci if locus["ripp_masses"]),
        "ripp_candidate_masses": len({mass for locus in loci for mass in locus["ripp_masses"]}),
        "reference_families": dict(
            summarise(families, isolates, widespread_min=widespread_min_isolates,
                      permutations=permutations),
            # The loci the curve cannot see, reported beside it so it is never read as the
            # whole picture: most loci have no characterised relative to be assigned to.
            loci_with_no_family=sum(1 for one in loci if one["family"] is None),
            loci_counted_by_nearest_family=sum(one["family_is_neighbour"] for one in loci)),
        # This collection's own families, which no reference can answer. Present only when a
        # BiG-SCAPE run is given, because grouping these loci needs an all-pairs comparison.
        "collection_families": None if bigscape is None else _collection_families(
            loci, isolates, bigscape, widespread_min_isolates, permutations),
        "repeated_loci": _repeated(identical),
        "notes": NOTES,
    }


def _collection_families(loci, isolates, bigscape, widespread_min, permutations):
    """Families of this collection's own loci, read from a finished BiG-SCAPE run.

    Loci absent from that run are counted rather than ignored: BiG-SCAPE clusters whatever
    GenBanks it was pointed at, so a large count here means the run covered a different set
    and the family numbers below describe only part of the collection.
    """
    result = read_bigscape(bigscape)
    assigned, groups, missing = families_by_genbank(result), defaultdict(set), 0
    for locus in loci:
        family = assigned.get(locus["genbank"])
        if family is None:
            missing += 1
        else:
            groups[family].add(locus["isolate_id"])
    return dict(summarise(groups, isolates, widespread_min=widespread_min,
                          permutations=permutations),
                cutoff=result["cutoff"], bin_label=result["bin_label"],
                metric=result["metric"], loci_not_in_the_bigscape_run=missing)


def _loci(ledger, cutoffs):
    """One row per distinct locus per isolate, newest run wins on a re-run.

    A region_id is a hash of the genome, the coordinates and the detector settings, so the
    same locus re-run with the same inputs carries the same id and collapses here rather
    than being counted twice.
    """
    records = rows(ledger, "SELECT regions.run_id, regions.region_id, regions.gcf_id, "
                           "regions.details, run_isolates.isolate_id FROM regions "
                           "JOIN run_isolates ON regions.run_id = run_isolates.run_id")
    total = rows(ledger, "SELECT COUNT(*) AS n FROM regions")[0]["n"]
    seen = {}
    for row in records:
        region = json.loads(row["details"])
        reading = axes(region, cutoffs.get(row["run_id"]))
        # Assigned family first, else the nearest one where its distance is readable: a
        # neighbour, never an identification, so it is counted again on its own line.
        nearest = region.get("gcf_nearest") or {}
        neighbour = (row["gcf_id"] is None and nearest.get("nearest_gcf_id") is not None
                     and rests_on_a_distance(nearest.get("decision")))
        family = nearest["nearest_gcf_id"] if neighbour else row["gcf_id"]
        seen[(row["isolate_id"], row["region_id"])] = {
            "isolate_id": row["isolate_id"], "family": family,
            "family_is_neighbour": neighbour,
            "band": reading["gcf_distance_band"], "agreement": reading["agreement"],
            "contig_edge": region.get("contig_edge"), "classes": region.get("classes", []),
            "sequence_sha256": region.get("bgc_sequence_sha256"),
            # BiG-SCAPE keys its output on the region GenBank's filename, so this is the
            # join key to a collection-level clustering.
            "genbank": Path(region["bgc_path"]).name if region.get("bgc_path") else None,
            "ripp_masses": candidate_masses(region),
        }
    return list(seen.values()), total - len(records)


def _tally(loci, key):
    return dict(sorted(Counter(str(locus[key]) for locus in loci).items()))


def _contig_edge(loci):
    """The truncation rate overall and per band, because it is not spread evenly across them."""
    known = [locus for locus in loci if locus["contig_edge"] is not None]
    per_band = defaultdict(lambda: [0, 0])
    for locus in known:
        per_band[str(locus["band"])][0] += bool(locus["contig_edge"])
        per_band[str(locus["band"])][1] += 1
    return {"loci_with_a_known_edge_flag": len(known),
            "fraction": ratio(sum(1 for one in known if one["contig_edge"]), len(known)),
            "fraction_by_band": {band: ratio(edge, total)
                                 for band, (edge, total) in sorted(per_band.items())}}


def _repeated(identical):
    """Byte-identical loci carried by more than one isolate: flagged, never merged."""
    groups = [sorted(found) for found in identical.values() if len(found) > 1]
    return {"identical_loci_shared_by_several_isolates": len(groups),
            "isolate_groups": sorted(groups)}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m npkey.collection",
                                     description=__doc__.splitlines()[0])
    parser.add_argument("ledger", type=Path)
    parser.add_argument("--out", type=Path, help="Defaults to collection_report.json beside the ledger.")
    parser.add_argument("--widespread-min-isolates", type=int, default=WIDESPREAD_MIN_ISOLATES,
                        help="Isolates a family must appear in to count as widespread.")
    parser.add_argument("--bigscape", type=Path,
                        help="A finished BiG-SCAPE 2.0 output directory, to add this "
                             "collection's own families alongside the reference ones.")
    arguments = parser.parse_args(argv)
    report = collection_report(arguments.ledger, bigscape=arguments.bigscape,
                               widespread_min_isolates=arguments.widespread_min_isolates)
    out = arguments.out or arguments.ledger.parent / "collection_report.json"
    write_json(out, report)
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
