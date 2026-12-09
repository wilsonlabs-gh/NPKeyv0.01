"""Review a run's loci against their nearest private neighbours, one row per pair.

    python -m npkey.review PROJECT.sqlite EVIDENCE.json --out candidate_review.csv

Pairs come from the sequence search already in the project database, which is the one
mechanism for reaching a neighbour, an earlier assembly of the same isolate included. The
verdict is a fixed ordered list of checks rather than an aggregate score, and every row
records which check fired, so a verdict can always be traced to the fact that produced it.

Chemistry is compared per gene, from the facts each run recorded for its own locus. Only
whole-locus (`region` scope) comparisons are reviewed: a finding attaches to a locus, so a
finer protocluster hit would repeat the same locus pair with a narrower coverage number.
"""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path

from .io_utils import ratio
from .measures import axes
from .project_store import DOCUMENTED_RESULTS, project

MIN_COVERAGE = 0.8  # A review setting the operator can change, not a calibrated biology number.
FIELDS = ("query_region_id", "query_locus_id", "query_scope",
          # Both primary measures, as context only: `_verdict` never reads either.
          "query_gcf_distance_band", "query_knownclusterblast_similarity_higher_is_closer",
          "neighbour_isolate_id",
          "neighbour_genome_sha256", "neighbour_locus_id", "neighbour_scope", "neighbour_relation",
          "sequence_similarity_higher_is_closer", "sequence_containment_higher_is_closer",
          "query_coverage_higher_is_more_complete", "neighbour_coverage_higher_is_more_complete",
          "query_contig_edge", "neighbour_contig_edge", "differences", "finding_ids",
          "finding_evidence", "decision", "decision_step", "reason")


def review(project_db, evidence_path, out_path, *, min_coverage=MIN_COVERAGE):
    """Write one reviewed pair per row and return the counts, so a caller can report them."""
    if not isinstance(min_coverage, (int, float)) or isinstance(min_coverage, bool) \
            or not 0 <= min_coverage <= 1:
        raise ValueError("min_coverage is a fraction between 0 and 1.")
    evidence = json.loads(Path(evidence_path).expanduser().resolve().read_text(encoding="utf-8"))
    # The assignment is real and simply has no documented chemistry behind it; stage 3 said so.
    undocumented = set(next((row.get("region_ids", []) for row in evidence.get("issues", [])
                             if row["issue"] == "assigned_family_has_no_reference_members"), []))
    cutoff = evidence.get("provenance", {}).get("gcf", {}).get("cutoff")
    out = Path(out_path).expanduser().resolve()
    rows = []
    with project(project_db) as db:
        for region in evidence["regions"]:
            whole = next((comparison for comparison in region.get("sequence_comparisons", [])
                          if comparison["scope"] == "region"), None)
            for hit in (whole or {}).get("private_hits", []):
                rows.append(_pair(db, region, whole, hit, undocumented, min_coverage, cutoff))
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return {"pairs": len(rows), "min_coverage": min_coverage, "review": str(out),
            "decisions": dict(sorted(Counter(row["decision"] for row in rows).items()))}


def _pair(db, region, comparison, hit, undocumented, min_coverage, cutoff):
    key = (hit["isolate_id"], hit["genome_sha256"], hit["location"].get("locus_id"))
    stored = db.execute("SELECT facts FROM locus_chemistry WHERE isolate_id=? AND genome_sha256=? "
                        "AND locus_id=?", key).fetchone()
    findings = [dict(row) for row in db.execute(
        "SELECT finding_id, evidence, result FROM findings WHERE isolate_id=? AND genome_sha256=? "
        "AND locus_id=? ORDER BY finding_id", key)]
    query_facts = region.get("annotations", {}).get("chemistry", [])
    neighbour_facts = json.loads(stored["facts"]) if stored else []
    shared = hit["shared_words"]
    reading = axes(region, cutoff)
    row = {
        "query_region_id": region["region_id"], "query_locus_id": region.get("locus_id"),
        "query_scope": comparison["scope"],
        "query_gcf_distance_band": reading["gcf_distance_band"],
        "query_knownclusterblast_similarity_higher_is_closer":
            reading["knownclusterblast_similarity"],
        "neighbour_isolate_id": key[0],
        "neighbour_genome_sha256": key[1], "neighbour_locus_id": key[2],
        "neighbour_scope": hit["scope"], "neighbour_relation": hit["relation"],
        "sequence_similarity_higher_is_closer": hit["similarity"],
        "sequence_containment_higher_is_closer": hit["containment"],
        "query_coverage_higher_is_more_complete": ratio(shared, comparison["word_count"]),
        "neighbour_coverage_higher_is_more_complete": ratio(shared, hit["word_count"]),
        "query_contig_edge": region.get("contig_edge"),
        "neighbour_contig_edge": hit["location"].get("contig_edge"),
        "finding_ids": ";".join(finding["finding_id"] for finding in findings),
        "finding_evidence": ";".join(dict.fromkeys(f"{finding['evidence']}:{finding['result']}"
                                                   for finding in findings)),
    }
    comparable = bool(query_facts) and bool(neighbour_facts)
    differences = _differences(query_facts, neighbour_facts) if comparable else []
    row["differences"] = ";".join(differences)
    notes = [] if comparable else ["chemistry not recorded on both sides"]
    row.update(zip(("decision", "decision_step", "reason"),
                   _verdict(row, differences, findings,
                            region["region_id"] in undocumented, min_coverage, notes)))
    return row


def _differences(query_facts, neighbour_facts):
    """Cite each fact on its own: a disagreeing substrate call, or a function on one side only.

    An unknown call on either side is missing information rather than a difference, so it is
    never reported as one: that is how a gap in the prediction would become a false analog.

    RiPP core peptides are compared the same way and for the reason they are extracted at
    all: for a RiPP the core largely *is* the structure, so a changed core is the strongest
    analog signal sequence alone can give. Omitting it would report two RiPPs with different
    products as having no difference between them.
    """
    differences = _positional("substrate", "substrate", query_facts, neighbour_facts)
    differences += _positional("ripp core", "ripp_core", query_facts, neighbour_facts)
    functions, other_functions = _functions(query_facts), _functions(neighbour_facts)
    differences.extend(f"gene function only in query: {label}"
                       for label in sorted(functions - other_functions))
    differences.extend(f"gene function only in neighbour: {label}"
                       for label in sorted(other_functions - functions))
    return differences


def _positional(name, kind, query_facts, neighbour_facts):
    """Calls of one kind in locus order, compared position by position."""
    calls, theirs = _ordered(query_facts, kind), _ordered(neighbour_facts, kind)
    differences = []
    for position, ((label, ours), (other, value)) in enumerate(zip(calls, theirs), start=1):
        if ours and value and ours != value:
            differences.append(f"{name} {position}: {label}={ours} vs {other}={value}")
    if len(calls) != len(theirs):
        differences.append(f"{name} calls: {len(calls)} vs {len(theirs)}")
    return differences


def _ordered(facts, kind):
    """Facts of one kind in locus order, so two loci align position by position."""
    return [(fact["label"], fact["value"]) for fact in facts if fact["kind"] == kind]


def _functions(facts):
    return {fact["label"] for fact in facts if fact["kind"] == "gene_function"}


def _verdict(row, differences, findings, undocumented_family, min_coverage, notes):
    """The fixed order. Coverage takes precedence over everything else, because a truncated
    locus cannot be told apart from one genuinely missing a module — and if truncation could
    produce `possible_analog`, every contig break would become a novel-compound generator.
    """
    coverage = []
    for side in ("query", "neighbour"):
        edge = row[f"{side}_contig_edge"]
        value = row[f"{side}_coverage_higher_is_more_complete"]
        if edge is None:
            coverage.append(f"{side} contig edge unknown")
        elif edge:
            coverage.append(f"{side} runs off a contig edge")
        if value is None or value < min_coverage:
            coverage.append(f"{side} coverage {value} below {min_coverage}")
    documented = [finding["finding_id"] for finding in findings
                  if finding["evidence"] == "measured" and finding["result"] in DOCUMENTED_RESULTS]
    if coverage:
        return "unresolved", "1_core_coverage", "; ".join(coverage + notes)
    if differences:
        return "possible_analog", "2_module_or_tailoring_difference", "; ".join(differences[:3] + notes)
    if documented:
        return ("check_rediscovery", "3_documented_chemistry_on_neighbour",
                "; ".join([f"measured finding {','.join(documented)} on a comparable locus"] + notes))
    if undocumented_family:
        return ("assigned_family_undocumented", "4_assigned_family_has_no_reference_members",
                "; ".join(["the assignment is real and no reference member documents its chemistry"] + notes))
    return ("related_only", "5_no_difference_and_no_documented_chemistry",
            "; ".join([f"comparable loci, {len(findings)} finding(s) on the neighbour, "
                       "none measured and documented"] + notes))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m npkey.review",
                                     description=__doc__.splitlines()[0])
    parser.add_argument("database")
    parser.add_argument("evidence", type=Path)
    parser.add_argument("--out", type=Path, help="Defaults to candidate_review.csv beside the evidence.")
    parser.add_argument("--min-coverage", type=float, default=MIN_COVERAGE,
                        help="Shared-word fraction each side must reach before a pair is comparable.")
    arguments = parser.parse_args(argv)
    out = arguments.out or arguments.evidence.parent / "candidate_review.csv"
    print(json.dumps(review(arguments.database, arguments.evidence, out,
                            min_coverage=arguments.min_coverage), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
