"""Turn each locus's facts into a sentence, and pick out the ones that say something.

Assembly, not measurement. Every value here was computed elsewhere; nothing in this module
decides anything, and nothing downstream reads it. It exists because a 40-column table is
not a finding, and because roughly 97% of loci will carry the same three uninformative
answers -- no characterised relative, no documented chemistry, a large distance -- so
whatever is interesting gets buried unless something pulls it out.

**The shortlist is a filter, not a score.** It does not rank loci, order them by novelty, or
combine the measures into one number. A locus appears on it when at least one specific
statement is true of it, and the statement is named on the row. That keeps it consistent
with the decision this project already took: distance is banded and reported, never used to
rank, because the measure it rests on was the worst-performing chemistry proxy in the only
published benchmark.

Two of the four reasons point *away* from a locus rather than towards it. "Likely already
known" is as useful as a lead: it is the dereplication call, and dereplication is what this
pipeline is actually good at.

The sentence names the locus's completeness every time, because a locus running off a
contig edge is truncated, so it has fewer domains, so it sits further from everything --
fragmentation manufactures apparent novelty in one direction only, and a distance quoted
without that caveat is the most misleading number the pipeline produces.
"""

import csv

from .measures import axes
from .ripp_peptides import candidate_masses, classes_text, masses_text, peptides_of

# A reporting setting the operator can change, not a calibrated biology number. One criterion
# alone is weak -- BGC proximity on its own is nearly vacuous, since an ARTS core gene found
# inside a cluster is in a cluster by construction.
MIN_ARTS_CRITERIA = 2

SHORTLIST_FIELDS = ("region_id", "sequence_id", "region_number", "reasons", "readout")

REASONS = {
    "characterised_relative_missed_by_the_distance":
        "A characterised cluster is a close homolog while the domain-vector distance says "
        "distant. Read as a relative the domain vector missed, not as novelty.",
    "likely_already_known":
        "Both measures agree this is close to something characterised. The dereplication "
        "call: worth confirming, not worth chasing.",
    "candidate_mass_to_search":
        "A RiPP precursor with at least one candidate mass. The only output here that can "
        "be checked directly against a spectrum.",
    "target_hypothesis":
        "A duplicated housekeeping gene inside the cluster. Suggests what the product may "
        "inhibit. A hypothesis to test; its absence means nothing either way.",
}


def sentence(region, cutoff):
    """One readable line: what the locus is, how related it is, and what is attached."""
    reading = axes(region, cutoff)
    parts = [_identity(region), _relatedness(reading), _characterised(reading)]
    parts += [part for part in (_ripp(region), _arts(region)) if part]
    return ". ".join(parts) + "."


def reasons(region, cutoff, *, min_arts_criteria=MIN_ARTS_CRITERIA):
    """Which specific statements are true of this locus. Empty means it says nothing."""
    agreement = axes(region, cutoff)["agreement"]
    found = []
    if agreement == "characterised_relative_only":
        found.append("characterised_relative_missed_by_the_distance")
    if agreement == "both_close":
        found.append("likely_already_known")
    if candidate_masses(region):
        found.append("candidate_mass_to_search")
    if criteria_met(region) >= min_arts_criteria:
        found.append("target_hypothesis")
    return found


def write_shortlist(evidence, path, cutoff, *, min_arts_criteria=MIN_ARTS_CRITERIA):
    """Write only the loci something is true of, and return how many that was."""
    rows = []
    for region in evidence["regions"]:
        found = reasons(region, cutoff, min_arts_criteria=min_arts_criteria)
        if found:
            rows.append({"region_id": region["region_id"],
                         "sequence_id": region["sequence_id"],
                         "region_number": region.get("region_number"),
                         "reasons": ";".join(found), "readout": sentence(region, cutoff)})
    # Grouped by what is true of them, then by position. Deliberately not ordered by any
    # measure: an ordering would be a ranking, and this is a filter.
    rows.sort(key=lambda row: (row["reasons"], row["sequence_id"], row["region_number"] or 0))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=SHORTLIST_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def _identity(region):
    classes = "/".join(region.get("classes") or []) or "no class called"
    length = (region["end"] - region["start"]) / 1000
    edge = region.get("contig_edge")
    state = ("runs off a contig edge, so it is truncated" if edge
             else "complete" if edge is False else "completeness unknown")
    return (f"{region['sequence_id']} region {region.get('region_number')}: "
            f"{classes}, {length:.1f} kb, {state}")


def _relatedness(reading):
    if reading["gcf_distance_band"] is None:
        return "No usable distance to the reference"
    return (f"{reading['gcf_distance_band'].capitalize()} band "
            f"(distance {reading['gcf_distance']:.2f}, cutoff {reading['gcf_distance_cutoff']})")


def _characterised(reading):
    similarity = reading["knownclusterblast_similarity"]
    if similarity is None:
        return "No characterised relative found"
    named = reading["knownclusterblast_description"]
    return (f"Closest characterised: {similarity}% to "
            f"{reading['knownclusterblast_accession']}" + (f" ({named})" if named else ""))


def _ripp(region):
    peptides = peptides_of(region)
    if not peptides:
        return None
    classes = classes_text(peptides)
    cores = ";".join(one["core"] for one in peptides if one["core"])
    masses = candidate_masses(region)
    return (f"RiPP: {classes}" + (f", core {cores}" if cores else "")
            + (f", candidate masses {masses_text(masses)}" if masses
               else ", no mass computed"))


def _arts(region):
    genes = arts_genes(region)
    if genes is None:
        return None
    if not genes:
        return "ARTS: a cluster matched here but no core gene met a criterion"
    best = max(genes, key=lambda gene: gene["criteria_met"])
    met = ", ".join(name.replace("_", " ") for name, value in best["criteria"].items() if value)
    return (f"ARTS: {best.get('description') or best['model']} ({met}), "
            f"{best['criteria_met']} of 4 criteria")


def arts_genes(region):
    """Every ARTS core gene meeting a criterion over this locus, or None when ARTS was not run.

    Public because `summary_csv` builds its ARTS columns from the same walk; two copies of it
    had to be checked against each other to confirm they agreed on what a core gene is.
    """
    arts = region.get("annotations", {}).get("arts")
    if not arts:
        return None
    return [gene for cluster in arts["clusters"] for gene in cluster["genes"]
            if gene["criteria_met"]]


def criteria_met(region):
    """The most criteria any one core gene met here. Zero when ARTS was not run."""
    return region.get("annotations", {}).get("arts", {}).get("criteria_met_max", 0)
