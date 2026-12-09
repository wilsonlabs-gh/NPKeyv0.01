"""What the pipeline's two primary measures are, and how to read them together.

The pipeline measures relatedness two independent ways and neither is good. In the only
published benchmark against real product similarity, BiG-SLiCE's membership value came
last of the methods tested while antiSMASH's KnownClusterBlast similarity came first --
so the better-measured axis was being computed all along and reported as one footnote
column, while the worse-measured one drove every decision. Both numbers now travel
together everywhere either of them appears.

Neither explains more than a quarter of the variance in actual product similarity, so the
pair is read as two weak witnesses whose *disagreement* is the signal, not as a score to
rank on. KnownClusterBlast's lead is itself partly artefactual: it omits pairs below a
homology threshold, and in one documented case scored 100% in one query direction and 31%
in the reverse, against a true product Tanimoto of 0.09.

They are blind in different directions, which is why reading them together is worth
anything. BiG-SLiCE sees domain composition with no gene-order term at all; KnownCluster-
Blast sees homology to one specific characterised cluster and nothing when there is no
such cluster. A locus the two disagree on is the one worth opening.
"""

from collections import Counter

from .io_utils import record_issue

# A reporting setting the operator can change, not a calibrated biology number: no
# published work ties a KnownClusterBlast percentage to a chemical similarity.
KNOWNCLUSTERBLAST_CLOSE = 50

# Banding, not ranking. The cutoff is a scale-relative landmark, never a measured chemistry
# boundary, so a distance is reported as the band it lands in and loci are not ordered on
# the number itself. Bands are the cutoff and twice the cutoff, the only published
# scale-relative operationalisation of this distance.
BANDS = ("core", "putative", "orphan")

# Every verdict stage 3 can reach, and whether it rests on a distance worth reading. One
# mapping, because this vocabulary previously had no definition site at all: two modules each
# kept a partial restatement of it and those two were exact complements of one another, so a
# new verdict would have been silently missing from both -- banding as if trustworthy in one
# place while losing its compound link in the other. Unknown verdicts raise, so adding one
# forces a decision here rather than failing quietly in two directions.
DECISIONS = {
    "no_features": False,                # The unit carries no biosynthetic domain at all.
    "no_result": False,                  # The query returned nothing for this unit.
    "no_usable_nearest_family": False,   # Nearest centroid is above the measured noise floor.
    "uncalibrated": True,                # A real distance, with no measured floor to judge it.
    "within_cutoff": True,
    "outside_cutoff": True,
}

SUMMARY_METRICS = {
    "gcf_distance": {
        "column": "gcf_distance_lower_is_closer", "direction": "lower_is_closer", "range": [0, 2],
        "definition": "BiG-SLiCE membership value: cosine-like on l2-normalised biosynthetic "
                      "domain feature vectors, so 0.40 demands roughly 92% cosine similarity. "
                      "Read as a band, not a rank: it was the worst-performing chemistry "
                      "proxy in the only published benchmark."},
    "gcf_distance_band": {
        "column": "gcf_distance_band", "direction": "core_is_closest", "range": list(BANDS),
        "definition": "The distance against the cutoff in use: core at or below it, putative "
                      "up to twice it, orphan beyond."},
    "knownclusterblast_similarity": {
        "column": "knownclusterblast_similarity_higher_is_closer",
        "direction": "higher_is_closer", "range": [0, 100],
        "definition": "antiSMASH KnownClusterBlast percentage similarity to a characterised "
                      "reference cluster. Co-primary with the distance, not secondary to it: "
                      "it was the best-performing chemistry proxy measured."},
    "gcf_decision": {
        "column": "gcf_decision", "direction": "names_what_the_measurement_supports",
        "range": sorted(DECISIONS),
        "definition": "What stage 3's reading of the distance rests on. This describes the "
                      "instrument, not the biology: `uncalibrated` means the reference has "
                      "no measured noise floor yet, which is the usual state, not a fault."},
    "primary_measures_agreement": {
        "column": "primary_measures_agreement", "direction": "disagreement_is_interesting",
        "range": ["both_close", "both_distant", "domain_vector_only",
                  "characterised_relative_only", "no_usable_distance"],
        "definition": "How the two primary measures read the same locus. Disagreement means "
                      "one measure saw something the other is blind to."},
    "domain_features": {
        "column": "domain_features", "direction": "higher_is_more_evidence", "range": [0, None],
        "definition": "Biosynthetic domain HMMs hit in this unit. Every distance is computed "
                      "from these, so a low count means a distance resting on little."},
    "private_sequence_similarity": {
        "column": "private_sequence_similarity_higher_is_closer",
        "direction": "higher_is_closer", "range": [0, 1],
        "definition": "Jaccard similarity of translated 7-amino-acid word sets."},
}


def rests_on_a_distance(decision):
    """Whether this verdict carries a distance worth reading, by name not by guesswork."""
    if decision not in DECISIONS:
        raise ValueError(f"Unknown GCF decision {decision!r}; name it in DECISIONS.")
    return DECISIONS[decision]


def band(distance, cutoff):
    """Which band a distance lands in, or None when either number is missing."""
    if distance is None or not cutoff:
        return None
    if distance <= cutoff:
        return "core"
    return "putative" if distance <= 2 * cutoff else "orphan"


def best_knownclusterblast(region):
    """The top-ranked characterised relative, or an empty mapping when there is none."""
    hits = region.get("annotations", {}).get("knownclusterblast", {}).get("hits", [])
    return next(iter(hits), {})


def axes(region, cutoff, close=KNOWNCLUSTERBLAST_CLOSE):
    """Both primary measures for one locus, plus how they read against each other."""
    near = region["gcf_nearest"]
    hit = best_knownclusterblast(region)
    similarity = hit.get("similarity")
    distance = near["distance"] if rests_on_a_distance(near["decision"]) else None
    return {
        "gcf_distance": distance,
        "gcf_distance_band": band(distance, cutoff),
        "gcf_distance_cutoff": cutoff,
        "knownclusterblast_similarity": similarity,
        "knownclusterblast_accession": hit.get("accession") or None,
        "knownclusterblast_description": hit.get("description") or None,
        "agreement": _agreement(distance, near.get("within_cutoff"), similarity, close),
    }


def _agreement(distance, within_cutoff, similarity, close):
    homologous = similarity is not None and similarity >= close
    if distance is None or within_cutoff is None:
        return "no_usable_distance"
    if within_cutoff:
        return "both_close" if homologous else "domain_vector_only"
    return "characterised_relative_only" if homologous else "both_distant"


def read_primary_axes(evidence, cutoff, close=KNOWNCLUSTERBLAST_CLOSE):
    """Count how the two measures read against each other, and report where they disagree.

    The reading itself is deliberately *not* stored on the region. It is a verdict against
    the cutoff in force at the time, and the cutoff is an inherited number that calibration
    has still to replace -- so a stored verdict is one made with a ruler already due to be
    swapped, sitting beside the raw distance it describes. Everything needed to rebuild it
    (both numbers and the cutoff) is persisted anyway, and every consumer recomputes it at
    the point of use, so nothing is lost and nothing can go stale.

    Only one direction of disagreement is reported as an issue. A locus inside the cutoff
    with no characterised relative is the *normal* case -- most cluster families have none --
    so flagging it would flag almost everything. The rare and informative direction is the
    other one: the domain vector calls a locus distant while a characterised cluster is a
    close homolog of it. That is a real relative the domain vector missed, and reading it as
    novelty is the single most likely way for this pipeline to mislead.
    """
    counts = Counter()
    missed = []
    for region in evidence["regions"]:
        reading = axes(region, cutoff, close)
        counts[reading["agreement"]] += 1
        if reading["agreement"] == "characterised_relative_only":
            missed.append(region["region_id"])
    record_issue(evidence, "characterised_relative_outside_distance_cutoff",
                 {"region_ids": sorted(missed),
                  "knownclusterblast_similarity_at_or_above": close,
                  "detail": "A characterised cluster is this close a homolog while the domain-"
                            "vector distance falls outside the cutoff. Read as a relative the "
                            "domain vector missed, never as a novelty call."} if missed else None)
    return dict(sorted(counts.items()))
