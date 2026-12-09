"""Read a finished ARTS run: which loci carry a self-protection hypothesis.

A bacterium making a compound that inhibits an essential protein has to protect its own copy
of that protein, usually by carrying a second, resistant version of the gene beside the
cluster. So a duplicated housekeeping gene inside a BGC reads as *"this cluster's product
probably inhibits this protein"* -- a target hypothesis, which is the kind of claim sequence
can support. ARTS tests four things: duplication against a whole-phylum baseline, proximity
to a BGC, disagreement between the gene's phylogeny and the organism's, and a match to a
known resistance model.

**Why it is worth reading.** Duplication and phylogeny are computed over the genome's
housekeeping genes, not over cluster enzymes, so a duplicated gyrB inside a region moves a
biosynthetic-domain distance essentially not at all while being the whole ARTS signal. It is
the one functional signal here that a domain vector cannot in principle see.

**Additive only, and this is not negotiable.** A hit is information; an absence is almost
none and must never count against a locus. Target-directed mining sees one of three
self-protection strategies and is blind by mechanism to siderophores, quorum-sensing
molecules, lipopeptides, pigments -- and above all to anything acting on a eukaryote-specific
target, since the producer has no homolog to protect. That last group is a large share of
interesting marine natural products. Nothing in the measurement layer reads this module's
output. No false-positive rate, precision or recall has ever been published for ARTS by
anyone, and one independent group reported "a large number of false positives" without
quantifying it.

The join is by **interval overlap on (contig, start, end)**, because ARTS does not key on
locus tags: its sequence ids are integer primary keys private to one run. Coordinates come
from `<input>.clust.tsv`, which carries contig, start and end as separate columns; both
sides are Biopython 0-based half-open, so they compare directly.
"""

import csv
import json
from pathlib import Path

from .io_utils import record_issue, require

# ARTS writes each criterion as Yes / No / N/A. "N/A" is not a negative result -- it means
# the step did not run, which happens whenever `-opt` omits it. The distinction is kept.
CRITERIA = {"Duplication": "duplication", "BGC_Proximity": "bgc_proximity",
            "Phylogeny": "phylogeny", "Known_target": "known_resistance_model"}


def read_arts(result_dir):
    """Clusters ARTS called, with coordinates, and the criteria each core gene met."""
    root = Path(result_dir).expanduser().resolve()
    tables = root / "tables"
    clusters = _clusters(root)
    genes = _core_genes(tables / "coretable.tsv", _duplication(tables / "duptable.tsv"))
    hits = _hits(tables / "bgctable.json")
    for cluster in clusters:
        cluster["genes"] = [dict(hit, criteria=genes.get(hit["model"], {}).get("criteria", {}),
                                 criteria_met=genes.get(hit["model"], {}).get("criteria_met", 0))
                            for hit in hits.get(cluster["cluster"], [])]
        cluster["criteria_met_max"] = max((gene["criteria_met"] for gene in cluster["genes"]),
                                          default=0)
    return {"result_dir": str(root), "clusters": clusters, "core_genes": genes}


def annotate_regions(evidence, result_dir):
    """Attach ARTS clusters to the regions they overlap, and report the ones that match none.

    Purely additive: it writes into `annotations` and nothing in the measurement layer reads
    it. Findings go into `evidence["issues"]` rather than only into the return value, because
    the caller runs this as a statement -- so a return value alone would have meant the
    reporting below never reached a single real run.

    An ARTS cluster matching no region means the two tools disagree about where the cluster
    is, usually a contig naming difference. A run where *nothing* matches almost always means
    the wrong result directory was passed, which is the failure worth catching: a wrong
    directory produces plausible overlaps rather than an error, so it would otherwise attach
    target hypotheses to the wrong loci with no signal anywhere in the run.
    """
    result = read_arts(result_dir)
    unmatched = []
    for cluster in result["clusters"]:
        matched = False
        for region in evidence["regions"]:
            if _overlaps(region, cluster):
                region.setdefault("annotations", {}).setdefault(
                    "arts", {"clusters": [], "criteria_met_max": 0})["clusters"].append(cluster)
                matched = True
        if not matched:
            unmatched.append(cluster["cluster"])
    for region in evidence["regions"]:
        arts = region.get("annotations", {}).get("arts")
        if arts:
            arts["criteria_met_max"] = max(one["criteria_met_max"] for one in arts["clusters"])
    summary = {"result_dir": result["result_dir"], "clusters": len(result["clusters"]),
               "clusters_matching_no_region": sorted(unmatched),
               "regions_with_a_hypothesis": sum(
                   1 for region in evidence["regions"]
                   if region.get("annotations", {}).get("arts", {}).get("criteria_met_max", 0))}
    # Recorded so a reader can tell "ARTS did not run" from "ARTS ran and found nothing here";
    # the summary.csv columns are blank in both cases and cannot distinguish them.
    evidence.setdefault("provenance", {})["arts"] = summary
    record_issue(evidence, "arts_clusters_matching_no_region", {
        "clusters": sorted(unmatched), "clusters_read": len(result["clusters"]),
        "arts_contigs": sorted({one["contig"] for one in result["clusters"]}),
        "evidence_contigs": sorted({one["sequence_id"] for one in evidence["regions"]}),
        # Both contig lists, because the usual cause is a naming difference -- and if every
        # cluster read is listed here, it is the wrong result directory.
        } if unmatched else None)
    return summary


def _overlaps(region, cluster):
    """Both sides are 0-based half-open, so an overlap is a plain interval test."""
    return (region["sequence_id"] == cluster["contig"]
            and region["start"] < cluster["end"] and cluster["start"] < region["end"])


def _clusters(root):
    """Coordinates come from `<input>.clust.tsv`, the one place they are separate columns.

    `bgctable.tsv` carries the same numbers as a single `"start - end"` string; this file
    avoids that split entirely. Its cluster numbers have no `cluster-` prefix, which the
    other tables do, so the prefix is added here to give one key across both.
    """
    found = sorted(root.glob("*.clust.tsv"))
    if len(found) != 1:
        raise ValueError(f"Expected one *.clust.tsv in {root}; found {len(found)}.")
    clusters = []
    for row in _tsv(found[0], ("cluster_number", "product", "scaffold/record_number",
                               "start", "end")):
        clusters.append({"cluster": f"cluster-{row['cluster_number']}",
                         "product": row["product"] or None,
                         "contig": row["scaffold/record_number"],
                         "start": int(row["start"]), "end": int(row["end"])})
    return clusters


def _core_genes(path, duplication):
    """Each core gene's four criteria, with how unusual its copy number is where known."""
    genes = {}
    for row in _tsv(path, ("Core_gene", *CRITERIA)):
        criteria = {name: _flag(row[column]) for column, name in CRITERIA.items()}
        genes[row["Core_gene"]] = {
            "description": row.get("Description") or None,
            "function": row.get("Function") or None, "criteria": criteria,
            # Only a met criterion counts. A criterion that did not run is not a failure.
            "criteria_met": sum(1 for value in criteria.values() if value),
            **duplication.get(row["Core_gene"], {})}
    return genes


def _duplication(path):
    """Copy number against the phylum baseline: how unusual the duplication actually is.

    Read from the TSV because `duptable.json` drops its last row.
    """
    if not path.is_file():
        return {}
    return {row["Core_gene"]: {"copies": _number(row.get("Count")),
                               "reference_median_copies": _number(row.get("Ref_median"))}
            for row in _tsv(path, ("Core_gene", "Count"))}


def _hits(path):
    """Genes ARTS flagged inside each cluster, from the JSON rather than the TSV.

    `bgctable.tsv` renders its gene list as a Python literal rather than JSON; the JSON
    holds the same data already parsed, so it is read instead of re-parsing a repr.
    """
    if not path.is_file():
        raise ValueError(f"No ARTS bgctable.json at {path}.")
    data = json.loads(path.read_text(encoding="utf-8"))
    hits = {}
    for cluster, entry in data.items():
        if cluster == "data" or not isinstance(entry, dict):
            continue
        hits[cluster] = [
            {"model": hit[1], "start": int(hit[2]), "end": int(hit[3]), "kind": hit[4],
             "description": hit[5] if len(hit) > 5 else None}
            for hit in entry.get("hits", []) if isinstance(hit, list) and len(hit) >= 5]
    return hits


def _tsv(path, required):
    """Rows of an ARTS table, with the leading `#` stripped off the first column name."""
    if not path.is_file():
        raise ValueError(f"No ARTS table at {path}.")
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        reader.fieldnames = [name.lstrip("#").strip() for name in (reader.fieldnames or [])]
        require(reader.fieldnames, required, "column(s)", path)
        return [row for row in reader if any((value or "").strip() for value in row.values())]


def _flag(value):
    """Yes, No, or neither. N/A means the step did not run, which is not the same as No."""
    text = (value or "").strip().lower()
    return True if text == "yes" else False if text == "no" else None


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None
