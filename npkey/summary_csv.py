"""The run's one-row-per-locus report, which is a different job from the ledger.

`save_results.py` persists nodes, relationships and provenance; this writes the flat table
a person actually reads. Splitting them is what lets either grow without the other.

The two primary measures sit side by side at the front, with how they read against each
other, because either one alone is the weaker half of the evidence and the pipeline spent
a long time presenting the worse-measured one as the finding and the better-measured one
as a footnote near the end of the row.
"""

from collections import Counter
import csv

from .measures import axes, best_knownclusterblast
from .readout import arts_genes, criteria_met, reasons, sentence
from .ripp_peptides import candidate_masses, classes_text, masses_text, peptides_of

# Taken straight off the region. Named separately from FIELDS because FIELDS exists to order
# columns for a reader, and slicing a presentation order to decide where values come from
# means a cosmetic reorder silently blanks a column.
REGION_FIELDS = ("region_id", "sequence_id", "start", "end", "gcf_id", "gcf_status")

FIELDS = [
    *REGION_FIELDS,
    # The bottom line first: one sentence, and what (if anything) is true of this locus.
    # A row with no reasons is a row that says nothing, which is most of them.
    "readout", "shortlist_reasons",
    # Co-primary, read together. Disagreement between them is the signal.
    "gcf_distance_lower_is_closer", "gcf_distance_band", "gcf_distance_cutoff",
    "knownclusterblast_similarity_higher_is_closer", "knownclusterblast_accession",
    "knownclusterblast_description", "primary_measures_agreement",
    "gcf_decision", "comparison_unit", "comparison_unit_id", "nearest_gcf_id",
    "domain_features", "model_id", "mibig_accessions",
    "region_number", "nearest_mibig_accessions", "isolate_id", "locus_id",
    "bgc_sequence_sha256", "knownclusterblast_reference_compounds",
    "nearest_private_isolate", "private_sequence_similarity_higher_is_closer",
    "nrps_pks_polymer", "nrps_pks_smiles", "substrate_calls",
    # RiPP predictions are the only numbers here that could be searched against a spectrum.
    "ripp_peptide_classes", "ripp_core_peptides", "ripp_monoisotopic_masses",
    "ripp_candidate_masses",
    # Additive only. An ARTS hit is a target hypothesis; an empty cell is not evidence
    # against a locus and nothing in the measurement layer reads these.
    "arts_criteria_met", "arts_criteria", "arts_core_genes",
    "annotated_gene_functions", "chemistry_evidence",
]


def write_summary(evidence, path, model):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for region in evidence["regions"]:
            writer.writerow(_row(region, evidence, model))
    return path


def _row(region, evidence, model):
    row = {key: region[key] for key in REGION_FIELDS}
    reading = axes(region, model["cutoff"])
    chosen = region["gcf_nearest"]  # Stage 3 always sets it; there is no second source.
    family = chosen["nearest_gcf_id"]
    # A nearest-neighbour query always returns something; above the calibrated noise floor
    # that nearest family is not usable, so only evidence.json keeps it.
    usable = chosen["decision"] != "no_usable_nearest_family"
    row.update(region_number=region.get("region_number"),
               nearest_mibig_accessions=";".join(model["families"].get(str(family), []))
               if usable else "")
    row.update(readout=sentence(region, model["cutoff"]),
               shortlist_reasons=";".join(reasons(region, model["cutoff"])))
    row.update(gcf_distance_band=reading["gcf_distance_band"],
               gcf_distance_cutoff=reading["gcf_distance_cutoff"],
               knownclusterblast_similarity_higher_is_closer=reading["knownclusterblast_similarity"],
               knownclusterblast_accession=reading["knownclusterblast_accession"],
               knownclusterblast_description=reading["knownclusterblast_description"],
               primary_measures_agreement=reading["agreement"])
    row.update(_annotation_columns(region, evidence["provenance"].get("isolate_id")))
    row.update(gcf_decision=chosen["decision"],
               comparison_unit=chosen["scope"], comparison_unit_id=chosen["unit_id"],
               nearest_gcf_id=family if usable else None,
               # Deliberately the raw distance, not `reading["gcf_distance"]`, which `axes`
               # nulls once the decision says the number is not worth reading. The CSV keeps
               # the measurement and lets the band and the decision beside it say what it is
               # worth; `evidence.json` is not the only place the number should survive.
               gcf_distance_lower_is_closer=chosen["distance"],
               domain_features=chosen["domain_features"], model_id=model["model_id"],
               mibig_accessions=";".join(model["families"].get(str(region["gcf_id"]), [])))
    return row


def _annotation_columns(region, isolate_id):
    hit = best_knownclusterblast(region)
    whole = next((c for c in region.get("sequence_comparisons", []) if c["scope"] == "region"), {})
    private = next(iter(whole.get("private_hits", [])), {})
    return {
        "isolate_id": isolate_id, "locus_id": region.get("locus_id"),
        "bgc_sequence_sha256": region.get("bgc_sequence_sha256"),
        "knownclusterblast_reference_compounds": ";".join(
            compound["name"] for compound in hit.get("reference_compounds", [])
            if compound.get("name")),
        "nearest_private_isolate": private.get("isolate_id"),
        "private_sequence_similarity_higher_is_closer": private.get("similarity"),
        **_ripp_columns(region),
        **_arts_columns(region),
        **_chemistry_columns(region.get("annotations", {}).get("chemistry", [])),
    }


def _arts_columns(region):
    """Blank when ARTS was not run. Blank is not a negative result for any locus."""
    genes = arts_genes(region)
    if genes is None:
        return {"arts_criteria_met": None, "arts_criteria": "", "arts_core_genes": ""}
    met = {name for gene in genes for name, value in gene["criteria"].items() if value}
    return {
        "arts_criteria_met": criteria_met(region),
        "arts_criteria": ";".join(sorted(met)),
        "arts_core_genes": ";".join(f"{gene['model']}:{gene['criteria_met']}"
                                    for gene in sorted(genes, key=lambda one: one["model"])),
    }


def _ripp_columns(region):
    """The region's candidate masses as a list, which is the form an MS search needs.

    Monoisotopic and average masses stay in separate columns: they are different quantities
    read off different instruments, and pooling them would make the list unsearchable.
    """
    peptides = peptides_of(region)
    return {
        "ripp_peptide_classes": classes_text(peptides),
        "ripp_core_peptides": ";".join(f"{one['gene']}:{one['core']}"
                                       for one in peptides if one["core"]),
        "ripp_monoisotopic_masses": masses_text(sorted(
            {one["monoisotopic_mass"] for one in peptides
             if one["monoisotopic_mass"] is not None})),
        "ripp_candidate_masses": masses_text(candidate_masses(region)),
    }


def _chemistry_columns(facts):
    """One row per region has to collapse the per-gene facts; `evidence.json` keeps them apart."""
    scaffold = {}
    for fact in facts:
        if fact["kind"] == "scaffold":
            scaffold.setdefault(fact["label"], fact["value"])
    return {
        "nrps_pks_polymer": scaffold.get("polymer"), "nrps_pks_smiles": scaffold.get("smiles"),
        "substrate_calls": ";".join(f"{fact['gene']}:{fact['label']}={fact['value']}"
                                    for fact in facts if fact["kind"] == "substrate" and fact["value"]),
        "annotated_gene_functions": ";".join(dict.fromkeys(
            fact["label"] for fact in facts if fact["kind"] == "gene_function")),
        # Which calls rest on a characterised homolog, which on a model, and which are missing.
        "chemistry_evidence": ";".join(f"{mark}:{count}" for mark, count in
                                       sorted(Counter(fact["evidence"] for fact in facts).items())),
    }
