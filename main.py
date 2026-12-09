"""Controller: ingest, mine, assign families, add compounds, persist."""

from npkey.ingest import ingest_genome
from npkey.antismash import run_antismash
from npkey.arts_results import annotate_regions
from npkey.gcf_assignment import assign_gcfs
from npkey.compound_context import add_compounds
from npkey.project_store import validate_identifier
from npkey.save_results import save_results
from npkey.sequence_catalog import compare_and_register


def run(source, output_dir, reference_dir, saved_results=None, *, mibig_metadata,
        cutoff=None, unit="region", executable="bigslice", isolate_id=None, project_db=None,
        add_to_collection=False, private_genome=False, arts_dir=None):
    if project_db is not None and isolate_id is None:
        raise ValueError("Set a stable isolate_id when using a project database.")
    if add_to_collection and project_db is None:
        raise ValueError("Set project_db and isolate_id to add BGCs to the collection.")
    if isolate_id is not None:
        validate_identifier(isolate_id, "isolate_id")
    genome = ingest_genome(source, output_dir)
    evidence = run_antismash(genome, output_dir, saved_results=saved_results,
                             private_genome=private_genome)
    evidence = assign_gcfs(evidence, reference_dir, output_dir, cutoff=cutoff, unit=unit,
                           executable=executable)
    # Deliberately after the measurement, not before it: ARTS adds a target hypothesis and
    # nothing in the assignment, the calibration or the review verdict reads what it writes.
    if arts_dir is not None:
        annotate_regions(evidence, arts_dir)
    evidence = add_compounds(evidence, mibig_metadata, output_dir)
    if isolate_id is not None:
        evidence["provenance"]["isolate_id"] = isolate_id
    if project_db is not None:
        compare_and_register(evidence, project_db, isolate_id, add_to_collection=add_to_collection)
    return save_results(evidence, output_dir)
