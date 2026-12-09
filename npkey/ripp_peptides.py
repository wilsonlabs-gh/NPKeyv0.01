"""Extract the candidate RiPP masses antiSMASH 8 already computes and then discards.

For a RiPP the precursor peptide largely *is* the structure, which is why this class is
legible in a way NRPS/PKS is not: antiSMASH names the core residues and weighs them. These
are the only numbers the pipeline produces that could go into a mass spectrometer
unchanged, and the only predictions that stop being predictions the moment MS data arrives.

antiSMASH 8 shares one `Prepeptide` class across all four of these modules, so one walk
covers every class. Each module's results carry `motifs`, keyed by the precursor's locus
tag, which is structurally parallel to the `nrps_pks` walk beside this one.

Two limits to record rather than correct. antiSMASH 8 dropped MEME/FIMO from the default
tool set, which degrades the `rodeo_score` carried in `detailed_info` for exactly these
four classes; and v8 made lassopeptide precursor calling less generous, so v7 counts do
not reproduce.
"""

from .io_utils import finite_number

MODULES = ("antismash.modules.lanthipeptides", "antismash.modules.thiopeptides",
           "antismash.modules.lassopeptides", "antismash.modules.sactipeptides")


def region_peptides(record, genes):
    """Predicted precursors for one region, in locus order.

    `genes` is the region's own gene list, because `motifs` spans the whole record and a
    record can hold several regions. Filtering on it is what keeps a neighbouring region's
    precursor out of this region's chemistry.
    """
    positions = {gene: index for index, gene in enumerate(genes)}
    peptides = []
    for module in MODULES:
        results = record["modules"].get(module)
        motifs = results.get("motifs") if isinstance(results, dict) else None
        for gene, entries in (motifs or {}).items():
            if gene in positions:
                peptides.extend(_peptide(module, gene, positions[gene], motif)
                                for motif in _entries(entries))
    return sorted(peptides, key=lambda one: (one["position"], one["gene"],
                                             one["peptide_class"] or "", one["core"] or ""))


def _entries(entries):
    """One precursor can yield several predicted cores, so a locus maps to a list."""
    if isinstance(entries, dict):
        return [entries]
    return [one for one in entries if isinstance(one, dict)] if isinstance(entries, list) else []


def _peptide(module, gene, position, motif):
    return {
        "gene": gene, "position": position,
        "tool": motif.get("tool") or module.rsplit(".", 1)[-1],
        "peptide_class": motif.get("peptide_class") or None,
        "peptide_subclass": motif.get("peptide_subclass") or None,
        "core": motif.get("core") or None, "leader": motif.get("leader") or None,
        "tail": motif.get("tail") or None, "score": motif.get("score"),
        # Monoisotopic and average masses are different quantities measured by different
        # instruments, so they are never pooled into one candidate list.
        "monoisotopic_mass": _mass(motif.get("monoisotopic_mass")),
        "average_masses": _masses(motif),
    }


def _masses(motif):
    """A set of candidate masses, never a single value.

    `alternative_weights` holds the other leader-cleavage products antiSMASH considers
    equally possible. Any one of them could be the ion that actually shows up, so
    collapsing them to the first would throw away most of the prediction's reach.
    """
    values = [motif.get("molecular_weight"), *(motif.get("alternative_weights") or [])]
    return sorted({round(mass, 4) for mass in map(_mass, values) if mass is not None})


def _mass(value):
    """A mass is a finite positive number; anything else antiSMASH emits here is absent."""
    return float(value) if finite_number(value) and value > 0 else None


def peptides_of(region):
    """The predicted precursors this module recorded on a region."""
    return region.get("annotations", {}).get("ripp", {}).get("peptides", [])


def candidate_masses(region):
    """Every distinct average candidate mass over a region, sorted.

    One definition of the set, because summary.csv, the shortlist sentence and the
    collection report all quote it. Three separate copies of this comprehension had already
    drifted into disagreeing about whether it was sorted and deduplicated.
    """
    return sorted({mass for one in peptides_of(region) for mass in one["average_masses"]})


def classes_text(peptides):
    """The peptide classes present, in first-seen order, as one comparable string."""
    return ";".join(dict.fromkeys(label_of(one) for one in peptides))


def label_of(peptide):
    """The class antiSMASH assigned, as one comparable key."""
    return "/".join(part for part in (peptide["peptide_class"],
                                      peptide["peptide_subclass"]) if part) or "ripp"


def masses_text(masses):
    return ";".join(f"{mass:g}" for mass in masses)
