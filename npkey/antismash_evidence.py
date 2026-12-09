"""Collect optional antiSMASH 8 evidence by region without changing assignments."""

import re

from .ripp_peptides import label_of, masses_text, region_peptides

SCORES = re.compile(r"\([^()]*\)")  # antiSMASH appends scores; a comparable key must not carry them.
UNKNOWN, HOMOLOG, MODEL = "unknown", "characterised_homolog", "model_call"
SUBSTRATE_CALLS = ("consensus", "trans_at_consensus")
SCAFFOLD_CALLS = ("polymer", "smiles")


def region_annotations(record):
    modules = record["modules"]
    clusterblast = modules.get("antismash.modules.clusterblast")
    known = clusterblast.get("knowncluster") if isinstance(clusterblast, dict) else None
    if not isinstance(known, dict):
        known = None
    known_regions = {hit["region_number"]: hit["ranking"] for hit in (known or {}).get("results", [])}
    nrps = modules.get("antismash.modules.nrps_pks")
    if not isinstance(nrps, dict):
        nrps = {}
    predictions = nrps.get("region_predictions", {})
    substrate_predictions = nrps.get("domain_predictions", {})
    consensus = nrps.get("consensus", {})
    transat = nrps.get("consensus_transat", {})

    def for_region(number, bgc):
        ranked = []
        for rank, (reference, score) in enumerate(known_regions.get(number, [])[:3], start=1):
            ranked.append({
                "rank": rank, "accession": reference["accession"],
                "description": reference.get("description"), "cluster_type": reference.get("cluster_type"),
                "similarity": score.get("similarity"), "core_gene_hits": score.get("core_gene_hits"),
                "pairings": score.get("pairings", []),
            })
        scaffolds = [prediction for prediction in predictions.get(str(number), [])
                     if prediction.get("polymer") or prediction.get("smiles")]
        # Domain IDs are prefixed with the antiSMASH feature name and locus tag.
        genes = _genes(bgc, scaffolds)
        prefixes = tuple(f"nrpspksdomains_{gene}_" for gene in genes)
        domains = {domain: {"prediction": substrate_predictions.get(domain), "consensus": consensus.get(domain),
                            "trans_at_consensus": transat.get(domain)}
                   for domain in sorted(substrate_predictions.keys() | consensus.keys() | transat.keys())
                   if domain.startswith(prefixes)}
        peptides = region_peptides(record, genes)
        return {
            "knownclusterblast": {"status": "available" if known is not None else "unavailable",
                                  "data_version": (known or {}).get("data_version"), "hits": ranked},
            "nrps_pks": {"scaffold_predictions": scaffolds, "domain_predictions": domains},
            "ripp": {"peptides": peptides},
            "chemistry": _chemistry(bgc, genes, domains, scaffolds, peptides,
                                    _paired(ranked, genes)),
        }

    return for_region


def _genes(bgc, scaffolds):
    """Gene names in locus order, so two loci can be compared position by position."""
    order = [tag for feature in bgc.features if feature.type == "CDS"
             for tag in feature.qualifiers.get("locus_tag", [])]
    named = {gene for prediction in scaffolds for gene in prediction.get("ordering", [])}
    return order + sorted(named - set(order))


def _paired(hits, genes):
    """The genes KnownClusterBlast pairs with a gene in a characterised MIBiG cluster.

    Shape-tolerant deliberately: a pairing is nested query/subject data and the only part
    needed here is which of our own gene names appear in it.
    """
    names, found, stack = set(genes), set(), [hit["pairings"] for hit in hits]
    while stack:
        item = stack.pop()
        if isinstance(item, str):
            if item in names:
                found.add(item)
        elif isinstance(item, dict):
            stack.extend(item.values())
        elif isinstance(item, (list, tuple)):
            stack.extend(item)
    return found


def _chemistry(bgc, genes, domains, scaffolds, peptides, paired):
    """One citable row per call, because what separates a rediscovery from an analog is one
    domain selecting a different residue or one tailoring gene present on a single side.

    A pair comparison therefore cites a gene's own substrate or function, never a single
    collapsed string for the whole region.
    """
    positions = {gene: index for index, gene in enumerate(genes)}
    facts = []
    for domain, calls in domains.items():
        gene, label = _domain_gene(domain, genes)
        for source in SUBSTRATE_CALLS:
            # Absent means antiSMASH selects no substrate for this kind of domain at all;
            # present but empty means it tried and could not, which is a fact worth citing.
            if calls.get(source) is not None:
                facts.append(_fact("substrate", gene, positions.get(gene), label,
                                   calls[source], source, paired))
    for feature in bgc.features:
        if feature.type != "CDS":
            continue
        gene = next(iter(feature.qualifiers.get("locus_tag", [])), None)
        for function in feature.qualifiers.get("gene_functions", []):
            facts.append(_fact("gene_function", gene, positions.get(gene), _key(function),
                               function, "gene_functions", paired))
    for prediction in scaffolds:
        for source in SCAFFOLD_CALLS:
            if prediction.get(source):
                facts.append(_fact("scaffold", None, None, source, prediction[source], source, paired))
    for peptide in peptides:
        # The core sequence and the candidate mass set are cited separately: the core is what
        # two loci are compared on, the masses are what an MS run would be searched against.
        label = label_of(peptide)
        facts.append(_fact("ripp_core", peptide["gene"], peptide["position"], label,
                           peptide["core"], peptide["tool"], paired))
        facts.append(_fact("ripp_mass", peptide["gene"], peptide["position"], label,
                           masses_text(peptide["average_masses"]), peptide["tool"], paired))
    return facts


def _domain_gene(domain, genes):
    """antiSMASH names a domain after its gene, so the gene is the longest matching prefix."""
    for gene in sorted(genes, key=len, reverse=True):
        prefix = f"nrpspksdomains_{gene}_"
        if domain.startswith(prefix):
            return gene, domain[len(prefix):]
    return None, domain


def _key(function):
    """Compare on the function antiSMASH names, not on the score it appends to it."""
    return " ".join(SCORES.sub(" ", function).split())


def _fact(kind, gene, position, label, value, source, paired):
    """Mark every value as unknown, from a characterised homolog, or a model call."""
    if not value:
        mark = UNKNOWN
    elif gene in paired:
        mark = HOMOLOG
    else:
        mark = MODEL
    return {"kind": kind, "gene": gene, "position": position, "label": label,
            "value": value or None, "source": source, "evidence": mark}
