"""Query units for BiG-SLiCE: whole antiSMASH regions and their candidate clusters.

A region is the union of everything overlapping, so it can hold several unrelated
pathways while a reference entry is one curated pathway. Slicing the `cand_cluster`
features gives both sides the same delimitation rule. Biopython's `record[start:end]`
drops `annotations`, which makes BiG-SLiCE parse the file as antiSMASH 4 and return no
BGC at all, so every slice is rebuilt with the structured comment, a protocluster, one
region feature carrying `contig_edge` and `product`, and translated CDS features.
"""

from io import StringIO
from pathlib import Path
import warnings
from Bio import BiopythonWarning, SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation
from .io_utils import checksum

SCHEMA = "comparison-units-v1"
UNITS = ("region", "candidate_cluster")
SUFFIX = ".region001.gbk"
MERGED_KIND = "neighbouring"  # The kind that groups unrelated adjacent pathways.
TOOL = "npkey-comparison-unit"
FIELDS = ("unit_id", "region_id", "scope", "candidate_cluster_number", "kind", "classes",
          "start", "end", "path", "checksum", "coding_sequences", "dropped_cds", "rebuilt")


def prepare_units(region, directory):
    """Write one GenBank per candidate cluster and return every unit, region scope first."""
    source = Path(region["bgc_path"])
    with source.open(encoding="utf-8") as handle:
        record = SeqIO.read(handle, "genbank")
    units = [_unit(region, "region", unit_id=region["region_id"], path=str(source),
                   classes=list(region["classes"]), start=0, end=len(record),
                   checksum=region["bgc_checksum"],
                   coding_sequences=sum(f.type == "CDS" for f in record.features))]
    units.extend(_candidates(region, record, Path(directory)))
    identifiers = [unit["unit_id"] for unit in units]
    if len(set(identifiers)) != len(identifiers) or any("." in name for name in identifiers):
        raise ValueError(f"Comparison unit identifiers must be unique and dot-free: {identifiers}")
    return units


def staged_name(stem):
    """BiG-SLiCE names a BGC after the file it was given, so staging owns both directions."""
    return f"{stem}{SUFFIX}"


def unit_id_from(filename):
    """The inverse of `staged_name`, applied to the filename BiG-SLiCE reports back."""
    return filename.split(".region")[0]


def _unit(region, scope, **fields):
    """One fixed key order, so repeated runs serialise the unit identically."""
    unit = dict.fromkeys(FIELDS)
    unit.update(region_id=region["region_id"], scope=scope, dropped_cds=[], rebuilt=[])
    unit.update(fields)
    return unit


def _candidates(region, record, directory):
    version = (record.annotations.get("structured_comment") or {}).get("antiSMASH-Data", {}).get("Version")
    if not version:
        # Without it BiG-SLiCE takes its antiSMASH-4 branch and yields no BGC, silently.
        raise ValueError(f"Region GenBank carries no antiSMASH-Data version: {region['bgc_path']}")
    parent = next((feature for feature in record.features if feature.type == "region"), None)
    edge = list((parent.qualifiers.get("contig_edge") if parent else None) or ["False"])
    fallback = list((parent.qualifiers.get("product") if parent else None) or region["classes"]) or ["unknown"]
    units = []
    for ordinal, feature in enumerate((f for f in record.features if f.type == "cand_cluster"), start=1):
        kind = (feature.qualifiers.get("kind") or [None])[0]
        number = int((feature.qualifiers.get("candidate_cluster_number") or [ordinal])[0])
        if kind == MERGED_KIND or len(feature.location.parts) != 1:
            continue
        start, end = int(feature.location.start), int(feature.location.end)
        if not 0 <= start < end <= len(record):
            raise ValueError(f"Candidate cluster {number} is outside {region['bgc_path']}.")
        products = list(feature.qualifiers.get("product") or fallback)
        sliced, rebuilt = _rebuild(record, start, end, version, edge, products, number)
        unit_id = f"{region['region_id']}-cand{number:03d}"
        path = directory / staged_name(unit_id)
        _write(path, sliced)
        units.append(_unit(region, "candidate_cluster", unit_id=unit_id, path=str(path),
                           candidate_cluster_number=number, kind=kind, classes=products,
                           start=start, end=end, checksum=checksum(path),
                           coding_sequences=sum(f.type == "CDS" for f in sliced.features),
                           dropped_cds=_dropped(record, start, end), rebuilt=rebuilt))
    return units


def _rebuild(record, start, end, version, edge, products, number):
    """Restore the four things BiG-SLiCE needs and that a plain slice loses."""
    sliced = record[start:end]
    sliced.annotations["molecule_type"] = record.annotations.get("molecule_type") or "DNA"
    sliced.annotations["structured_comment"] = {"antiSMASH-Data": {"Version": version}}
    span = SimpleLocation(0, len(sliced), strand=1)
    kept = [feature for feature in sliced.features if feature.type != "region"]
    rebuilt = ["region"]
    features = [SeqFeature(span, type="region", qualifiers={
        "region_number": [str(number)], "contig_edge": edge, "product": products, "tool": [TOOL]})]
    if not any(feature.type == "protocluster" for feature in kept):
        rebuilt.append("protocluster")
        features.append(SeqFeature(span, type="protocluster", qualifiers={
            "protocluster_number": ["1"], "product": products, "tool": [TOOL]}))
    for feature in kept:
        if feature.type == "CDS" and not feature.qualifiers.get("translation"):
            protein = _translate(feature, sliced.seq)
            if protein is None:
                continue  # A null amino-acid sequence fails BiG-SLiCE's FASTA export.
            feature.qualifiers["translation"] = [protein]
            rebuilt.append("translation")
        features.append(feature)
    sliced.features = features
    return sliced, sorted(set(rebuilt))


def _translate(feature, sequence):
    nucleotides = feature.extract(sequence)
    trimmed = nucleotides[:len(nucleotides) // 3 * 3]
    protein = str(trimmed.translate(to_stop=True)) if trimmed else ""
    return protein or None


def _dropped(record, start, end):
    """Biopython keeps only fully contained features, so a straddling gene is lost."""
    dropped = set()
    for feature in record.features:
        if feature.type != "CDS" or feature.location is None:
            continue
        left, right = int(feature.location.start), int(feature.location.end)
        if left < end and start < right and not (start <= left and right <= end):
            label = feature.qualifiers.get("locus_tag") or feature.qualifiers.get("gene")
            dropped.add(label[0] if label else f"{left}-{right}")
    return sorted(dropped)


def _write(path, sliced):
    handle = StringIO()
    with warnings.catch_warnings():
        # antiSMASH qualifier names exceed the GenBank length the writer warns about.
        warnings.simplefilter("ignore", BiopythonWarning)
        SeqIO.write(sliced, handle, "genbank")
    temporary = path.with_suffix(".tmp")
    temporary.write_text(handle.getvalue(), encoding="utf-8", newline="\n")
    temporary.replace(path)
