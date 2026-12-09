"""Measure how well a reference resolves whatever genomes you point it at.

Nothing about a distance cutoff can be chosen without a null distribution, so this
reports four things per genome and per class: recall@1, the distances of known-correct
query/family pairs, the distances of reference members queried against themselves, and
the distances of known-unrelated pairs. Both comparison granularities appear side by
side.

Ground truth is read from the inputs, not from a list kept here: every annotated
GenBank records its own organism, and every reference entry records its producing
organism, so the expected accessions for a genome are the reference entries recording
the same organism. Point it at genomes whose clusters the reference documents, and
cover both domain-rich (NRPS, PKS) and domain-poor (RiPP) classes, or the per-class
numbers will not mean anything.

    python -m npkey.calibration measure data/reference runs/calibration \\
        --results-root data/genomes --metadata data/mibig_json_4.0.tar.gz \\
        --executable .bigslice/bin/bigslice
"""

import argparse
import json
import math
from pathlib import Path, PurePosixPath
import re
import tarfile

from Bio import SeqIO

from .antismash import run_antismash
from .comparison_units import UNITS
from .gcf_assignment import RANKS, assign_gcfs, calibration_of
from .ingest import ingest_genome
from .io_utils import checksum, ratio, write_json
from .reference_selftest import family_of_record, self_retrieval_status

METHOD = "organism-matched-retrieval-v1"
NOISE_QUANTILE = 0.05
REACH_QUANTILE = 0.95
UNCLASSIFIED = "unclassified"


def organism_index(metadata_archive, release):
    """Index every reference entry by the organism its own record names."""
    archive_path = Path(metadata_archive).expanduser().resolve()
    entries = []
    with tarfile.open(archive_path) as archive:
        # Archive order, not sorted: a backward seek makes gzip rewind and re-inflate.
        for entry in archive:
            if not entry.isfile():
                continue
            name, member = entry.name, PurePosixPath(entry.name)
            if member.parent.name != f"mibig_json_{release}" or not re.fullmatch(r"BGC[0-9]+\.json", member.name):
                continue
            with archive.extractfile(name) as handle:
                record = json.load(handle)
            organism = _organism_of(record)
            if organism:
                entries.append({"accession": record["accession"], "organism": organism,
                                "key": _fold(organism), "species": _species(organism),
                                "classes": _classes(record)})
    return {"entries": entries, "release": release, "archive": str(archive_path),
            "sha256": checksum(archive_path)}


def expected_for(organism, index):
    """The reference entries recording this organism, plus same-species entries that do not."""
    key, species = _fold(organism), _species(organism)
    expected, near = {}, {}
    for entry in index["entries"]:
        if entry["key"] == key:
            expected[entry["accession"]] = {"classes": entry["classes"], "organism": entry["organism"]}
        elif species and entry["species"] == species:
            near[entry["accession"]] = entry["organism"]
    return dict(sorted(expected.items())), dict(sorted(near.items()))


def _fold(organism):
    return " ".join((organism or "").replace(".", " ").casefold().split())


def _species(organism):
    """Genus and species only, so a differently-spelled strain suffix is reported, not matched."""
    tokens = [token for token in _fold(organism).split() if token]
    return " ".join(tokens[:2]) if len(tokens) >= 2 else ""


def _organism_of(record):
    taxonomy = record.get("taxonomy") if isinstance(record.get("taxonomy"), dict) else {}
    cluster = record.get("cluster") if isinstance(record.get("cluster"), dict) else {}
    return taxonomy.get("name") or taxonomy.get("organism_name") or cluster.get("organism_name")


def _classes(record):
    cluster = record.get("cluster") if isinstance(record.get("cluster"), dict) else {}
    biosynthesis = record.get("biosynthesis") if isinstance(record.get("biosynthesis"), dict) else {}
    names = {entry.get("class") for entry in biosynthesis.get("classes", []) if isinstance(entry, dict)}
    names.update(name for name in cluster.get("biosyn_class", []) if isinstance(name, str))
    return sorted(name for name in names if name) or [UNCLASSIFIED]


def genome_organism(genbank_path):
    """Read the organism the genome itself records, so no list of strains is kept here."""
    with Path(genbank_path).open(encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "genbank"):
            return record.annotations.get("organism")
    return None


def measure(reference_dir, output_dir, results_root, metadata_archive, *, unit="region",
            ranks=RANKS, executable="bigslice"):
    """Run every genome under results_root with saved antiSMASH results, both granularities."""
    reference = Path(reference_dir).expanduser().resolve()
    output = Path(output_dir).expanduser().resolve()
    results_root = Path(results_root).expanduser().resolve()
    model = json.loads((reference / "reference.json").read_text(encoding="utf-8"))
    index = organism_index(metadata_archive, model["mibig_release"])
    totals = {scope: _pool() for scope in UNITS}
    report = {"method": METHOD, "comparison_unit": unit, "ranks": ranks,
              "ground_truth": {"source": index["archive"], "sha256": index["sha256"],
                               "release": index["release"], "entries": len(index["entries"])},
              "mibig_release": model["mibig_release"],
              "reference": {"path": str(reference), "model_id": model["model_id"],
                            "threshold": model["threshold"],
                            "self_retrieval_status": self_retrieval_status(model),
                            "calibration_status": "calibrated" if model.get("calibration") else "uncalibrated"},
              "genomes": []}
    directories = sorted(path for path in results_root.iterdir() if path.is_dir()) \
        if results_root.is_dir() else []
    if not directories:
        raise ValueError(f"No genome directories under {results_root}.")
    for directory in directories:
        entry = _genome(directory, index, reference, model, output, unit, ranks, executable)
        if entry["status"] == "measured":
            for scope in UNITS:
                _merge(totals[scope], entry.pop(f"_{scope}"))
        report["genomes"].append(entry)
    report["overall"] = {scope: _summarise(totals[scope]) for scope in UNITS}
    report["calibration"] = _calibration(report, unit, totals[unit]["features"])
    output.mkdir(parents=True, exist_ok=True)
    write_json(output / "calibration_report.json", report)
    return report


def _genome(directory, index, reference, model, output, unit, ranks, executable):
    """The directory name is only a label; the biology comes from the genome's own record."""
    entry = {"genome_id": directory.name}
    genomes = sorted(directory.glob("genome.gb*"))
    saved = directory / "antismash"
    if not genomes or not saved.is_dir():
        return dict(entry, status="no_saved_results", detail=str(directory))
    work = output / directory.name
    genome = ingest_genome(genomes[0], work)
    organism = genome_organism(genome["genbank_path"])
    expected, near = expected_for(organism, index)
    entry.update(organism=organism, same_species_not_matched=near)
    if not expected:
        return dict(entry, status="no_documented_clusters",
                    detail="The reference documents no entry recording this organism."
                           " Check the organism spelling against same_species_not_matched.")
    evidence = run_antismash(genome, work, saved_results=saved)
    evidence = assign_gcfs(evidence, reference, work, ranks=ranks, unit=unit, executable=executable)
    owners = {record: family for record, family in family_of_record(model).items()
              if record in expected}
    pools = _score(evidence, directory.name, expected, owners)
    entry.update(status="measured", regions=len(evidence["regions"]),
                 expected_accessions=sorted(expected),
                 accessions_absent_from_reference=sorted(set(expected) - set(owners)),
                 granularities={scope: _summarise(pools[scope]) for scope in UNITS})
    entry.update({f"_{scope}": pools[scope] for scope in UNITS})
    return entry


def _score(evidence, genome_id, expected, owners):
    """Split every ranked hit into known-correct and known-unrelated by its family's members."""
    related = {}
    for accession, family in sorted(owners.items()):
        related.setdefault(family, set()).update(expected[accession]["classes"])
    pools = {scope: _pool() for scope in UNITS}
    nearest = {}
    for scope, unit_id, classes, features, hit in _hits(evidence):
        pool = pools[scope]
        pool["units"].add(unit_id)
        family = str(hit["gcf_id"])
        if hit["rank"] == 1:
            nearest.setdefault(scope, set()).add(family)
        pool["features"].append([features, hit["distance"], family in related])
        if family in related:
            pool["correct"].append(hit["distance"])
            for name in sorted(related[family]) or [UNCLASSIFIED]:
                pool["correct_by_class"].setdefault(name, []).append(hit["distance"])
        else:
            pool["unrelated"].append(hit["distance"])
            for name in classes or [UNCLASSIFIED]:
                pool["unrelated_by_class"].setdefault(name, []).append(hit["distance"])
    for scope, pool in pools.items():
        if not pool["units"]:
            continue  # Never queried at this granularity: no recall, rather than a recall of 0.
        for accession, family in sorted(owners.items()):
            key = f"{genome_id}:{accession}"
            pool["recall"][key] = family in nearest.get(scope, set())
            pool["classes"][key] = expected[accession]["classes"]
    return pools


def _hits(evidence):
    regions = {region["region_id"]: region for region in evidence["regions"]}
    for hit in evidence["gcf_matches"]:
        region = regions[hit["region_id"]]
        yield "region", hit["region_id"], region["classes"], region["domain_features"], hit
    for region in evidence["regions"]:
        for one in region.get("comparison_units", []):
            for hit in one["matches"]:
                yield "candidate_cluster", one["unit_id"], one["classes"], one["domain_features"], hit


def _pool():
    return {"units": set(), "correct": [], "unrelated": [], "correct_by_class": {},
            "unrelated_by_class": {}, "recall": {}, "classes": {}, "features": []}


def _merge(target, source):
    target["units"] |= source["units"]
    for key in ("correct", "unrelated", "features"):
        target[key].extend(source[key])
    for key in ("correct_by_class", "unrelated_by_class"):
        for name, values in source[key].items():
            target[key].setdefault(name, []).extend(values)
    for key in ("recall", "classes"):
        target[key].update(source[key])


def _summarise(pool):
    recall, by_class = pool["recall"], {}
    for key, hit in sorted(recall.items()):
        for name in pool["classes"].get(key) or [UNCLASSIFIED]:
            by_class.setdefault(name, []).append(hit)
    return {
        "query_units": len(pool["units"]),
        "recall_at_1": {"expected": len(recall), "hits": sum(recall.values()),
                        "value": ratio(sum(recall.values()), len(recall)),
                        "by_class": {name: {"expected": len(values), "hits": sum(values),
                                            "value": ratio(sum(values), len(values))}
                                     for name, values in sorted(by_class.items())}},
        "known_correct": _distribution(pool["correct"]),
        "known_unrelated": _distribution(pool["unrelated"]),
        "known_correct_by_class": {name: _distribution(values)
                                   for name, values in sorted(pool["correct_by_class"].items())},
        "known_unrelated_by_class": {name: _distribution(values)
                                     for name, values in sorted(pool["unrelated_by_class"].items())},
    }


def _quantile(values, fraction):
    return values[max(0, min(len(values) - 1, math.ceil(fraction * len(values)) - 1))]


def _distribution(values):
    values = sorted(values)
    if not values:
        return {"count": 0}
    return {"count": len(values), "min": values[0], "p05": _quantile(values, NOISE_QUANTILE),
            "median": _quantile(values, 0.5), "p95": _quantile(values, REACH_QUANTILE),
            "max": values[-1]}


def _calibration(report, unit, samples):
    """Floor and noise floor measured in the regime they are used, or None if unmeasured."""
    measured = report["overall"][unit]
    correct, unrelated = measured["known_correct"], measured["known_unrelated"]
    if not correct["count"] or not unrelated["count"]:
        return None
    noise_floor, reach = unrelated["p05"], correct["p95"]
    return {
        "method": METHOD, "comparison_unit": unit,
        "definition": f"noise_floor is the p{int(NOISE_QUANTILE * 100):02d} of known-unrelated "
                      f"distances; floor is the p{int(REACH_QUANTILE * 100)} of known-correct "
                      "distances, never above the noise floor.",
        "floor": min(noise_floor, reach), "noise_floor": noise_floor,
        "separable": reach < noise_floor,
        "minimum_domain_features": _feature_floor(samples),
        "known_correct": correct, "known_unrelated": unrelated,
        "per_class_support": _support(measured),
        "source": {"ground_truth": report["ground_truth"], "reference": report["reference"],
                   "genomes": [entry["genome_id"] for entry in report["genomes"]
                               if entry["status"] == "measured"]},
    }


def _feature_floor(samples):
    """The lowest feature count at or above which correct and unrelated distances separate.

    A sparse vector is what makes a distance unstable, and that is measurable directly, so the
    gate is this count rather than a class name standing in for it. None means no count
    separated them: nothing measured to gate on, which the `separable` flag already reports.
    """
    for floor in sorted({count for count, _, _ in samples}):
        correct = sorted(distance for count, distance, ok in samples if count >= floor and ok)
        unrelated = sorted(distance for count, distance, ok in samples if count >= floor and not ok)
        if correct and unrelated and _quantile(correct, REACH_QUANTILE) < _quantile(unrelated, NOISE_QUANTILE):
            return floor
    return None


def _support(measured):
    """Per-class support, so a class with too few pairs reads as uncalibrated rather than confident."""
    names = (set(measured["known_correct_by_class"]) | set(measured["known_unrelated_by_class"])
             | set(measured["recall_at_1"]["by_class"]))
    return {name: {"correct_pairs": measured["known_correct_by_class"].get(name, {}).get("count", 0),
                   "unrelated_pairs": measured["known_unrelated_by_class"].get(name, {}).get("count", 0),
                   "recall_at_1": measured["recall_at_1"]["by_class"].get(name, {}).get("value")}
            for name in sorted(names)}


def write_calibration(reference_dir, calibration):
    """Put the measured numbers in the reference rather than in a document."""
    calibration_of({"calibration": calibration})
    path = Path(reference_dir).expanduser().resolve() / "reference.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    manifest["calibration"] = calibration
    write_json(path, manifest)
    return path


def _report_lines(report):
    yield f"method={report['method']} unit={report['comparison_unit']} reference={report['reference']['path']}"
    for genome in report["genomes"]:
        if genome["status"] != "measured":
            yield f"{genome['genome_id']}: {genome['status']} ({genome.get('detail', '')})"
            continue
        yield f"{genome['genome_id']}: organism={genome['organism']!r} expected={len(genome['expected_accessions'])}"
        for scope, block in genome["granularities"].items():
            recall = block["recall_at_1"]
            yield (f"{genome['genome_id']} {scope}: units={block['query_units']} "
                   f"recall@1={recall['value']} ({recall['hits']}/{recall['expected']}) "
                   f"correct={block['known_correct']} unrelated={block['known_unrelated']}")
            for name, values in recall["by_class"].items():
                yield f"  {name}: recall@1={values['value']} ({values['hits']}/{values['expected']})"
    measured = report["calibration"]
    yield "calibration=" + json.dumps(measured and {key: measured[key] for key in (
        "floor", "noise_floor", "separable", "minimum_domain_features")})


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m npkey.calibration",
                                     description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    measured = commands.add_parser("measure", help="Measure retrieval and emit the distributions.")
    measured.add_argument("reference_dir")
    measured.add_argument("output_dir")
    measured.add_argument("--results-root", required=True,
                          help="Directory of one subdirectory per genome, each holding "
                               "genome.gbk and an antismash/ directory of saved results.")
    measured.add_argument("--metadata", required=True,
                          help="MIBiG JSON archive, read for each entry's producing organism.")
    measured.add_argument("--unit", default="region", choices=UNITS)
    measured.add_argument("--ranks", type=int, default=RANKS)
    measured.add_argument("--executable", default="bigslice")
    measured.add_argument("--write-calibration", action="store_true",
                          help="Record the measured floor and noise floor in reference.json.")
    arguments = parser.parse_args(argv)
    report = measure(arguments.reference_dir, arguments.output_dir, arguments.results_root,
                     arguments.metadata, unit=arguments.unit, ranks=arguments.ranks,
                     executable=arguments.executable)
    print("\n".join(_report_lines(report)))
    if arguments.write_calibration:
        if report["calibration"] is None:
            raise ValueError("Nothing measured: cannot write a calibration to the reference.")
        print("calibration written to", write_calibration(arguments.reference_dir, report["calibration"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
