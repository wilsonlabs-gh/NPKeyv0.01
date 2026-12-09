"""Run one BiG-SLiCE query against a frozen reference, and check a reference against itself.

`query_reference` is the single owner of the staging layout, the engine-version gate and the
report lookup; both the build's self-check and stage 3 go through it. Kept out of
`gcf_assignment` so the build does not have to import the query stage.
"""

from contextlib import contextmanager
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from .comparison_units import staged_name, unit_id_from
from .io_utils import execute, rows, write_json

METHOD = "self-retrieval-query-v2"
SAMPLE = 5
EPSILON = 1e-6  # Float comparison only: the build's recorded distance is the expected value.


def self_retrieval_status(manifest):
    """One reading of the stamp, so the engine and the harness cannot disagree."""
    stamp = manifest.get("self_retrieval")
    status = stamp.get("status") if isinstance(stamp, dict) else None
    return status or "unverified"


def family_of_record(manifest):
    """Invert the manifest's families into accession -> family id."""
    return {member: family for family, members in manifest["families"].items() for member in members}


def self_retrieval(root, manifest, work, *, executable="bigslice"):
    """Stamp whether sampled records reproduce the family and distance the build recorded.

    Compared against the build's own `membership_value`, this needs no threshold of its own. A
    tolerance here would measure how wide a family is — which the build already decided when it
    admitted members at its clustering threshold — rather than whether the query path works.
    """
    root, work = Path(root).expanduser().resolve(), Path(work).expanduser().resolve()
    records = root / "input/mibig/records"
    recorded = _recorded(root / "engine/result/data.db")
    chosen = _sample(manifest["families"], SAMPLE)
    missing = [name for name in chosen if not (records / f"{name}.gbk").is_file()]
    stamp = {"method": METHOD, "records_missing": missing, "samples": [], "failures": [],
             "status": "no_samples"}
    queried = [name for name in chosen if name not in missing]
    work.mkdir(parents=True, exist_ok=True)
    if queried:
        nearest = _nearest(root, manifest, work, {name: records / f"{name}.gbk" for name in queried},
                           executable=executable)
        for name in queried:
            family, distance = nearest[name]
            own, built = recorded.get(name, (None, None))
            returned = (str(family) == str(own) and built is not None
                        and abs(distance - built) <= EPSILON)
            stamp["samples"].append({"accession": name, "expected_gcf_id": own,
                                     "build_distance": built, "gcf_id": family,
                                     "distance": distance, "returned_own_family": returned})
            if not returned:
                stamp["failures"].append(name)
        stamp["status"] = "failed" if stamp["failures"] or missing else "passed"
    write_json(work / "self_retrieval.json", stamp)
    return stamp


def _recorded(database):
    """The family and distance the build itself recorded for each reference record."""
    return {Path(row["orig_filename"]).stem: (str(row["gcf_id"]), row["membership_value"])
            for row in rows(database, "SELECT b.orig_filename, m.gcf_id, m.membership_value "
                            "FROM gcf_membership m JOIN bgc b ON b.id=m.bgc_id WHERE m.rank=0")}


def _sample(families, limit):
    """Deterministic: one member per family, evenly spaced, so reruns stamp the same records."""
    members = sorted((int(family), sorted(names)[0]) for family, names in families.items() if names)
    step = max(1, len(members) // limit)
    return sorted(name for _, name in members[::step][:limit])


@contextmanager
def query_reference(root, manifest, work, inputs, *, name, ranks=1, executable="bigslice"):
    """Stage a frozen copy of the reference, run one query job, and yield its report database.

    `inputs` maps each staged stem to a source GenBank. The staging directory lives only for the
    duration of the context, so a caller that needs the database afterwards copies it out. Owning
    the engine-version gate here is the point: a second copy of this procedure had already lost it.
    """
    root, work = Path(root).expanduser().resolve(), Path(work).expanduser().resolve()
    work.mkdir(parents=True, exist_ok=True)
    version = work / f"{name}.version.txt"
    execute([executable, "--version"], version)
    if version.read_text(encoding="utf-8").strip() != manifest["engine_version"]:
        raise ValueError("BiG-SLiCE version/HMM setup differs from the reference build.")
    # Deliberately not inside `work`: the engine copies the reference database here and then
    # queries it with random access, and `work` is commonly on a mounted drive where that
    # costs orders of magnitude more than local disk. Only the caller's final copy out of
    # here lands in `work`.
    with TemporaryDirectory(prefix=f"{name}-") as temporary:
        stage = Path(temporary)
        (stage / "engine/result/cache").mkdir(parents=True)
        (stage / "input").mkdir()
        shutil.copyfile(root / "engine/result/data.db", stage / "engine/result/data.db")
        shutil.copyfile(root / "engine/result/cache" / manifest["cache_file"],
                        stage / "engine/result/cache" / manifest["cache_file"])
        for stem, path in sorted(inputs.items()):
            shutil.copyfile(path, stage / "input" / staged_name(stem))
        execute([executable, "--query", stage / "input", "--query_name", name,
                 "--run_id", str(manifest["run_id"]), "--n_ranks", str(ranks), "-t", "1",
                 "--program_db_folder", manifest["hmm_dir"], stage / "engine"],
                work / f"{name}.log")
        report = rows(stage / "engine/reports/reports.db",
                      "SELECT id FROM reports WHERE type='query' AND name=?", (name,))
        if len(report) != 1:
            raise ValueError(f"Expected one completed BiG-SLiCE {name} report.")
        yield stage / f"engine/reports/{report[0]['id']}/data.db"


def _nearest(root, manifest, work, inputs, *, executable):
    """The family and distance BiG-SLiCE returns for each staged reference record."""
    with query_reference(root, manifest, work, inputs, name="self_retrieval",
                         executable=executable) as database:
        names = {row["id"]: unit_id_from(row["orig_filename"])
                 for row in rows(database, "SELECT id, orig_filename FROM bgc")}
        if sorted(names.values()) != sorted(inputs):
            raise ValueError("BiG-SLiCE did not return every self-retrieval record exactly once.")
        hits = rows(database, "SELECT bgc_id, gcf_id, membership_value FROM gcf_membership "
                    "WHERE rank=0 ORDER BY bgc_id")
        nearest = {names[hit["bgc_id"]]: (str(hit["gcf_id"]), hit["membership_value"]) for hit in hits}
    if sorted(nearest) != sorted(inputs):
        raise ValueError("Missing nearest-family results in BiG-SLiCE self-retrieval output.")
    return nearest
