"""Read a finished BiG-SCAPE 2.0 run: which of the collection's loci group together.

BiG-SLiCE measures each locus against a frozen reference and answers "is this like anything
characterised?". It cannot answer "is this like anything else *I* have", because it compares
to centroids rather than to loci. BiG-SCAPE compares every pair, so it answers the second
question, which is the only one that works at collection scale.

It also measures something BiG-SLiCE structurally cannot. Its distance combines a Jaccard
index over domain types, an **Adjacency Index over adjacent domain pairs** -- a synteny term
BiG-SLiCE has no equivalent of -- and a domain sequence similarity that compares residues
*within* each domain rather than just presence. Two loci with identical domain content in a
different gene order are the same locus to BiG-SLiCE and different to BiG-SCAPE, and
rearrangement often does change the product.

The two numbers live in separate namespaces and are never averaged, added or put in one
column. BiG-SLiCE's membership value runs 0-2 on a cosine-like scale against a reference
centroid; BiG-SCAPE's distance runs 0-1 and is pairwise. They are not the same quantity.

Read from the SQLite database rather than the TSVs: the TSVs round every number to two
decimal places, and family ids there are only meaningful once paired with a cutoff and a
bin. The database carries full precision and the parameters the run used.

Two traps, both left as errors rather than worked around. Do not run BiG-SCAPE with `--mix`,
which drops every locus into one all-against-all bin; and family ids are unique only within
one (run, cutoff, bin), so all three are always pinned here. Note also that 2.0 defaults
every class to the `mix` *weight* distribution where 1.x tuned weights per class, so a
cutoff carried over from 1.x work does not mean the same thing.
"""

from pathlib import Path

from .io_utils import require, rows

# BiG-SCAPE 2.0's own tables. A 1.x run has no database at all and an abandoned development
# database has a different shape, so the shape is checked and a mismatch is an error.
REQUIRED_TABLES = ("run", "gbk", "bgc_record", "bgc_record_family", "family", "distance",
                   "edge_params")

RUN_COLUMNS = ("id", "label", "mode", "record_type", "classify", "weights", "cutoffs",
               "alignment_mode", "extend_strategy", "include_singletons")


def read_bigscape(output_dir, *, run_id=None, cutoff=None, bin_label=None):
    """Families and their parameters from one BiG-SCAPE 2.0 run, keyed by GenBank filename.

    The join key is the region GenBank's filename, which is what BiG-SCAPE records and what
    this pipeline already stores per region as `bgc_path`.
    """
    path = _database(output_dir)
    _check(path)
    runs = rows(path, f"SELECT {', '.join(RUN_COLUMNS)} FROM run ORDER BY id")
    if not runs:
        raise ValueError(f"No BiG-SCAPE run recorded in {path}.")
    # A reused database accumulates runs, so the newest is the default and is reported.
    run = _one(runs, run_id, "id", "run_id", path)
    choices = rows(path, "SELECT DISTINCT cutoff, bin_label FROM family WHERE run_id = ? "
                         "ORDER BY cutoff, bin_label", (run["id"],))
    if not choices:
        raise ValueError(f"BiG-SCAPE run {run['id']} in {path} produced no families.")
    chosen = _pick(choices, cutoff, bin_label, path)
    records = rows(path, """
        SELECT gbk.path AS path, bgc_record.record_type AS record_type,
               bgc_record.record_number AS record_number, bgc_record.product AS product,
               bgc_record.contig_edge AS contig_edge, family.id AS family_id
        FROM bgc_record_family
        JOIN bgc_record ON bgc_record.id = bgc_record_family.record_id
        JOIN family ON family.id = bgc_record_family.family_id
        JOIN gbk ON gbk.id = bgc_record.gbk_id
        WHERE family.run_id = ? AND family.cutoff = ? AND family.bin_label = ?
        ORDER BY family.id, gbk.path
    """, (run["id"], chosen["cutoff"], chosen["bin_label"]))
    return {"database": str(path), "run": run, "cutoff": chosen["cutoff"],
            "bin_label": chosen["bin_label"], "available": choices,
            "metric": {"column": "bigscape_distance", "direction": "lower_is_closer",
                       "range": [0, 1], "namespace": "bigscape",
                       "definition": "BiG-SCAPE 2.0 distance: one minus the weighted sum of "
                                     "a Jaccard index over domain types, an Adjacency Index "
                                     "over adjacent domain pairs, and domain sequence "
                                     "similarity. Not comparable with a BiG-SLiCE value."},
            "records": [_record(row) for row in records]}


def _record(row):
    return {"genbank": Path(row["path"]).name, "genbank_stem": Path(row["path"]).stem,
            "record_type": row["record_type"],
            # Declared INTEGER but holds a string for merged protoclusters, e.g. "1_2".
            "record_number": str(row["record_number"]),
            "product": row["product"],
            "contig_edge": None if row["contig_edge"] is None else bool(row["contig_edge"]),
            "family_id": row["family_id"], "family": f"FAM_{row['family_id']:0>5}"}
def families_by_genbank(result):
    """One family label per region GenBank filename, for joining to this pipeline's loci."""
    return {record["genbank"]: record["family"] for record in result["records"]
            if record["record_type"] == "region"}


def _database(output_dir):
    # BiG-SCAPE names the database after the output directory, not after the run label.
    directory = Path(output_dir).expanduser().resolve()
    path = directory / f"{directory.name}.db"
    if not path.is_file():
        raise ValueError(f"No BiG-SCAPE database at {path}.")
    return path


def _check(path):
    """A 1.x run writes no database at all, and an abandoned dev build had a different shape."""
    present = {row["name"] for row in
               rows(path, "SELECT name FROM sqlite_master WHERE type = 'table'")}
    require(present, REQUIRED_TABLES, "BiG-SCAPE 2.0 table(s)", path)


def _one(runs, wanted, key, name, path):
    if wanted is None:
        return runs[-1]
    found = next((row for row in runs if row[key] == wanted), None)
    if found is None:
        raise ValueError(f"No {name} {wanted} in {path}; it holds "
                         f"{', '.join(str(row[key]) for row in runs)}.")
    return found


def _pick(choices, cutoff, bin_label, path):
    """Pin the cutoff and the bin, or say what the run actually offers.

    Never guesses: a family id means nothing without both, so an ambiguous request is an
    error naming the options rather than a silent choice between them.
    """
    found = [row for row in choices
             if (cutoff is None or row["cutoff"] == cutoff)
             and (bin_label is None or row["bin_label"] == bin_label)]
    if len(found) == 1:
        return found[0]
    offered = ", ".join(f"cutoff {row['cutoff']} bin {row['bin_label']}" for row in choices)
    if not found:
        raise ValueError(f"No families at that cutoff and bin in {path}. It offers: {offered}.")
    raise ValueError(f"Several cutoff and bin combinations match; name one. {path} offers: "
                     f"{offered}.")
