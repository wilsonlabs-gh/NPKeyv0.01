"""Shared file integrity, atomic JSON, number checks, read retries and command I/O."""

from contextlib import closing
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import subprocess
import time
import requests


def checksum(path):
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def digest(payload):
    """A stable content digest of anything JSON-serialisable.

    `sort_keys` always, so a payload containing a dict hashes the same however that dict was
    built. Several identifiers in this package are these digests, so the argument is the
    identity being claimed and nothing incidental may be added to it.
    """
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def finite_number(value, *, minimum=None, maximum=None):
    """A real finite number, optionally within bounds.

    `bool` is rejected explicitly because it is a subclass of `int`, so `True` otherwise
    passes every numeric check and reaches a command line or a stored threshold as "True".
    """
    if not isinstance(value, (int, float)) or isinstance(value, bool) \
            or not math.isfinite(value):
        return False
    if minimum is not None and value < minimum:
        return False
    return maximum is None or value <= maximum


def whole_number(value, *, minimum=0):
    """A counting number. `bool` is rejected for the same reason as above."""
    return isinstance(value, int) and not isinstance(value, bool) and value >= minimum


def ratio(part, whole):
    """A reported fraction, or None when there is nothing to divide by.

    One definition of the rounding, because several reports quote these side by side and a
    change in one place must not make them disagree.
    """
    return None if not whole else round(part / whole, 6)


def require(present, needed, what, where):
    """Fail naming what is missing *and* what was actually found.

    External tools change their output between versions, so "missing the Phylogeny column"
    is a dead end and "missing Phylogeny; it has Core_gene, Duplication, …" is a diagnosis.
    """
    missing = sorted(set(needed) - set(present))
    if missing:
        raise ValueError(f"{where} is missing {what}: {', '.join(missing)}. "
                         f"It has: {', '.join(sorted(present))}.")


def write_json(path, data):
    path = Path(path)
    temporary = path.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2)
        handle.write("\n")
    temporary.replace(path)


def record_issue(evidence, issue, detail=None):
    """Report a run condition a reviewer must see. Falsy detail clears it; repeat calls match."""
    issues = [row for row in evidence.get("issues") or [] if row.get("issue") != issue]
    if detail:
        issues.append({"issue": issue, **detail})
    evidence["issues"] = sorted(issues, key=lambda row: row["issue"])
    return evidence


def get(url):
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=120)
            response.raise_for_status()
            return response
        except (requests.ConnectionError, requests.Timeout, requests.HTTPError,
                requests.exceptions.ChunkedEncodingError) as exc:
            if isinstance(exc, requests.HTTPError):
                if exc.response.status_code not in {408, 429, 500, 502, 503, 504}:
                    raise
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def rows(path, sql, parameters=()):
    uri = Path(path).expanduser().resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as db:
        db.row_factory = sqlite3.Row
        return [dict(row) for row in db.execute(sql, parameters)]


def execute(command, log):
    with Path(log).open("w", encoding="utf-8") as handle:
        subprocess.run([str(arg) for arg in command], check=True, stdin=subprocess.DEVNULL,
                       stdout=handle, stderr=subprocess.STDOUT)
