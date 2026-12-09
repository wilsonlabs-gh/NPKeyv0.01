"""Commands for the shared NPKey project database."""

import argparse
import json
from pathlib import Path

from .project_store import (ARTIFACT_KINDS, EVIDENCE_STRENGTHS, FINDING_KINDS, FINDING_RESULTS,
                            isolate_history, register_artifact, register_finding)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database")
    commands = parser.add_subparsers(dest="command", required=True)
    artifact = commands.add_parser("register-artifact", help="Link an observation file to a stable isolate ID.")
    artifact.add_argument("isolate_id")
    artifact.add_argument("sample_id")
    artifact.add_argument("kind", choices=ARTIFACT_KINDS)
    artifact.add_argument("path")
    artifact.add_argument("--metadata", type=Path, help="JSON file containing conditions or other sample metadata.")
    finding = commands.add_parser("register-finding",
                                  help="Attach a result or prediction to one locus of one assembly.")
    finding.add_argument("isolate_id")
    finding.add_argument("genome_sha256", help="The assembly's SHA-256, as recorded for the run.")
    finding.add_argument("locus_id", help="The locus_id column of that run's summary.csv.")
    finding.add_argument("kind", choices=FINDING_KINDS)
    finding.add_argument("evidence", choices=EVIDENCE_STRENGTHS)
    finding.add_argument("result", choices=FINDING_RESULTS)
    finding.add_argument("source", help="Spectrum or feature ID, file, accession, or model version.")
    finding.add_argument("--sample-id", help="Required for a measured finding: the sample measured.")
    finding.add_argument("--metadata", type=Path, help="JSON file containing conditions or other detail.")
    history = commands.add_parser("isolate-history", help="Show genome versions and paired files for an isolate.")
    history.add_argument("isolate_id")
    args = parser.parse_args()
    metadata = json.loads(args.metadata.read_text(encoding="utf-8")) \
        if getattr(args, "metadata", None) else None
    if args.command == "register-artifact":
        result = {"sha256": register_artifact(args.database, args.isolate_id, args.sample_id, args.kind,
                                              args.path, metadata=metadata)}
    elif args.command == "register-finding":
        result = {"finding_id": register_finding(
            args.database, args.isolate_id, args.genome_sha256, args.locus_id, args.kind,
            args.evidence, args.result, args.source, sample_id=args.sample_id, detail=metadata)}
    else:
        result = isolate_history(args.database, args.isolate_id)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
