# Running NPKey in Google Colab

This guide runs the project from a Colab notebook. It uses separate Python
environments because NPKey requires Python 3.12+, while the pinned BiG-SLiCE
installation uses Python 3.11. The reference build and genome run may take a
long time; Colab does not guarantee that a session will stay connected.

## What you need to provide

Before starting, have these files ready in Google Drive:

1. **Your genome:** one annotated GenBank file (`.gb`, `.gbk` or `.gbff`) with
   CDS features. Raw FASTA is not accepted. Include all genome records,
   including plasmids. See [QCinput.md](QCinput.md).
2. **The processed MIBiG GenBank archive:** the official antiSMASH-processed
   archive for the MIBiG release you intend to use, for example
   `mibig_antismash_4.0_gbk_as8b1.tar.bz2`. This is the data BiG-SLiCE uses to
   build the reference families. The JSON archive alone cannot replace it.
3. **The matching MIBiG JSON archive:** for example `mibig_json_4.0.tar.gz`.
   NPKey uses this for compound metadata after GCF assignment.

The project [README](README.md#prepare-the-reference-once) specifies the
reference inputs and links to the official archives. For MIBiG 4.0, the
[antiSMASH-processed GenBank archive](https://dl.secondarymetabolites.org/mibig/mibig_antismash_4.0_gbk_as8b1.tar.bz2)
and [JSON archive](https://dl.secondarymetabolites.org/mibig/mibig_json_4.0.tar.gz)
are available from the MIBiG download server. Use archives from the same
release. Put them and your genome in a folder such as `MyDrive/NPKey/`; the
notebook cells below assume those example names and paths. If you already have
antiSMASH 8 results, you can optionally supply their extracted results
directory instead of submitting the genome to antiSMASH.

You also need access to the GitHub repository. The repository is private, so
the public, unauthenticated `git clone` example below will not work for you.
Use the private-repository steps in Cell 1 instead.

## Notebook cells

Run setup cells 1–5, then **5.1**, then 6 and optionally 6.1, then **6.2**, then choose
one run cell in section 7. Change the paths in Cell 3 to match the files you put in
Drive. Use a checkout that contains the same version of NPKey as this guide.

### Testing a run, in order

If you are checking that the pipeline works rather than doing production work, these are
the cells that tell you, and they are the ones to run first on a new machine or after a
change. None of them alters anything.

| Cell | When | What it tells you |
| --- | --- | --- |
| **5.1** | before the reference build | Both environments work, BiG-SLiCE responds, the antiSMASH service is reachable, and the test suite passes. Catches in a minute what would otherwise surface hours into Cell 6. |
| **6.2** | after the build | How many families the reference holds, whether it can retrieve its own records, whether it is calibrated, and whether the whole MIBiG archive was read. |
| **7.3** | after the run | Locates the output. Every cell after this reuses it. |
| **7.4** | after 7.3 | Everything the run flagged, what the accept/reject rested on, and whether the genome left the machine. **Read this before believing any number.** |
| **7.5** | after 7.3 | One line per cluster: distance next to the domain count it was computed from. |
| **7.6** | after 7.3 | The chemistry calls, and how each was obtained. |
| **7.7** | after 7.3 | Everything antiSMASH actually returned, including modules NPKey does not yet read. **Keep this output.** |
| **7.8** | after 7.3 | Whether the cluster coordinates and distance profiles were stored. |
| **7.9** | if anything failed | The exact files to send. |
| **7.10** | after 7.3 | **The shortlist: which clusters say anything, and one sentence each. Start here.** |
| **10** | after several genomes | The whole collection at once: how much recurs, what is broken, every predicted mass. |
| **11** | optional | Add ARTS (what a cluster might attack) and BiG-SCAPE (which of your own clusters group together). |

A first run on a new genome will normally report `uncalibrated` for every cluster and
raise `reference_not_calibrated`. That is the expected state before Cell 6.1 has been run —
the distances are real and the run is not broken. Until a reference is calibrated the
distance names no family: every cluster reads `unassigned`, and its nearest family and
distance are reported beside it. Read those together with KnownClusterBlast. On
B. subtilis 168 all nine documented clusters fell outside the uncalibrated cutoff while the
nearest family was the right one for seven of them, which is why the cutoff no longer
decides. Passing `cutoff=` to `run_genome(...)` takes that decision yourself.

### 1. Get the project

For this private repository, create a GitHub fine-grained personal access token
with **read-only Contents access** to this repository. If your organization
requires it, have the token approved/authorized for organization SSO. In
Colab, open the **Secrets** panel (key icon), add a secret named
`GITHUB_TOKEN`, set its value to the token, and allow this notebook to access
it. Do not paste the token into a code cell or print it.

```python
import os
import subprocess
from pathlib import Path
from google.colab import userdata

repo_url = "https://github.com/Jaedki/jago_wilson_test_pad.git"
repo_dir = Path("/content/NPKeyv0.01")
token = userdata.get("GITHUB_TOKEN")
if not token:
    raise RuntimeError("Add the GITHUB_TOKEN secret in Colab and grant this notebook access.")

# Git asks this temporary helper for credentials; the token is not in the clone URL or cell output.
askpass = Path("/content/git-askpass.sh")
askpass.write_text(
    '#!/bin/sh\ncase "$1" in\n'
    '  *Username*) printf "%s\\n" "x-access-token" ;;\n'
    '  *) printf "%s\\n" "$GITHUB_TOKEN" ;;\nesac\n',
    encoding="utf-8",
)
askpass.chmod(0o700)
git_env = os.environ.copy()
git_env["GITHUB_TOKEN"] = token
git_env["GIT_ASKPASS"] = str(askpass)
git_env["GIT_TERMINAL_PROMPT"] = "0"
subprocess.run(
    ["git", "clone", repo_url, str(repo_dir)],
    env=git_env,
    check=True,
)
del token, git_env
```

If Colab says the destination already exists, use a fresh runtime or remove
that specific clone directory before rerunning Cell 1. If your organization
does not permit a fine-grained token, ask its administrator for the approved
read-only access method; do not put credentials in the notebook or clone URL.

### 2. Mount Google Drive

Approve Colab's Drive access prompt. The reference and run directories below
are placed on Drive so they survive a runtime reset.

```python
from google.colab import drive
drive.mount("/content/drive")
```

### 3. Set and check your paths

Replace the example paths and filenames with the actual locations in your
Drive. The `.tar.bz2` MIBiG GenBank archive and `.tar.gz` JSON archive are
compressed archives; do not extract them for NPKey.

```python
from pathlib import Path

REPO = Path("/content/NPKeyv0.01")
DATA = Path("/content/drive/MyDrive/NPKey")  # change if your Drive folder differs

GENOME = DATA / "genome.gbk"  # change to your annotated GenBank filename
MIBIG_GBK = DATA / "mibig_antismash_4.0_gbk_as8b1.tar.bz2"
MIBIG_JSON = DATA / "mibig_json_4.0.tar.gz"

REFERENCE = DATA / "reference_mibig4"
RUN_DIR = DATA / "runs" / "genome1"  # choose a distinct folder for each genome

for label, path in [
    ("project", REPO),
    ("genome", GENOME),
    ("processed MIBiG GenBank archive", MIBIG_GBK),
    ("MIBiG JSON archive", MIBIG_JSON),
]:
    print(f"{label}: {path} (exists: {path.exists()})")

for path in (GENOME, MIBIG_GBK, MIBIG_JSON):
    if not path.is_file():
        raise FileNotFoundError(f"Upload or copy this file to Drive, then update its path: {path}")
    print(f"{path.name}: {path.stat().st_size / (1024**3):.2f} GiB")
```

Check that the `processed MIBiG GenBank archive` is the official
antiSMASH-processed GenBank release, not just a JSON archive or a raw GenBank
export. If in doubt, confirm the archive source and release with the
consultants before starting a potentially long build.

### 4. Install the two isolated environments

This installs the pinned project dependencies in a Python 3.12 environment
and BiG-SLiCE in a separate Python 3.11 environment. It avoids allowing
BiG-SLiCE's older Biopython dependency to replace the project's dependencies.

```python
!python -m pip install -q uv
!uv python install 3.12
!uv python install 3.11
!uv venv --python 3.12 /content/npkey-pipeline
!uv venv --python 3.11 /content/npkey-bigslice
!uv pip install --python /content/npkey-pipeline/bin/python -r /content/NPKeyv0.01/requirements.txt
!uv pip install --python /content/npkey-bigslice/bin/python -r /content/NPKeyv0.01/requirements-bigslice.txt
```

If installation fails, save the full error output for the consultants rather
than substituting newer package versions without checking compatibility.

### 5. Download BiG-SLiCE's HMM database

The HMM database is separate from the MIBiG archives and is downloaded by
BiG-SLiCE's installed helper. This can take time and requires internet access.

```python
import subprocess
from pathlib import Path

BIGSLICE_ENV = Path("/content/npkey-bigslice")
BIGSLICE = BIGSLICE_ENV / "bin" / "bigslice"
PIPELINE_PY = Path("/content/npkey-pipeline/bin/python")

subprocess.run(
    [str(BIGSLICE_ENV / "bin" / "download_bigslice_hmmdb")],
    check=True,
)

hmm_dirs = list(BIGSLICE_ENV.rglob("bigslice-models"))
if len(hmm_dirs) != 1:
    raise RuntimeError(f"Expected one BiG-SLiCE HMM database; found: {hmm_dirs}")
HMM_DIR = hmm_dirs[0]
print("BiG-SLiCE:", BIGSLICE)
print("HMM database:", HMM_DIR)
```

### 5.1. Check the install before the long build

Run this before Cell 6. The reference build takes hours; everything this cell checks
takes under a minute, and each failure here would only surface later as a confusing
error part-way through the build.

```python
import subprocess
import urllib.request

print("=== interpreters ===")
subprocess.run([str(PIPELINE_PY), "--version"], check=True)
subprocess.run([str(BIGSLICE), "--version"], check=True)

print("\n=== HMM database ===")
models = sorted(p.name for p in HMM_DIR.iterdir())
print(f"{HMM_DIR}: {len(models)} entries")
print(models[:8], "..." if len(models) > 8 else "")

print("\n=== antiSMASH web service ===")
# Only needed if you let NPKey submit the genome. Skip the result if you use Cell 7.2.
try:
    with urllib.request.urlopen("https://antismash.secondarymetabolites.org", timeout=30) as reply:
        print("reachable, HTTP", reply.status)
except Exception as problem:
    print("not reachable:", problem, "— use Cell 7.2 with your own antiSMASH results")

print("\n=== test suite ===")
subprocess.run([str(PIPELINE_PY), "-m", "unittest", "discover", "-s", "tests"],
               cwd=str(REPO), check=True)
```

The test suite needs no reference, no genome and no network: it should finish in under a
minute and report **OK**. If it reports failures, the checkout or the environment is
wrong and nothing below will be trustworthy — send the full output to the consultants
rather than continuing. A `bigslice --version` that errors means Cell 4 did not complete.

### 6. Build the MIBiG reference

This is a one-time build for the selected MIBiG archive and settings. It can
take a long time and use substantial memory, CPU and disk. Keep the same
`REFERENCE` path if you rerun after an interruption: NPKey asks BiG-SLiCE to
resume an existing build and reuses a completed reference.

Check the runtime's currently available resources before starting:

```python
!df -h /content
!free -h
```

```python
import subprocess

reference_code = f"""
import sys
sys.path.insert(0, {str(REPO)!r})
from npkey.gcf_reference import prepare_reference
prepare_reference(
    {str(MIBIG_GBK)!r},
    {str(REFERENCE)!r},
    {str(HMM_DIR)!r},
    executable={str(BIGSLICE)!r},
    threshold=0.4,
)
print("Reference build complete.")
"""

subprocess.run(
    [str(PIPELINE_PY), "-c", reference_code],
    cwd=str(REPO),
    check=True,
)
```

Do not delete or rename `REFERENCE` between an interrupted build and its
retry. If BiG-SLiCE fails, inspect the `build.log` file inside the `REFERENCE`
folder and save its output for the consultants.

While it builds, the reference also queries a sample of its own records back and records
whether each returned its own family at near zero. This never stops the build or a run:
every run simply reports the status and flags `reference_self_retrieval_unverified` when
it did not pass. If it says `failed`, the distances are suspect — send the consultants
`REFERENCE/self_retrieval/self_retrieval.json` with `build.log` — but runs still work. A
reference built before this check existed is not rebuilt: rerun Cell 6 against the same
`REFERENCE` path and it queries the existing engine to add the stamp.

### 6.1. Measure retrieval before trusting the cutoff (optional, recommended once)

The default cutoff is BiG-SLiCE's own reference-clustering threshold, applied to a
different comparison. This cell measures recall@1 and the distance distributions for
known-correct, self and known-unrelated pairs, and can record the measured floor and
noise floor in `reference.json`. Without it every accept or reject is reported
`uncalibrated`, which is honest rather than broken — runs work either way.

Put one folder per genome under `GENOMES`, named however you like, each holding
`genome.gbk` and an `antismash/` folder of saved antiSMASH 8 results. Expected clusters
come from the organism each genome records matched against the organism each MIBiG entry
records, so no list of strains is kept in the repo.

Use genomes whose clusters MIBiG already documents, and include **both big and small cluster
types** — some NRPS or PKS, and some RiPP. The distance is calculated from how many
recognisable enzyme parts a cluster has: a big NRPS cluster has dozens, so its distance rests
on plenty of evidence, while a RiPP cluster is tiny and the same number rests on almost
nothing. One noise floor measured across both would be too strict for the big ones and too
loose for the small ones, which is why they are measured separately.

```python
import subprocess

GENOMES = DATA / "genomes"

subprocess.run(
    [str(PIPELINE_PY), "-m", "npkey.calibration", "measure",
     str(REFERENCE), str(DATA / "runs" / "calibration"),
     "--results-root", str(GENOMES), "--metadata", str(MIBIG_JSON),
     "--executable", str(BIGSLICE), "--write-calibration"],
    cwd=str(REPO),
    check=True,
)
```

Drop `--write-calibration` to read the report without changing the reference. The report
is written to `runs/calibration/calibration_report.json`.

It also measures `minimum_domain_features`: the lowest number of biosynthetic domain hits at
which known-correct and known-unrelated distances were still separable. Below that count a unit
is reported `uncalibrated` rather than accepted or rejected, because a distance over a sparse
vector is unstable. That is measured as a count rather than taken from a class name, since the
sparse vector is the actual cause and the class name only a proxy for it.

### 6.2. Read the reference before using it

Run this once after Cell 6, and again after 6.1 if you ran it. It reads the reference's own
record and prints what the rest of the notebook will rely on. Nothing here can fail a run —
it tells you in advance what the run will report.

```python
import json

model = json.loads((REFERENCE / "reference.json").read_text())

print("MIBiG release:  ", model.get("mibig_release"))
print("families:       ", len(model.get("families", {})))
print("build threshold:", model.get("threshold"))
print("engine version: ", model.get("engine_version"))

stamp = model.get("self_retrieval") or {}
print("\nself-retrieval: ", stamp.get("status", "never run"))
if stamp.get("failures"):
    print("  records that did not return their own family:", stamp["failures"])

calibration = model.get("calibration")
if calibration:
    print("\ncalibrated:     yes")
    print("  cutoff (floor):        ", calibration.get("floor"))
    print("  noise floor:           ", calibration.get("noise_floor"))
    print("  separable:             ", calibration.get("separable"))
    print("  minimum_domain_features:", calibration.get("minimum_domain_features"))
    print("  comparison unit:       ", calibration.get("comparison_unit"))
else:
    print("\ncalibrated:     NO — every accept/reject will be reported 'uncalibrated'")
    print("  run Cell 6.1 to measure it. Runs work either way; the distances are real.")

print("\n=== coverage of the MIBiG archive ===")
print("records with a family:  ", model.get("family_member_record_count"))
print("parsed without a family:", len(model.get("parsed_without_family") or []))
excluded = model.get("excluded_records") or []
print("excluded:               ", len(excluded), excluded[:5])
print("dropped fraction:       ", model.get("dropped_record_fraction"))
```

`families` should be in the thousands for MIBiG 4.0. A large `excluded` count or a
`dropped_record_fraction` well above zero means the archive was not fully read — send this
output with `REFERENCE/build.log` rather than proceeding, because every distance is measured
against whatever did get in.

### 7. Run a genome

Run **7.1**, optionally **7.2** if you already have antiSMASH results, then
choose **one** of **7A**, **7B**, or **7C**. Use a different `RUN_DIR` for
each genome. For a new genome in the same notebook, update Cell 3 and rerun
7.1 to reset the input options.

#### 7.1. Set up the run cell

```python
import json
import subprocess

PROJECT_DB = DATA / "project.sqlite"  # keep the same path across isolates
ISOLATE_ID = "ISO-001"  # change this for 7B, 7C or section 8
SAVED_RESULTS = None
PRIVATE_GENOME = False

def run_genome(**options):
    config = {
        "source": str(GENOME),
        "output_dir": str(RUN_DIR),
        "reference_dir": str(REFERENCE),
        "mibig_metadata": str(MIBIG_JSON),
        "executable": str(BIGSLICE),
        "saved_results": str(SAVED_RESULTS) if SAVED_RESULTS is not None else None,
        "private_genome": PRIVATE_GENOME,
        **options,
    }
    run_code = """
import json
import sys
from main import run

print(json.dumps(run(**json.loads(sys.argv[1])), indent=2))
"""
    subprocess.run(
        [str(PIPELINE_PY), "-c", run_code, json.dumps(config)],
        cwd=str(REPO),
        check=True,
    )
```

#### 7.2. Use saved antiSMASH results if available

Skip this cell to let NPKey submit the genome to the antiSMASH web service.
For a genome that should stay private, run this cell using the matching
extracted antiSMASH 8 results from your own environment. The directory
must contain the results JSON and region GenBank files.

```python
SAVED_RESULTS = DATA / "antismash_results"  # change to the extracted results directory
PRIVATE_GENOME = True
if not SAVED_RESULTS.is_dir():
    raise FileNotFoundError(SAVED_RESULTS)
```

#### 7A. Routine genome

Mine BGCs and compare them to the known MIBiG-derived families.

```python
run_genome()
```

#### 7B. Search your private collection without adding BGCs

Mine and compare to known families, search BGCs from earlier private
isolates, and register the genome under `ISOLATE_ID` for paired data.

```python
run_genome(project_db=str(PROJECT_DB), isolate_id=ISOLATE_ID)
```

#### 7C. Add this isolate's BGCs to the private collection

Do everything in 7B and index this isolate's BGCs for later searches.
Use the same isolate ID if you later register more data from this isolate.

```python
run_genome(project_db=str(PROJECT_DB), isolate_id=ISOLATE_ID, add_to_collection=True)
```

The output gives the paths to `summary.csv`, `evidence.json` and
`ledger.sqlite` under the run folder on Drive. The default GCF cutoff is the
reference's calibrated floor if cell 6.1 recorded one, otherwise the reference
threshold (`0.4` here). If an antiSMASH submission is still
running after an hour, rerun your chosen cell with the same `RUN_DIR` to
resume the job.

In `summary.csv` the metric columns state their direction, because the row mixes metrics
that disagree about which way is better: `gcf_distance_lower_is_closer` (0–2),
`knownclusterblast_similarity_higher_is_closer` (0–100) and
`private_sequence_similarity_higher_is_closer` (0–1). `gcf_decision` says what the
distance supports: `within_cutoff`, `outside_cutoff`, `uncalibrated`,
`no_usable_nearest_family` or `no_features`. `uncalibrated` means either that cell 6.1 has not
been run for this reference, so the accept/reject is advisory, or that this unit hit fewer
domains than the calibration found distances separable at. `no_usable_nearest_family`
means the nearest hit sits inside the measured noise range, so the nearest-family
columns are left blank; the raw values stay in `evidence.json`.

`domain_features` counts the biosynthetic domain HMMs hit in that unit. Every distance is
computed from these, so read the distance against the count: a modular NRPS or PKS hits
tens of domains and its distance is stable, while a lanthipeptide or terpene may hit only
a handful and two unrelated ones can land close together by chance. A low count means a
distance worth less than its decimal places suggest.

The chemistry columns are what usually separates a rediscovery from an analog, because that
is rarely the distance: `substrate_calls` gives each call as `gene:domain=substrate`,
`annotated_gene_functions` the gene functions antiSMASH annotated, and `nrps_pks_polymer`
and `nrps_pks_smiles` the predicted scaffold. `chemistry_evidence` counts how those values
were obtained — `unknown`, `characterised_homolog` (KnownClusterBlast pairs that gene with a
characterised MIBiG cluster gene) or `model_call`. `evidence.json` keeps the same calls one
fact per gene under `region.annotations.chemistry`.

The count is the length of a vector the run keeps whole, because that vector is the space the
distance was computed in. Per comparison unit, `ledger.sqlite`'s `unit_domains` table has one
row per domain HMM hit, named from the reference's own `hmm` table, and its `gcf_matches` table
carries the distance to each of the ten nearest families (`ranks`, raised from three; each rank
is one more row per unit, not more compute). `evidence.json` keeps the same vector as
`domain_vector`. That answers collection-level questions later — which cluster is farthest from
anything documented, which isolates carry near-duplicates — without re-running the genome. The
engine stops at coordinates and distances: a 2-D plot of this space would invent neighbourhoods
that are not in the data, so plot it outside NPKey if you plot it at all.

In `ledger.sqlite` the `regions` table carries `decision`, `nearest_gcf_id`, `distance`
and `domain_features` beside `gcf_id`, and each row in `region_bgcs` is labelled
`assigned_family` or `nearest_family`. An unassigned region whose nearest family is still
in measurable range keeps that family's documented chemistry, marked as a neighbour
rather than an assignment, so you can see what a cluster resembles before the reference
is calibrated.

Add `unit="candidate_cluster"` to `run_genome(...)` to let candidate clusters rather than
whole regions drive each region's flag. Either way both granularities are queried and the
per-candidate results are kept in `evidence.json`.

#### 7.3. Find what the run wrote

Run this first after 7A, 7B or 7C. Every cell below reuses `evidence` and `summary`, and
these all run in Colab's own Python — no subprocess, nothing to install.

```python
import csv
import json

results = sorted((RUN_DIR / "results").glob("*/evidence.json"), key=lambda p: p.stat().st_mtime)
if not results:
    raise FileNotFoundError(f"No completed run under {RUN_DIR / 'results'}")
latest = results[-1]
evidence = json.loads(latest.read_text())
summary = list(csv.DictReader((latest.parent / "summary.csv").open(newline="", encoding="utf-8")))

print("run folder:", latest.parent)
print("regions:   ", len(evidence["regions"]), "| summary rows:", len(summary))
```

#### 7.4. Read the run's own report of its condition

This is the cell to read before believing any number. `issues` is NPKey's channel for
anything a reviewer must see; an empty list means the run found nothing to flag.

```python
print("=== issues raised ===")
for issue in evidence["issues"] or []:
    print(f"\n* {issue['issue']}")
    for key, value in issue.items():
        if key != "issue":
            print(f"    {key}: {value}")
if not evidence["issues"]:
    print("none")

gcf = evidence["provenance"]["gcf"]
print("\n=== what the assignment rested on ===")
print("calibration:    ", gcf["calibration_status"])
print("self-retrieval: ", gcf["self_retrieval_status"])
print("cutoff used:    ", gcf["cutoff"])
print("comparison unit:", gcf["comparison_unit"], "| ranks kept:", gcf["ranks"])

print("\n=== data handling ===")
provenance = evidence["provenance"]
print("private_genome:          ", provenance.get("private_genome"))
print("genome_left_this_machine:", provenance.get("genome_left_this_machine"))
print("antiSMASH job id:        ", provenance.get("job_id") or "none (saved results used)")
```

`genome_left_this_machine` should be `False` for any genome you ran with Cell 7.2. If it is
`True` while `private_genome` is `True`, stop and tell the consultants — that combination
should be impossible.

#### 7.5. Read the clusters

One line per cluster, with the distance next to the count of biosynthetic domains it was
computed from, so you can see which distances are worth their decimal places.

```python
columns = ["region_id", "region_number", "gcf_status", "gcf_decision",
           "gcf_distance_lower_is_closer", "domain_features", "nearest_mibig_accessions",
           "knownclusterblast_accession", "knownclusterblast_similarity_higher_is_closer"]

print(f"{'#':>3} {'status':<11} {'decision':<26} {'dist':>6} {'doms':>5}  nearest / knownclusterblast")
for row in summary:
    print(f"{row['region_number'] or '?':>3} {row['gcf_status']:<11} {row['gcf_decision']:<26} "
          f"{(row['gcf_distance_lower_is_closer'] or '-'):>6} {(row['domain_features'] or '-'):>5}  "
          f"{row['nearest_mibig_accessions'] or '-'} / {row['knownclusterblast_accession'] or '-'}"
          f" ({row['knownclusterblast_similarity_higher_is_closer'] or '-'})")

from collections import Counter
print("\ndecisions:", dict(Counter(row["gcf_decision"] for row in summary)))
counts = [int(row["domain_features"]) for row in summary if row["domain_features"]]
if counts:
    print(f"domain counts: min {min(counts)}, median {sorted(counts)[len(counts)//2]}, max {max(counts)}")
    print("clusters with fewer than 10 domains (distances least reliable):",
          sum(1 for count in counts if count < 10), "of", len(counts))
```

Compare the two similarity columns against each other. KnownClusterBlast compares gene
content and BiG-SLiCE counts domains, so where they disagree sharply on the same cluster,
that cluster is worth looking at by hand — especially if it has few domains.

#### 7.6. Read the chemistry

```python
for row in summary:
    facts = [row["substrate_calls"], row["nrps_pks_polymer"], row["nrps_pks_smiles"]]
    if not any(facts) and not row["annotated_gene_functions"]:
        continue
    print(f"\n--- region {row['region_number']} ---")
    for label in ("substrate_calls", "nrps_pks_polymer", "nrps_pks_smiles",
                  "annotated_gene_functions", "chemistry_evidence"):
        if row[label]:
            print(f"  {label}: {row[label]}")

print("\n=== per-fact detail from evidence.json ===")
for region in evidence["regions"]:
    chemistry = region.get("annotations", {}).get("chemistry") or []
    if chemistry:
        print(f"\nregion {region.get('region_number')}: {len(chemistry)} facts")
        for fact in chemistry[:6]:
            print(f"  {fact['kind']:<14} {fact.get('gene') or '-':<18} "
                  f"{fact.get('label') or '-':<22} [{fact['evidence']}]")
```

If every fact says `model_call` and none says `characterised_homolog`, the pairing shape
NPKey expects from KnownClusterBlast is not what antiSMASH 8 actually returns. That weakens
the evidence marks without breaking anything — report it and Cell 7.7 will show the real shape.

#### 7.7. See everything antiSMASH actually returned

**Run this and keep the output.** NPKey currently reads two of antiSMASH's analysis modules
and ignores the rest, and this cell is how we find out what is in there — predicted RiPP and
terpene product masses in particular, which can be searched directly in your own LC-MS data.

```python
def antismash_json(path):
    """antiSMASH's results file, identified the same way NPKey identifies it."""
    try:
        data = json.loads(path.read_text())
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) and "records" in data and "version" in data else None

# The run records where it read the results; fall back to searching if they have since moved.
recorded = Path(evidence["provenance"]["result_json"])
raw = antismash_json(recorded)
if raw is None:
    for candidate in [*Path(evidence["provenance"]["results_dir"]).rglob("*.json"),
                      *RUN_DIR.rglob("*.json")]:
        raw = antismash_json(candidate)
        if raw is not None:
            print("using", candidate, "\n")
            break
    else:
        raise FileNotFoundError(f"antiSMASH results JSON not found; it was at {recorded}")

print("antiSMASH", raw.get("version"), "| schema", raw.get("schema"),
      "| records:", len(raw["records"]))

print("\n=== modules present, per record ===")
for record in raw["records"]:
    modules = record.get("modules") or {}
    print(f"\n{record.get('id')}: {len(modules)} modules")
    for name in sorted(modules):
        payload = modules[name]
        shape = sorted(payload)[:6] if isinstance(payload, dict) else type(payload).__name__
        print(f"  {name}")
        print(f"      keys: {shape}")

print("\n=== anything that looks like a predicted mass or peptide ===")
import re
pattern = re.compile(r"mass|weight|core|peptide|leader|monoisotopic", re.I)
for record in raw["records"]:
    for name, payload in (record.get("modules") or {}).items():
        if isinstance(payload, dict):
            hits = [key for key in payload if pattern.search(key)]
            if hits:
                print(f"{name}: {hits}")
```

#### 7.8. Check the coordinates were kept

```python
from contextlib import closing
import sqlite3

with closing(sqlite3.connect(RUN_DIR / "ledger.sqlite")) as db:
    db.row_factory = sqlite3.Row
    print("units with a stored vector:",
          db.execute("SELECT count(DISTINCT unit_id) FROM unit_domains").fetchone()[0])
    print("distance profile rows:    ",
          db.execute("SELECT count(*) FROM gcf_matches").fetchone()[0])

    print("\n=== strongest domains for one unit ===")
    for row in db.execute("""SELECT unit_id, hmm_id, domain, value FROM unit_domains
                             WHERE unit_id=(SELECT unit_id FROM unit_domains LIMIT 1)
                             ORDER BY value DESC LIMIT 8"""):
        name = row["domain"] or f"(unnamed hmm {row['hmm_id']})"
        print(f"  {name}: {row['value']}")

    print("\n=== nearest families, by region ===")
    for row in db.execute("""SELECT unit_id, rank, gcf_id, distance FROM gcf_matches
                             WHERE scope='region' ORDER BY unit_id, rank LIMIT 20"""):
        print(f"  {row['unit_id'][:12]}... rank {row['rank']:>2}  "
              f"family {row['gcf_id']:>6}  {row['distance']:.4f}")
```

If `domain` is empty on every row, the reference's `hmm` table columns are not what NPKey
expects; the run records `reference_hmm_names_unavailable` in Cell 7.4 and keeps the numeric
ids, so the vectors are still usable.

#### 7.9. If something failed, collect this

```python
print("Send these to the consultants:\n")
for label, path in [
    ("run evidence", latest),
    ("run summary", latest.parent / "summary.csv"),
    ("reference record", REFERENCE / "reference.json"),
    ("reference build log", REFERENCE / "build.log"),
    ("self-retrieval", REFERENCE / "self_retrieval" / "self_retrieval.json"),
]:
    print(f"  {'OK ' if path.exists() else '-- '} {label}: {path}")

print("\nBiG-SLiCE query logs:")
for log in sorted(RUN_DIR.rglob("*.log")):
    print(f"  {log} ({log.stat().st_size} bytes)")
```

Do not paste a genome or a full `evidence.json` into a chat window — they are large and
`evidence.json` contains your sequence checksums and file paths. Share the files.

#### 7.10. The shortlist: which clusters say anything

Run 7.3 first. Most clusters in most genomes have no characterised relative, no documented
chemistry and a large distance — so most of `summary.csv` says the same uninformative thing.
This cell shows only the clusters something is true of, with the reason, and the one-sentence
readout for every cluster so you can see what was filtered out and why.

```python
shortlist_path = latest.parent / "shortlist.csv"
shortlist = list(csv.DictReader(shortlist_path.open(newline="", encoding="utf-8")))

print(f"{len(shortlist)} of {len(summary)} clusters have something to say\n")
for row in shortlist:
    print(f"[{row['reasons']}]")
    print(f"  {row['readout']}\n")

print("--- every cluster, filtered or not ---")
for row in summary:
    mark = "*" if row["shortlist_reasons"] else " "
    print(f"{mark} {row['readout']}")
```

An empty shortlist is a normal, informative result: it means nothing in this genome has a
characterised relative the distance missed, no RiPP produced a searchable mass, and (if you
have not run ARTS) there is no target hypothesis to report. The `*` marks which rows made it.

What the reasons mean:

| Reason | What to do with it |
| --- | --- |
| `characterised_relative_missed_by_the_distance` | A known cluster is a close match while the distance says distant. Look it up — this is a relative, not novelty. |
| `candidate_mass_to_search` | A RiPP with predicted masses. The only output you can take straight to a mass spectrometer. |
| `target_hypothesis` | A duplicated housekeeping gene inside the cluster suggests what the product attacks. Needs Cell 11. |
| `likely_already_known` | Both measures agree it is close to something characterised. Confirm it, do not chase it. |

### 8. Attach spectra, transcriptomics or assay files

Use the same project database and isolate ID as in 7B or 7C. You can also
register files before running a genome if you already know its isolate ID.
Use the same sample ID for files from the same biological sample. Give
separate conditions and biological replicates distinct sample IDs.

Run this setup cell once, then run the cell for each file you have.

```python
SAMPLE_ID = "condition-a-rep-1"  # change to your actual sample ID
METADATA_FILE = None  # or DATA / "condition-a-rep-1.json"

def register_file(kind, path):
    command = [
        str(PIPELINE_PY), "-m", "npkey.project", str(PROJECT_DB),
        "register-artifact", ISOLATE_ID, SAMPLE_ID, kind, str(path),
    ]
    if METADATA_FILE is not None:
        command.extend(["--metadata", str(METADATA_FILE)])
    subprocess.run(command, cwd=str(REPO), check=True)
```

Mass spectra:

```python
register_file("spectra", DATA / "condition-a-rep-1.mgf")
```

Transcriptomics:

```python
register_file("transcriptomics", DATA / "condition-a-rep-1-rna-counts.tsv")
```

Assay:

```python
register_file("assay", DATA / "condition-a-rep-1-assay.tsv")
```

The optional metadata file is a JSON object. Useful fields include condition,
biological replicate, collection time, measurement method and the reference
assembly used for RNA counts. The database stores file paths and checksums.
Keep the original files at those paths.

To check the genome versions and files registered to the isolate:

```python
subprocess.run(
    [str(PIPELINE_PY), "-m", "npkey.project", str(PROJECT_DB),
     "isolate-history", ISOLATE_ID],
    cwd=str(REPO),
    check=True,
)
```

### 9. Record what you learned, then review a pair

A finding attaches to the DNA it was observed on: the isolate, the assembly's SHA-256 and a
`locus_id` from that run's `summary.csv`. The cell above (`isolate-history`) also lists the
loci recorded for the isolate. A reference to a locus the project has not recorded is
refused rather than turned into a link.

```python
subprocess.run(
    [str(PIPELINE_PY), "-m", "npkey.project", str(PROJECT_DB), "register-finding",
     ISOLATE_ID, "<genome_sha256>", "<locus_id>",
     "spectrum",            # spectrum | structure | assay | prediction
     "measured",            # measured | predicted
     "observed_in_sample",  # not_measured | not_detected_under_conditions |
                            # observed_in_sample | confirmed_bgc_product_link
     "GNPS:FEATURE-1842",   # where it came from: feature or spectrum ID, file, model version
     "--sample-id", SAMPLE_ID],
    cwd=str(REPO),
    check=True,
)
```

A measured finding must name the sample it was measured on, and a `prediction` is always
`predicted` evidence, so a model call can never later be read as a measurement. Registering
the same finding twice records it once.

Then review this run's loci against their nearest neighbours in your collection:

```python
subprocess.run(
    [str(PIPELINE_PY), "-m", "npkey.review", str(PROJECT_DB),
     "<RUN_DIR>/results/<run_id>/evidence.json", "--out", str(RUN_DIR / "candidate_review.csv")],
    cwd=str(REPO),
    check=True,
)
```

One row per pair, with the query and neighbour IDs, each side's coverage and contig edge, the
differences found, the source finding IDs and the decision. `decision_step` says which check
produced it, in a fixed order: incomplete or ambiguous coverage gives `unresolved` and takes
precedence over everything else, a disagreeing substrate call or a gene function on one side
only gives `possible_analog`, no such difference plus a **measured** finding on the neighbour
gives `check_rediscovery`, an assignment whose family documents no chemistry gives
`assigned_family_undocumented`, and anything else gives `related_only`. A predicted finding
never reads as a rediscovery; it still appears in the row. Pass `--min-coverage` to change the
share of protein words each side must cover (default `0.8`) before a pair counts as
comparable.

### 10. Look at the whole collection

A run sees one genome. This reads every run back out of the shared ledger and answers the
questions that only exist once you have several genomes in. Run it after you have ingested a
batch; it needs nothing installed.

```python
import subprocess

BIGSCAPE_OUT = None  # set to a finished BiG-SCAPE output folder once you have one (Cell 11)

report_path = RUN_DIR / "collection_report.json"
command = [str(PIPELINE_PY), "-m", "npkey.collection",
           str(RUN_DIR / "ledger.sqlite"), "--out", str(report_path)]
if BIGSCAPE_OUT is not None:
    command += ["--bigscape", str(BIGSCAPE_OUT)]
done = subprocess.run(command, cwd=str(REPO), capture_output=True, text=True)
if done.returncode:
    raise RuntimeError(done.stderr[-2000:])

report = json.loads(report_path.read_text())
print(f"\n{report['isolates']} isolates, {report['loci']} clusters")
print("distance bands:        ", report["distance_bands"])
print("the two measures:      ", report["primary_measures_agreement"])
print("run off a contig edge: ", report["contig_edge"]["fraction"])
print("  by band:             ", report["contig_edge"]["fraction_by_band"])
print(f"RiPP clusters: {report['ripp_loci']}, distinct predicted masses: "
      f"{report['ripp_candidate_masses']}")

families = report["reference_families"]
print(f"\nknown families seen: {families['observed']}"
      f"  (in one isolate only: {families['singleton']},"
      f" in {families['widespread_min_isolates']}+ isolates: {families['widespread']})")
print("clusters the count cannot see:", families["loci_with_no_family"])
print("  counted by nearest family, not assigned:",
      families["loci_counted_by_nearest_family"])
print("estimated families not yet seen:",
      round(families["chao2_estimated_total"] - families["observed"], 1))

repeated = report["repeated_loci"]["identical_loci_shared_by_several_isolates"]
print(f"\nidentical clusters shared between isolates: {repeated} (flagged, never merged)")
for note in report["notes"]:
    print(" -", note)
```

Two things to read carefully.

**The family count is of *known* families, not your own.** Most clusters have no
characterised relative, so most are not in that count — the number it cannot see is printed
beside it. Grouping your own clusters together needs Cell 11.

**Identical clusters are flagged, never merged.** In one published set of 18 strains above
98% identity, only 18 of 42 clusters were shared and the type strain was the best producer of
nothing. Near-identical isolates are not interchangeable, which matters most for closely
related isolates from a single source.

The accumulation curve in `report["reference_families"]["accumulation_curve"]` is the
"is more isolation still paying off?" number: if it has flattened, further isolates are
turning up what you already have.

### 11. Optional: what a cluster might attack, and which clusters group together

Both of these are run outside NPKey; NPKey reads the output. Neither has yet been tried
against real output from either tool, so treat the first run of each as a test.

**ARTS — what the product might attack.** A bacterium making something that poisons an
essential protein must protect its own copy, usually by carrying a second resistant version
beside the cluster. ARTS finds those, which suggests the target.

Three things will waste your time if you skip them:

- Use the **GitHub `3.0.b2`** code, not the 2.0 release. The 2.0 parser only understands
  antiSMASH 4 and reads **zero** clusters from antiSMASH 8 output.
- Give it the **antiSMASH JSON**, not the GenBank — the GenBank path is broken in `3.0.b2`.
  The antiSMASH it calls must be the same version that made that JSON.
- Leave `phyl` out of `-opt` on a first pass. It dominates the runtime. (The ARTS README's
  own `-opt 'phly'` example is a typo that silently switches phylogeny off.)

Then re-run the genome with the results attached. This reuses `run_genome` from Cell 7.1, so
run that cell first:

```python
run_genome(arts_dir=str(DATA / "arts" / "my_genome"))
```

Re-run Cell 7.3 and then 7.10 to see the hypotheses land. `arts_criteria_met`,
`arts_criteria` and `arts_core_genes` appear in `summary.csv`, and any cluster meeting two or
more criteria joins the shortlist as a `target_hypothesis`.

If the clusters land on nothing, the run records
`arts_clusters_matching_no_region` in its issues (Cell 7.4) with both sets of contig names —
usually a naming difference, or the wrong result folder if every cluster is listed.

A hit is information. **An absence is almost none and never counts against a cluster.** ARTS
is blind to siderophores, signalling molecules, pigments, and anything attacking a target the
producer does not itself have — a lot of interesting marine chemistry. Nobody has published a
false-positive rate for it.

**BiG-SCAPE — which of your own clusters are versions of each other.** BiG-SLiCE compares each
cluster to a frozen catalogue, so it cannot answer that. BiG-SCAPE compares every pair, and it
also notices **gene order**, which BiG-SLiCE ignores entirely — the same enzymes in a different
arrangement often make a different compound.

```sh
bigscape cluster -i <the antismash output folder> -o runs/bigscape -p Pfam-A.hmm --no-trees
```

Then pass `--bigscape runs/bigscape` to Cell 10 and the report gains a `collection_families`
block. Four traps: do not pass `--mix` (it pools everything and is the main way to make this
slow); the default cutoff is **0.3**, not the 0.5 used in the published comparison; its
distance runs 0–1 and is **not comparable** with BiG-SLiCE's 0–2, so they stay in separate
columns; and it needs a Pfam file, plus FastTree unless you pass `--no-trees`.

## Potential issues to raise with the consultants

- **Confirm the MIBiG release:** The project README currently specifies MIBiG
  4.0 and links the two required official archives: processed GenBank for
  building the BiG-SLiCE reference, and matching JSON for compound metadata.
  Ask the consultants to confirm that MIBiG 4.0 is the release they want this
  analysis to use, and whether they have approved copies/checksums. Do not
  substitute the JSON archive for the processed GenBank archive.
- **Archive and expanded size:** The notebook prints the sizes of files it can
  see, but the compressed GenBank archive expands into many records and the
  BiG-SLiCE database/cache can require additional disk. Check available Colab
  storage before building. If Drive-backed I/O is too slow, ask whether the
  reference may be built in `/content` and copied to Drive after completion;
  `/content` is faster but ephemeral and loses unfinished work on reset.
- **Runtime duration and disconnection:** Colab has session-duration and
  inactivity limits that vary by account and availability. A reference build,
  dependency install, HMM download or antiSMASH job may exceed one session.
  The code preserves the build/run directories on Drive and attempts to resume,
  but resumption is not a guarantee against every interruption. A new runtime
  also needs the environments and HMM database installed again.
- **Compute/RAM:** BiG-SLiCE reference clustering may exceed the RAM, CPU or
  disk available to a standard Colab runtime. BiG-SLiCE is currently invoked
  with one thread by this project. Ask the consultants what hardware/runtime
  they expect and whether a managed VM or longer-running Linux machine is more
  appropriate for the full MIBiG build.
- **External services/network:** Genome submission uses the antiSMASH web API;
  it needs internet access and the service must be available. Large genomes,
  service queues, rate limits or a long-running job can delay completion.
- **Installation compatibility:** BiG-SLiCE is pinned to a specific upstream
  revision and older dependency versions. Colab's base image changes over
  time, so package build failures may need a supported Linux VM/container
  rather than ad hoc package upgrades.
- **Repository access:** The repository is private. The notebook uses a
  read-only GitHub token stored in Colab Secrets, not in the notebook source.
  Organization policy may require SSO authorization or a different approved
  access method; confirm this with the repository administrator if cloning
  fails.
- **What the results mean:** A GCF assignment is based on a distance cutoff,
  not an experimentally confirmed compound identity. Reference compounds and
  links describe MIBiG records associated with a family; they do not prove
  which compound the query genome produces. Until cell 6.1 has been run for a
  reference, every accept and reject is reported as `uncalibrated`.
- **Inputs for cell 6.1:** the harness needs genomes whose clusters MIBiG documents,
  with saved antiSMASH 8 results; neither the assemblies nor their results are in the
  repository. Ask the consultants which genomes they want measured and where those
  saved results live. A genome reported `no_documented_clusters` means MIBiG records no
  entry for the organism its GenBank names — check `same_species_not_matched` in the
  report for a spelling difference before concluding the genome is unsuitable.

The reference build and a live antiSMASH submission have not been verified on
Colab by this guide. If either fails, save the failing cell's complete output,
the relevant log in the Drive reference/run folder, and the Colab runtime type
for review.
