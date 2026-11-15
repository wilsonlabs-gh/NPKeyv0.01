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

Create a new Colab notebook and run these cells in order. Change the paths in
Cell 3 to match the files you put in Drive.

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

### 7. Run a genome

The default submits the genome to the antiSMASH web service, waits for its
results, queries the BiG-SLiCE reference and writes output under `RUN_DIR`.
The first submission requires working internet access. Re-running with the
same `RUN_DIR` allows NPKey to reuse saved antiSMASH job state and completed
intermediate results. One invocation polls antiSMASH for up to an hour; if it
has not completed, rerun the cell with the same `RUN_DIR` to resume polling.

```python
run_code = f"""
import sys
sys.path.insert(0, {str(REPO)!r})
from main import run

result = run(
    {str(GENOME)!r},
    {str(RUN_DIR)!r},
    {str(REFERENCE)!r},
    mibig_metadata={str(MIBIG_JSON)!r},
    executable={str(BIGSLICE)!r},
)
print(result)
"""

subprocess.run(
    [str(PIPELINE_PY), "-c", run_code],
    cwd=str(REPO),
    check=True,
)
```

The returned paths point to the evidence JSON, CSV summary and SQLite ledger.
They are under the run folder on Drive. Keep the output there and use a
different `RUN_DIR` for a different genome.

If you already have extracted antiSMASH 8 results that match the genome, pass
their folder as the `saved_results` keyword argument in the `run()` call,
alongside `mibig_metadata`, for example:
`saved_results="/content/drive/MyDrive/NPKey/antismash_results"`.

The default GCF distance cutoff is the reference threshold (`0.4` here).
Changing the cutoff changes assignment acceptance; it is not a probability.
antiSMASH and BiG-SLiCE options such as detection settings and thread count are
currently set inside the project code rather than exposed as notebook flags.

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
  which compound the query genome produces.

The reference build and a live antiSMASH submission have not been verified on
Colab by this guide. If either fails, save the failing cell's complete output,
the relevant log in the Drive reference/run folder, and the Colab runtime type
for review.
