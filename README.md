# NPKey

Annotated genome -> antiSMASH BGCs -> BiG-SLiCE GCF assignment -> reference compounds -> SQLite/JSON/CSV.

| File | Responsibility |
|---|---|
| `main.py` | Call the five stages. |
| `npkey/ingest.py` | Stage 1: preserve and validate local GenBank or a versioned NCBI assembly. |
| `npkey/antismash.py` | Stage 2: submit once, resume polling, download or import antiSMASH results. |
| `npkey/gcf_assignment.py` | Stage 3: query the frozen reference and apply the assignment cutoff. |
| `npkey/bigslice_results.py` | Read a query database: families, distances and the feature vector. |
| `npkey/compound_context.py` | Stage 4: link reference BGCs to documented compounds and resolve InChIKeys. |
| `npkey/save_results.py` | Stage 5: save evidence JSON, the SQLite ledger and a CSV summary. |
| `npkey/gcf_reference.py` | Build/cache MIBiG-derived reference families once. |
| `npkey/reference_selftest.py` | Query a new reference with its own records before publishing it. |
| `npkey/comparison_units.py` | Prepare the query units: whole regions and candidate clusters. |
| `npkey/review.py` | Review each locus against its nearest private neighbour, pair by pair. |
| `npkey/calibration.py` | Validation harness: recall@1 and the distance distributions. |
| `npkey/antismash_results.py` | Verify input sequences and region files; normalize coordinates. |
| `npkey/io_utils.py` | Shared checksums, atomic JSON, read retries, SQL reads and command logging. |

See [QCinput.md](QCinput.md) for genome requirements. `tests/` holds the offline
tests and their fixtures. Keep local inputs/reference databases in `data/` and
outputs in `runs/`; both directories and the virtual environments are ignored by Git.
For a step-by-step Google Colab setup, see [COLAB_RUNTIME.md](COLAB_RUNTIME.md).

## Install

The pipeline uses Python 3.12+. BiG-SLiCE runs separately on Linux with Python 3.11;
its older Biopython dependency must not replace the pipeline's dependencies.
Use Linux or WSL for the complete workflow. Create both environments in this folder:

```sh
python3.12 -m venv .venv
.venv/bin/pip install -r requirements.txt
python3.11 -m venv .bigslice
.bigslice/bin/pip install -r requirements-bigslice.txt
.bigslice/bin/download_bigslice_hmmdb
```

## Prepare the reference once

Download the [official antiSMASH-processed MIBiG 4.0 GenBank archive](https://dl.secondarymetabolites.org/mibig/mibig_antismash_4.0_gbk_as8b1.tar.bz2)
to `data/`. Also download the matching [MIBiG 4.0 JSON metadata archive](https://dl.secondarymetabolites.org/mibig/mibig_json_4.0.tar.gz)
for stage 4. Family preparation requires the processed GenBank archive.
Run these examples with the pipeline Python environment:

```python
from npkey.gcf_reference import prepare_reference

reference = prepare_reference(
    "data/mibig_antismash_4.0_gbk_as8b1.tar.bz2", "data/reference",
    ".bigslice/bin/bigslice-models", executable=".bigslice/bin/bigslice",
    threshold=0.4,
)
```

The cache records the release/checksum, engine/HMM versions, clustering settings,
family members and database checksum. Repeating preparation reuses a completed
reference or resumes its unfinished build. Changed inputs require a new directory.
Family IDs belong to this model; a new build gets a new model identifier.

The build checks itself twice and **records** both results. Neither check blocks a build
or a run: a check the operator has not had the chance to make yet must never stop work.
**Self-retrieval** queries a deterministic sample of the reference's own records back
and stamps the sampled accessions and their distances into `reference.json`, passing
when each returns its own family within `tolerance` of zero. Every run reports that
status in `provenance.gcf.self_retrieval_status` and raises
`reference_self_retrieval_unverified` unless it passed, because a failure means the
distances are suspect — but the run still completes and the operator decides. A
reference built before the check existed carries no stamp: rerun `prepare_reference` on
the same directory to add one, which queries the existing engine and does not rebuild.
**Coverage** requires
inputs in to equal parsed plus excluded, and records `reference_records_dropped` in the
manifest's `issues` when the dropped fraction is material. The manifest carries
`excluded_records`, `dropped_record_fraction`, `family_member_record_count` and
`parsed_without_family`.

## Measure retrieval before trusting a threshold

`0.40` is BiG-SLiCE's threshold for clustering its reference against itself, so carrying
it to query-against-reference is an assumption, not a setting. The harness measures the
regime that is actually used, on whatever genomes you point it at:

```sh
.venv/bin/python -m npkey.calibration measure data/reference runs/calibration \
    --results-root data/genomes --metadata data/mibig_json_4.0.tar.gz \
    --executable .bigslice/bin/bigslice --write-calibration
```

Ground truth is read from the inputs rather than from a list kept in the repo. Every
annotated GenBank records its own organism and every MIBiG entry records its producing
organism, so a genome's expected accessions are the entries recording the same organism.
Entries of the same species that did not match are reported as `same_species_not_matched`,
so a spelling difference is visible instead of silently producing no expectation.

`--results-root` holds one directory per genome, named however you like, each containing
`genome.gbk` and an `antismash/` directory of saved antiSMASH 8 results, so measurement
does not depend on the public queue.

Point it at genomes whose clusters MIBiG already documents, and **include both big and small
cluster types** — some NRPS or PKS clusters, and some RiPP clusters. The reason: the distance
is calculated from how many recognisable enzyme parts a cluster has. A big NRPS cluster is
built from dozens of repeating units, so its distance rests on plenty of evidence. A RiPP
cluster is tiny — a short precursor gene and a couple of modifying enzymes — so the same
distance number rests on almost nothing. The same value therefore means different things for
the two, and one noise floor measured across both would be too strict for the big clusters
and too loose for the small ones. Measuring them separately is the point.

The report gives per genome and per class: recall@1, the
distance distribution for known-correct pairs, for reference members queried against
themselves, and for known-unrelated pairs — at both comparison granularities side by
side. `--write-calibration` records the measured floor, noise floor and
`minimum_domain_features` in `reference.json`.

`minimum_domain_features` is the resolving-power gate, and it is a feature count rather than
a class label: what makes a distance unstable is a sparse feature vector, which the harness can
measure directly, while a class name is only a proxy for it — and matching antiSMASH product
names to MIBiG class names would need a hand-written mapping, which is biology data the engine
does not carry. The harness takes the lowest feature count at or above which the known-correct
p95 still falls below the known-unrelated p05: the sparsest vectors at which the two
distributions were still separable. A unit below that count reports `uncalibrated` instead of a
confident accept or reject, and the run raises `domain_features_below_calibrated_floor`. If no
count separated them, nothing is recorded and no unit is gated on that basis; `separable`
already says so. Per-class support counts stay in the calibration as the operator-facing
diagnostic. Where resolution is poor, prefer the KnownClusterBlast evidence, which compares
gene content rather than domain counts; widening the global cutoff for one class is not the
remedy.

A reference with no recorded calibration may still be queried, but it assigns no families:
every region reads `unassigned`, its nearest family and distance are reported in full, and
the run raises `reference_not_calibrated`. The build threshold still bands those distances,
because the disagreement with KnownClusterBlast is read off a band, but it is the line
BiG-SLiCE drew clustering MIBiG against itself and nothing has measured it for
query-against-reference. Naming a family is what transfers that family's documented
compounds onto a locus, so that claim waits for a measurement. Pass `cutoff=` to take the
decision yourself.

## Run a genome

Save this as a Python script in the project root and run it with
`.venv/bin/python your_script.py`:

```python
from main import run

result = run("data/genome.gbk", "runs/sample", "data/reference",
             mibig_metadata="data/mibig_json_4.0.tar.gz",
             executable=".bigslice/bin/bigslice")
print(result)
# For an existing antiSMASH 8 result, also pass saved_results="data/antismash_output".
```

Stage 2 preserves annotations and uses relaxed detection. New jobs enable KnownClusterBlast.
Previously saved results and job checkpoints with KnownClusterBlast disabled still work.
It saves the job ID before polling; repeating a completed run reuses its files.
Uncertain submissions require recovering the existing job ID. Completed stage-2
JSON survives downstream failures. Imported results must match the original genome
and include region GenBank files. Coordinates are zero-based and end-exclusive;
origin-crossing regions retain their ordered segments.

Stage 3 returns ranked GCF candidates and distances. The nearest candidate is
accepted only within `cutoff` (default: the reference's calibrated floor, or its
clustering threshold when no calibration is recorded). This is a configurable distance
rule, not a probability or experimentally validated identity. Unassigned regions retain
their nearest candidates. Zero detected features is reported as `no_features`; zero BGCs
is valid. No assignment against MIBiG does not establish novelty.

A distance is only meaningful if query and reference were delimited by the same rule.
An antiSMASH region is the union of everything overlapping, so it can hold several
unrelated pathways while a reference entry is one curated pathway. Each region is
therefore also queried per **candidate cluster**, excluding `kind="neighbouring"`, with
the whole-region query kept alongside so the difference is a measured number. The
per-candidate results are in `region.comparison_units`, each recording its slice
coordinates, the genes dropped because they straddled the cut, and what had to be
rebuilt in the slice. `unit="candidate_cluster"` makes the candidate clusters drive the
region's flag; `provenance.gcf.comparison_unit` records the choice, and
`region.gcf_nearest` records which unit the reported distance came from.

`gcf_status` is a flag, not a verdict: the distance, the nearest family and its member
accessions are the primary output. `region.gcf_nearest.decision` says what the
measurement supports — `within_cutoff`, `outside_cutoff`, `uncalibrated`,
`no_usable_nearest_family` or `no_features`. A nearest-neighbour query always returns a
nearest item, so above the calibrated noise floor `summary.csv` reports no usable nearest
family while `evidence.json` keeps the raw values. `uncalibrated` covers both a reference with
no recorded calibration and a unit whose `domain_features` sits below the calibrated
`minimum_domain_features`, where the measurement does not support a confident accept or
reject.

## What a run writes

In `runs/<name>/results/<run_id>/`, plus a ledger shared by every run:

| File | What it is |
|---|---|
| `shortlist.csv` | Only the clusters something is true of. **Read this one first.** |
| `summary.csv` | One row per cluster, all columns. |
| `evidence.json` | The full record, including everything the two CSVs had to flatten. |
| `ledger.sqlite` | Every run together. Sits in the output root, not the run folder. |

### The shortlist, and why it exists

Most clusters in most genomes have no characterised relative, no documented chemistry and a
large distance from everything known. So most rows of `summary.csv` say the same
uninformative thing, and anything interesting gets buried.

`shortlist.csv` holds only the clusters where at least one specific statement is true, and
names which one on each row:

- **`characterised_relative_missed_by_the_distance`** — a known cluster is a close match,
  while the distance says distant. That is a real relative the distance missed. It is not
  novelty, and reading it as novelty is the easiest way to waste a month.
- **`candidate_mass_to_search`** — a RiPP with a predicted mass. The only output here you
  can take straight to a mass spectrometer.
- **`target_hypothesis`** — a duplicated housekeeping gene sits inside the cluster, which
  suggests what the product might inhibit. Needs ARTS (below).
- **`likely_already_known`** — both measures agree this is close to something characterised.
  Worth confirming; not worth chasing.

This is a filter, not a score. It does not rank anything, and the reason is written on every
row. Two of the four reasons point *away* from a cluster, which is just as useful: knowing
what not to chase is most of what this pipeline is good at.

### The readout column

`summary.csv` now leads with one sentence per cluster, before any of the numbers:

```text
contig_2 region 5: NRPS/T1PKS, 52.0 kb, complete. Orphan band (distance 0.81, cutoff 0.4).
No characterised relative found. ARTS: gyrB: DNA gyrase subunit B (duplication, bgc
proximity, phylogeny), 3 of 4 criteria.
```

It always states whether the cluster is complete or runs off a contig edge. A cluster broken
by a contig break is only partly there, so it has fewer recognisable parts, so it looks
further from everything known than it really is. A distance quoted without that warning is
the most misleading number this pipeline produces.

### How related is it? Two numbers, not one

Every cluster is measured two independent ways, and both now sit side by side at the front
of `summary.csv`:

- **`gcf_distance_lower_is_closer`** — how far the cluster's collection of enzyme parts sits
  from the nearest group of known clusters. It does not look at gene order at all.
- **`knownclusterblast_similarity_higher_is_closer`** — percent similarity to one specific
  characterised cluster, by sequence.

Neither is good. In the only published test against real compound similarity, the distance
came last of the methods tried and KnownClusterBlast came first — so the better of the two
was being computed all along and reported as a footnote. Together they explain less than a
quarter of what actually varies between compounds, so they are read as two weak witnesses,
and **the interesting case is when they disagree**. `primary_measures_agreement` says which
case each cluster is.

The distance is reported as a **band**, not ranked on:

| Band | Meaning |
|---|---|
| `core` | At or inside the cutoff. |
| `putative` | Up to twice the cutoff. |
| `orphan` | Beyond that. |

`gcf_decision` describes the *instrument*, not the biology. Its normal value today is
`uncalibrated`, which does **not** mean something is broken — it means the cutoff has not
yet been measured against anything (see the calibration section above).

### Predicted masses for RiPPs

antiSMASH already works out candidate molecular weights for lanthipeptides, thiopeptides,
lassopeptides and sactipeptides, and the pipeline now keeps them:

| Column | What it is |
|---|---|
| `ripp_peptide_classes` | Which RiPP class antiSMASH called. |
| `ripp_core_peptides` | The core peptide sequence per gene. For a RiPP this largely *is* the structure. |
| `ripp_candidate_masses` | Every average mass antiSMASH thinks possible, not just the first. |
| `ripp_monoisotopic_masses` | Kept separate — a different quantity, off a different instrument. |

There are several candidate masses per peptide because antiSMASH is unsure where the leader
is cut off, and any of those products could be the one that shows up. Two caveats to record
rather than fix: antiSMASH 8 dropped a tool that these four classes relied on, which
degrades its own confidence score for them; and v8 calls lassopeptide precursors less
generously than v7, so counts will not match older runs.

For NRPS and PKS clusters no tool gives a usable mass. Adding up the building blocks gives a
number below the real compound by an unknown amount, because every later modification is
missing. Treat it as a size estimate, never as a search key.

## Add a target hypothesis with ARTS

ARTS looks for the organism's own self-protection gene. A bacterium making something that
poisons an essential protein has to protect its own copy, usually by carrying a second,
resistant version of that gene beside the cluster. So a duplicated housekeeping gene inside
a cluster suggests *what the product attacks* — which is the kind of claim sequence can
actually support.

It is the one functional signal here that the distance cannot see, because duplication is
worked out across the whole genome's housekeeping genes rather than from the cluster's own
enzymes.

```python
result = run("data/genome.gbk", "runs/sample", "data/reference",
             mibig_metadata="data/mibig_json_4.0.tar.gz",
             arts_dir="data/arts/my_genome")   # a finished ARTS run
```

Three things to know before running it:

- **Use the GitHub `3.0.b2` code, not the 2.0 release.** The 2.0 parser only understands
  antiSMASH 4 output and will read **zero** clusters from antiSMASH 8.
- **Give it the antiSMASH JSON, not the GenBank.** The GenBank path is broken in `3.0.b2`.
  The antiSMASH program it calls must also be the same version that produced that JSON.
- **Skip the phylogeny step on a first pass** by leaving `phyl` out of `-opt`. It dominates
  the runtime. The README's own `-opt 'phly'` example is a typo that silently disables it.

Results arrive in `arts_criteria_met`, `arts_criteria` and `arts_core_genes`, and are joined
to clusters by overlapping coordinates rather than gene names, because ARTS's gene
identifiers are private to one run.

**A hit is information; an absence is almost none.** It must never count against a cluster.
ARTS sees one of three self-protection tricks and is blind to siderophores, signalling
molecules, pigments, and anything that attacks a target the producer does not have itself —
which covers a lot of interesting marine compounds. Nobody has ever published a
false-positive rate for it. A blank column means ARTS was not run, or found nothing here;
`provenance.arts` in `evidence.json` tells you which.

## Look at the whole collection

A run sees one genome. This reads every run back out of the ledger and answers the questions
that only exist across a collection:

```sh
.venv/bin/python -m npkey.collection runs/sample/ledger.sqlite --out collection_report.json
```

It reports how many clusters you have and how they split across the bands, how often the two
measures disagree, what fraction run off contig edges (broken down by band, because breakage
is not spread evenly), the full list of predicted RiPP masses, and which clusters are
byte-identical across different isolates.

**Identical clusters are flagged, never merged.** In one published set of 18 strains above
98% identity — which any de-duplication step would treat as one organism — only 18 of 42
clusters were shared, and the type strain was the best producer of nothing. For closely
related isolates from one source, which is exactly the coral symbiont case, near-identical
genomes are not interchangeable.

Two honest limits, both printed in the report itself:

- It counts **reference** families, not families of your own clusters. Grouping your own
  clusters together needs an all-against-all comparison, which is BiG-SCAPE's job (below).
  The number of clusters the count cannot see is printed next to it.
- A family count measures **genetic** variety, not chemical variety. One published genus
  gives 305 families against 31 chemically characterised compound families. Nothing here
  measures gaps; everything available measures only what is present.

### Grouping your own clusters with BiG-SCAPE

BiG-SLiCE compares each cluster to a frozen catalogue, so it cannot tell you which of *your*
clusters are versions of each other. BiG-SCAPE compares every pair, so it can. It also
measures something BiG-SLiCE structurally cannot: **gene order**. Two clusters with the same
enzymes arranged differently are identical to BiG-SLiCE and different to BiG-SCAPE, and
rearrangement often does change the product.

Run it yourself over the region GenBank files the pipeline already wrote, then point the
collection report at the output:

```sh
bigscape cluster -i runs/sample/antismash -o runs/bigscape -p data/Pfam-A.hmm
.venv/bin/python -m npkey.collection runs/sample/ledger.sqlite --bigscape runs/bigscape
```

Four traps:

- **Do not pass `--mix`.** It drops every cluster into one all-against-all pool and is the
  main way to make this slow.
- **The default cutoff is 0.3**, not the 0.5 used in the published comparison. Say which you
  mean whenever you quote the number.
- Its distance runs 0 to 1 and is **not comparable** with BiG-SLiCE's 0 to 2. They are kept
  in separate columns and are never averaged or added.
- It needs a Pfam database file, and FastTree unless you pass `--no-trees`.

## Keep the coordinates, not just the scalar

BiG-SLiCE computes every distance from a sparse vector per BGC over its biosynthetic domain
HMMs, so the run keeps the vector and the whole distance profile rather than one number out of
them. Per comparison unit, region scope and candidate cluster alike:

- `domain_vector` in `evidence.json`, and the `unit_domains` table in the ledger: one row per
  domain HMM the unit hits, with the `hmm_id`, the domain `name` resolved from the reference's
  own `hmm` table, and the scaled value. `domain_features` is its length. A reference whose
  database does not expose the names still runs: the ids stay and the run raises
  `reference_hmm_names_unavailable`.
- the distance to each of the nearest `ranks` reference families, in `region.gcf_nearest`,
  `gcf_matches` and each unit's `matches` in `evidence.json`, and in the ledger's `gcf_matches`
  table, which carries `unit_id` and `scope` beside `region_id` so candidate clusters and whole
  regions appear in the same place.

`ranks` defaults to `10`, raised from `3` so the profile is more than three numbers. The cost
is storage, not compute: BiG-SLiCE scores every centroid either way, and each rank is one more
row per unit in the ledger and one more entry in `evidence.json`, capped at the number of
families the reference has. `assign_gcfs(..., ranks=N)` and the harness's `--ranks` change it;
`run()` keeps the default.

This makes collection-level questions answerable without re-running anything — which unit is
farthest from everything documented, which units across isolates are near-duplicates of each
other, which isolate covers space the others do not — with axes that are named reference
families and named domains, so a position reads as a sentence. The engine emits coordinates and
distances and nothing more: a 2-D projection of a sparse high-dimensional space invents
neighbourhoods that are not in the data, so anything visual belongs outside it.

Queries reuse completed local results; interrupted local queries can be rerun.
Each query copies the database and centroid cache, leaving the reference frozen.
`provenance.gcf` identifies the model and its MIBiG family members.

Stage 4 reads the matching MIBiG metadata release for accepted family members.
Explicit PubChem CIDs resolve to full InChIKeys; identical keys share a compound
node. Missing, failed or conflicting identifiers retain unresolved nodes with null
InChIKeys. Cached PubChem responses record retrieval time, URL and checksum;
the ledger also records the metadata archive checksum and lookup errors.

SQLite and evidence JSON retain reference BGC accessions, compound nodes, documented
BGC-compound links and region-to-reference links. Each link is labelled with what it
rests on: `assigned_family` where the family was accepted, `nearest_family` where the
region was not assigned but its nearest family is close enough to be worth reading. A
region carrying no biosynthetic domain, or whose nearest sits in the measured noise, gets
no link at all, because its nearest family is an artifact of the search. These are
reference associations either way; they do not establish which compounds a query BGC
produces.

The `regions` table carries `decision`, `nearest_gcf_id`, `distance` and
`domain_features` beside `gcf_id`, so anything reading the ledger can tell an advisory
accept from a measured one without re-reading the CSV. CSV summarizes GCF assignments.
Its metric column names state the direction of the metric, because `summary.csv` carries
metrics that disagree about which way is better: `gcf_distance_lower_is_closer` (0–2),
`knownclusterblast_similarity_higher_is_closer` (0–100) and
`private_sequence_similarity_higher_is_closer` (0–1). Each metric's name, direction and
range are also recorded in `provenance.gcf.metrics`. The cutoff column is
`gcf_distance_cutoff`, on the distance scale. `gcf_decision`, `comparison_unit` and
`comparison_unit_id` state what the row's distance means and which query unit produced
it. `domain_features` counts the biosynthetic domain HMMs hit in that unit: BiG-SLiCE
computes every distance from these, so a distance resting on four domains is far less
stable than one resting on forty, and the count is how you tell which you are reading.

The chemistry antiSMASH already predicted is in the summary too, because what separates a
rediscovery from an analog is almost never the distance: it is one adenylation domain
selecting a different residue, or one tailoring gene present on one side and absent on the
other. `substrate_calls` lists each call as `gene:domain=substrate`,
`annotated_gene_functions` lists the gene functions antiSMASH annotated with its scores
stripped so two loci are comparable, and `nrps_pks_polymer` and `nrps_pks_smiles` carry the
predicted scaffold. `chemistry_evidence` counts where those values came from: `unknown`
where antiSMASH selected nothing, `characterised_homolog` where KnownClusterBlast pairs the
gene with a gene in a characterised MIBiG cluster, and `model_call` otherwise. One CSV row
per region has to collapse them; `region.annotations.chemistry` in `evidence.json` keeps one
citable fact per gene, which is what the pair review compares.

`result` contains the run ID and JSON/CSV/SQLite paths. Repeated identical saves
reuse rows rather than duplicating them. Raw antiSMASH files and BiG-SLiCE query
databases/logs remain available under the run directory.

## Track isolates and compare them with other genomes

Choose one stable ID per biological isolate. Reuse it for later assemblies, spectra, transcriptomics and assays
from the same isolate. Use one shared project database across runs.

```sh
.venv/bin/python -m npkey.project data/project.sqlite register-artifact ISO-001 extract-1 spectra data/extract.mgf
.venv/bin/python -m npkey.project data/project.sqlite register-artifact ISO-001 extract-1 transcriptomics data/rna_counts.tsv
.venv/bin/python -m npkey.project data/project.sqlite register-artifact ISO-001 extract-1 assay data/assay.tsv --metadata data/conditions.json
.venv/bin/python -m npkey.project data/project.sqlite isolate-history ISO-001
```

## Record what you learned and review a pair

A finding attaches to the DNA it was observed on — an isolate, an assembly digest and a
`locus_id` — not to the strain in the abstract. `isolate-history` lists the loci recorded for
an isolate, and `locus_id` is also a column of every run's `summary.csv`.

```sh
.venv/bin/python -m npkey.project data/project.sqlite register-finding \
    ISO-001 <genome_sha256> <locus_id> spectrum measured observed_in_sample "GNPS:FEATURE-1842" \
    --sample-id extract-1 --metadata data/conditions.json
```

The kind is `spectrum`, `structure`, `assay` or `prediction`; the evidence strength is
`measured` or `predicted`; the result is `not_measured`, `not_detected_under_conditions`,
`observed_in_sample` or `confirmed_bgc_product_link`. A measured finding must name the sample
it was measured on, a `prediction` is always `predicted` evidence, and a reference to a locus
the project has not recorded is refused rather than turned into a link. Registering the same
finding twice records it once: the ID is a digest of its own content.

```sh
.venv/bin/python -m npkey.review data/project.sqlite runs/sample/results/<run>/evidence.json \
    --out candidate_review.csv
```

One row per reviewed pair: the query and neighbour IDs and scopes, the sequence similarity,
each side's coverage of the shared protein words, each side's contig edge, the differences
found, the source finding IDs with their evidence strengths, and the decision with the reason
behind it. Pairs come from the private sequence search, so an earlier assembly of the same
isolate appears as a `prior_genome_same_isolate` neighbour. Whole loci are reviewed, because
that is what a finding attaches to.

The verdict is a fixed ordered list of checks, never an aggregate score, and `decision_step`
records which check fired:

1. `1_core_coverage` → **`unresolved`.** Either locus runs off a contig edge, its contig edge
   is unknown, or a side covers less than `--min-coverage` (default `0.8`) of the shared
   words. This takes precedence over everything else: a truncated locus cannot be told apart
   from one genuinely missing a module, and if truncation could produce an analog then every
   contig break would become a novel-compound generator.
2. `2_module_or_tailoring_difference` → **`possible_analog`.** Comparable loci whose substrate
   calls disagree at the same position, whose number of substrate calls differs, or where a
   gene function is annotated on one side only. An unknown call on either side is missing
   information and is never reported as a difference.
3. `3_documented_chemistry_on_neighbour` → **`check_rediscovery`.** No such difference, and the
   neighbour carries a **measured** finding recording `observed_in_sample` or
   `confirmed_bgc_product_link`. A predicted finding never reads as documented chemistry; it
   still appears in the row.
4. `4_assigned_family_has_no_reference_members` → **`assigned_family_undocumented`.** The
   assignment is real and no reference member documents its chemistry to compare against.
5. `5_no_difference_and_no_documented_chemistry` → **`related_only`.**

The chemistry compared is the per-gene facts each run recorded for its own locus, so both
sides are read from the same parser. Where either side has none recorded, the row says so and
no difference is claimed from the absence.

Add these keyword arguments to the existing `run()` call:

```python
isolate_id="ISO-001",
project_db="data/project.sqlite",
add_to_collection=True,  # include this isolate's BGCs in future private searches
```

An ordinary run can omit all three options and still mine BGCs and compare them to MIBiG families.
With `project_db` and `isolate_id`, a run registers the genome and searches the private index.
Adding profiles to that index requires `add_to_collection=True`.

Every locus is recorded in the `loci` table whichever way you run it. Indexing a locus's
sequence for future searches is opt-in; knowing the locus existed on that assembly is
not, because that is what a later measured finding attaches to. Loci are keyed by the
assembly they were seen on, so a re-assembly reaches its own earlier loci through the
sequence search as `prior_genome_same_isolate` rather than by rewriting identifiers.

Use a distinct output directory for each genome. With `private_genome=True`, provide
`saved_results` produced by antiSMASH in your own environment. The refusal to submit is
enforced inside the stage that performs the upload, not by a check further up, and every
run records `provenance.private_genome` alongside `provenance.genome_left_this_machine`,
so a completed run can show afterwards that the genome stayed local. The shared database
keeps genome versions and stores the paths,
SHA-256 hashes and optional JSON metadata of paired files. Keep the original spectra, RNA files and assays
at those paths. Registration records observations for later analysis.

Sequence comparisons use the Jaccard similarity of exact sets of translated 7-amino-acid
words. They search earlier isolates in your private collection, excluding the current isolate
from hits. Scores range from 0 to 1. They are exploratory nearest
neighbours, with no calibrated family or chemical-novelty cutoff. The GCF search still uses the
original antiSMASH region. The additional sequence search also reports separate protocluster
hits for regions with multiple protoclusters or a disagreement between a known hit and GCF
assignment. Coordinates for these finer comparisons are relative to the parent region file.

`evidence.json` and SQLite region details contain available KnownClusterBlast hits, documented
reference products as candidates, antiSMASH NRPS/PKS structure predictions with their
supporting domain calls, and the same calls again as one fact per gene in
`region.annotations.chemistry`. Each fact records the gene, its position in the locus, the
domain or function it describes, the value, which antiSMASH field it came from and whether it
rests on a characterised homolog or a model. Candidate products remain traceable to their
MIBiG accessions.

## Verify

```sh
.venv/bin/python -m unittest discover -s tests -v
```

Tests cover offline handoff, reference caching, assignment boundaries, failed jobs,
replay, candidate-cluster slicing, calibration, the reference self-retrieval gate,
per-gene chemistry, the findings store, the pair review's ordered decisions,
compound identity, provenance and persistence. BiG-SLiCE commands are mocked;
a [published-data fixture](tests/fixtures/bigslice_v2/README.md) also checks real
version-2 scores in the upstream query schema. A live HMM/clustering run remains untested.
Sources: [antiSMASH API](https://api.secondarymetabolites.org/),
[BiG-SLiCE query mode](https://github.com/medema-group/bigslice#querying-antismash-bgcs),
[MIBiG releases](https://dl.secondarymetabolites.org/mibig/).
