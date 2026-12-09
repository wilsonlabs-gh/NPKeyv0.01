# NPKey build instructions

Direct instructions for an implementation agent. Build in this order.

## Working rules

- Branch `jago`. It has substantial uncommitted changes — inspect `git status`
  before editing.
- Tests: `python -m unittest discover -s tests -v`, in an environment built from
  `requirements.txt`. Biopython is required; a bare system Python fails to
  import four test modules. 113 tests currently pass and must keep passing.
- Preserve the existing entry points: `main.run(...)`, `COLAB_RUNTIME.md` cells
  7A, 7B, 7C and 7.2, and section 8 registration.
- Reuse one mechanism rather than adding another. `record_issue` already covers
  run conditions; the sequence search already covers neighbour retrieval,
  including across assemblies.
- Every change ships with a test. Reruns on identical inputs must stay
  byte-identical — this already holds, do not regress it.
- `tests/test_gcf.py` enforces a per-file line budget. If a file overruns, raise its
  number there with a stated reason, or name the file in `budgets`. Deleting that test
  is not an option: it is the only mechanical brake on the pipeline accreting
  welded-on fixes, and it has already been deleted once.

## Constraints already verified — build against these, do not re-derive

- antiSMASH 8 writes `"schema": 4`. The parser's `schema != 4` check is correct.
- `areas[i]` carries `protoclusters` (dict keyed by string index), `candidates`,
  `subregions`, `start`, `end`, `products`. The parser's key names match.
- Region GenBanks carry `region`, `cand_cluster`, `protocluster` and
  `proto_core` features at region-local coordinates.
- antiSMASH marks records it skips (under `--minlength`, or beyond `--limit`)
  and never removes them, so the parser's "results contain every input
  sequence" check will not fail on multi-contig input. The skip *reason* is not
  in the structured JSON.
- BiG-SLiCE distances are cosine-like on l2-normalised vectors and span 0–2,
  not 0–1. A cutoff of `0.40` demands roughly 92% cosine similarity.
- `jobtype` and `taxon` are sent at submit but are undocumented in the public
  antiSMASH API. `knownclusterblast`, `hmmdetection_strictness` and
  `genefinder` are documented. There is no documented fungal submit route — do
  not assume `taxon: "fungi"`.

## Decisions already taken — build to these, do not reopen

- **This is a dereplication instrument, not a novelty ranker.** Reversed on evidence in
  Nov 2025: Oyedele & Walker (*Bioinformatics* 41(12):btaf636) correlated nine BGC
  similarity measures against measured product similarity across 1,438 MIBiG clusters.
  BiG-SLiCE 2.0 at threshold 0.4 came **last** (Spearman −0.19, ~4% of rank variance);
  antiSMASH's own KnownClusterBlast came **first** (0.47). BiG-SLiCE was weakest exactly
  where this project looks — PK −0.11, RiPP −0.13 — and its GCFs are barely coherent
  (silhouette 0.09 in its own feature space). So `membership_value` cannot carry a
  continuous novelty rank. It is reliable in one direction only: a *close* match is
  strong evidence of relatedness; a *distant* one is weak evidence of unrelatedness,
  because fragmentation, truncation, missing tailoring HMMs and taxonomic
  underrepresentation all push distance **up** and nothing pushes it down. The pipeline's
  errors therefore all run toward over-calling novelty. Report BiG-SLiCE distance in
  bands, not as a rank, and let KnownClusterBlast similarity carry the chemistry claim.
- **The 0.4 cutoff was never calibrated against chemistry.** It is an inherited citation
  convention, traceable through Beck et al. 2023 ("following Gavriilidou et al. 2022") to
  no measurement against molecules. "0.4 ≈ 92% cosine similarity" is a restatement of the
  metric's geometry, not a chemical fact, and the two must never be conflated in output.
  Use the authors' own scale-relative banding — core (d ≤ T), putative (T < d ≤ 2T),
  orphan (d > 2T) — which survives any rescale and is at least citable.
- **`gcf_id` answers one question only — was this family accepted.** It cannot also carry
  the footing that acceptance rests on, so `decision` travels beside it everywhere the
  claim goes: into the ledger row and onto the compound link. Do not add a second
  field meaning "nearest"; that is `gcf_nearest`.
- **A nearest family is readable as a neighbour, never as an assignment.** Links are
  labelled `assigned_family` or `nearest_family`. A unit with no biosynthetic domain,
  or whose nearest sits in the measured noise, gets no link: its nearest family is an
  artifact of the search, not evidence.
- **Candidate clusters exclude `kind="neighbouring"`.** Which unit is the *default* stays
  open until the harness has measured both on real genomes; if most of a corpus is
  single-candidate the two units coincide and the change buys nothing. Report that
  rather than switching the default on expectation.
- **Resolving power is measured as a count, not as a class label.** What makes a distance
  unstable is a sparse feature vector, and the engine can measure that directly:
  `domain_features`, the number of biosynthetic domain HMMs the unit hits, is recorded on
  every unit and in `summary.csv`. Do not introduce a class vocabulary or a mapping
  between antiSMASH product names and MIBiG class names — that is biology data in the
  engine, and the count is the causal variable the label only proxies.
- **Findings attach to the DNA, not to the strain.** `locus_id` is content-addressed, and
  every locus is registered in the project database whether or not its sequence was
  indexed. No ID-migration layer: a re-assembly reaches its own earlier loci through the
  sequence search.
- **Promises are enforced where they can be broken.** `private_genome` is refused inside
  the stage that uploads, and recorded in provenance either way.

## Already built — do not redo or revert

- `io_utils.record_issue(evidence, issue, detail)`, a shared channel writing to
  `evidence["issues"]`. Repeat calls replace rather than append, so reruns stay
  identical.
- `assigned_family_has_no_reference_members` — a centroid can sit inside the
  cutoff while none of its reference records met the build threshold, which
  previously produced an `assigned` status with blank accessions.
- `knownclusterblast_release_mismatch` — one string equality decided whether
  any candidate product could be read, and a mismatch silently stripped every
  hit. Now carries per-status counts and observed version strings.
- Containment alongside Jaccard in the private sequence search, and
  same-isolate prior genomes now reachable as `prior_genome_same_isolate`.
  Ranking by Jaccard alone capped a perfectly-matching truncated locus at 0.5.
- Tasks 1–6 of Part 1. The harness, candidate-cluster slicing, calibration read from
  `reference.json`, direction-stating metric columns with noise suppression, the build's
  self-retrieval and coverage stamps, and `per_class_support` all exist and are tested.
  What has *not* happened is the measurement itself: no reference has been re-stamped and
  no calibration derived, because both need Linux. Nothing waits on that — an
  uncalibrated reference runs and says so.
- `domain_features` per comparison unit, in `gcf_nearest`, the ledger and `summary.csv`.
- The `loci` table, written for every region regardless of `add_to_collection`.
- `decision`, `nearest_gcf_id`, `distance` and `domain_features` columns on the ledger's
  `regions` table, and `assigned_family`/`nearest_family` on `region_bgcs`.

---

## Part 1 — Fix the measurement layer

### 1. Build a validation harness

Nothing below can be chosen rationally without this. Build it first.

**Keep biology out of the engine.** No list of strains, accessions or taxonomy
IDs belongs in `npkey/`. Ground truth is read from the inputs: every annotated
GenBank records its own organism, and every MIBiG entry records its producing
organism, so a genome's expected accessions are the entries recording the same
organism. The harness therefore takes whatever genomes it is pointed at and
needs no curated manifest.

Report same-species entries that did not match, so a spelling difference is
visible rather than silently yielding no expectation.

Put the harness in its own module, run from the command line. Choosing genomes
that cover domain-rich (NRPS, PKS) and domain-poor (RiPP) classes is operator
guidance in the documentation, not data shipped in the package.

Emit, per genome and per class:

- recall@1 — does the correct family come back as the nearest?
- the distance distribution for known-correct pairs
- the distance distribution for reference members queried against themselves
- the distance distribution for known-unrelated pairs

Measure at the **current region granularity** first. That is the baseline task 2
is compared against, so do not change the comparison unit here. Reuse saved
antiSMASH results where available so this does not depend on the public queue.

**Done when:** the harness runs against a directory of genomes and emits
per-class recall@1 plus those four distributions at region granularity.

### 2. Use one comparison unit on both sides

A distance is only meaningful if query and reference were delimited by the same
rule. antiSMASH regions are unions of everything overlapping, so one region can
hold several unrelated pathways, while reference entries are single curated
pathways. Comparing the two biases every distance by how merged the query
happens to be — a property of the input, not the biology.

Build query preparation per **candidate cluster**, excluding
`kind="neighbouring"`, which is the kind that groups unrelated adjacent
pathways. Keep the whole-region query alongside it so the change is measurable.
Record the chosen unit in `provenance.gcf`.

Slice the `cand_cluster` features already present in the region GenBank — no
coordinate maths against the chromosome is needed.

**A sliced record is not a valid input until you rebuild four things.** This was
checked against the pinned BiG-SLiCE source; build to it rather than
rediscovering it.

BiG-SLiCE detects the antiSMASH version from
`annotations["structured_comment"]["antiSMASH-Data"]["Version"]` and takes the
modern parsing branch only when the major version is 5–8. **Biopython's
`record[start:end]` silently drops `annotations`**, so a naive slice loses that
comment, falls through to the antiSMASH-4 branch, finds no `cluster` feature,
prints a message and yields **no BGC at all** — a silent empty result, not an
error. Every sliced record must therefore carry:

1. `annotations["structured_comment"]["antiSMASH-Data"]["Version"]`, copied from
   the parent region file, plus `annotations["molecule_type"]`.
2. At least one `protocluster` feature. This is what BiG-SLiCE uses to decide
   the file is antiSMASH 5+; by construction a candidate cluster contains its
   own protoclusters, but confirm they survive the slice.
3. Exactly one `region` feature spanning the slice, carrying **both**
   `contig_edge` and `product`. BiG-SLiCE reads these with unguarded dictionary
   access, so a missing qualifier raises `KeyError`. Propagate the parent
   region's `contig_edge`.
4. CDS features with `translation`. A CDS without one yields a null amino-acid
   sequence that fails later during FASTA export.

Note that `cand_cluster` is never read by BiG-SLiCE — it only marks where to
cut. There is no minimum length or gene-count filter, so small candidate
clusters are safe. Only the first GenBank record in a file is parsed, so write
one record per file.

Two consequences to handle deliberately:

- Biopython keeps only features **fully contained** in the slice, so a gene
  straddling a candidate-cluster boundary is dropped from the feature vector.
  Accept this, but record it, since it affects comparability.
- The BGC name is the input file path minus its extension, and
  `_read_matches` maps results back by splitting `orig_filename` on `.region`.
  Candidate-cluster filenames must stay unique and still round-trip through
  that split, so update the mapping alongside the naming scheme.

Upstream ships a working reference for exactly this at
`misc/generate_antismash_gbk/generate_antismash_gbk.py` — it writes a whole-span
`protocluster`, a `region` with `contig_edge`, `product`, `region_number` and
`tool`, the structured comment, and back-fills missing translations. Follow its
shape.

Files: `npkey/gcf_assignment.py` plus one new helper.

**Done when:** the unit is recorded in provenance and the harness reports both
granularities side by side, so the effect is a measured number. Single-candidate
regions cannot change; if most of the corpus is single-candidate, report that as
the finding.

### 3. Calibrate thresholds in the regime they are used

`0.40` is BiG-SLiCE's threshold for clustering its reference against itself. The
engine applies it to query-against-reference at a different granularity. Carried
across comparison regimes it is an assumption, not a setting.

Write the calibration from task 1 into `reference.json` — floor, noise floor,
and per-class support — and have `assign_gcfs` read it instead of defaulting to
a bare `0.40`. A reference with no recorded calibration may still be queried,
but its accept/reject must be marked **uncalibrated**, never presented as a
decision.

**Done when:** the numbers live in `reference.json` rather than in a document,
and a fixture manifest lacking calibration yields advisory status instead of a
silent accept or reject.

### 4. Make metrics self-describing and suppress noise

Two defects, same file:

- `summary.csv` carries `distance` (lower is better, 0–2) next to
  `knownclusterblast_similarity` (higher is better, 0–100) with nothing stating
  direction or scale. Make column names state direction, and record metric
  name, direction and range in `provenance.gcf`.
- A nearest-neighbour query always returns a nearest item, so without a null
  distribution noise is reported as a hit and read as one. Above the calibrated
  noise floor, report **no usable nearest family**, keeping raw values in
  `evidence.json` for provenance.

`gcf_status` becomes a flag. Distance, nearest family and its member accessions
are the primary output.

This changes the `summary.csv` schema, so update `README.md`,
`COLAB_RUNTIME.md` and any consumer in the same change rather than leaving
renamed columns undocumented.

Test with the existing `tests/fixtures/bigslice_v2` replay fixture, which needs
no BiG-SLiCE install.

### 5. Gate the reference build

Add two checks to `prepare_reference`:

- **Self-retrieval.** Sample its own records, query them back, and stamp into the
  manifest whether each returned its own family at near zero.

  **Record it; never enforce it.** A check the operator has not had the chance to
  make yet must not stop a build or a run. A failure means the distances are
  suspect, so every run reports the status and raises
  `reference_self_retrieval_unverified` unless it passed — and then completes.
  Smooth runs are the goal; a gate that locks someone out of their own working
  reference is a worse failure than an unverified number that says so.

  Keep the check in its own small module so `gcf_reference` does not import
  `gcf_assignment` — the build would otherwise depend on the query path, which
  already depends on the manifest.
- **Coverage.** Inputs in must equal parsed plus excluded. Raise a recorded
  issue when the dropped fraction is material. The manifest must carry
  `excluded_records`, `family_member_record_count` and `parsed_without_family`.

Test both on the synthetic reference build already in `tests/test_gcf.py`.

### 6. Record resolving power per class

BiG-SLiCE scores on biosynthetic Pfam domain hits. Domain-rich classes produce
dense feature vectors; domain-poor classes produce sparse vectors whose
distances are less stable. One global threshold therefore does not carry one
meaning.

Make the calibration output carry per-class support counts as the operator-facing
diagnostic — that part is built. The *gating* is keyed on `domain_features`, not on a
class label: the harness measures the feature count below which known-correct and
known-unrelated distances stop separating, records it in `reference.json`, and a unit
below it reports **uncalibrated** rather than a confident accept or reject.

A class name would only be a proxy for the sparse vector that actually destabilises the
distance, and matching antiSMASH product names to MIBiG class names needs a hand-written
mapping — biology data in the engine, which is out of bounds. Measure the cause.

Where resolution is poor, prefer KnownClusterBlast evidence, which compares gene content
rather than domain counts. Never widen the global cutoff to accommodate one class.

For any class the harness shows as poorly resolved, the diagnostic is always
the same — query the reference member directly and compare it with the genome's
locus:

- Member returns its own family at near zero but the genome's locus does not →
  the loci genuinely differ in domain content. A real negative, not a bug.
- Member cannot return its own family → the fault is the reference build or the
  feature representation, which task 5 should already have caught.

---

## Part 2 — Add

Tasks 8, 7 and 9 are **built and tested**; they are kept below as the record of what
those stages do. Tasks 10 onward are the remaining work, rewritten in Nov 2026 against
`reports/BGC characterisation tool landscape.md`.

Build 10 → 11 → 12 → 13 → 14, then the measurements 15 and 16. Tasks 10 and 11 need no
new tool, no dependency and no network: they read output already being parsed and
discarded, and between them they fix the pipeline's worst problem and add its most
concrete chemistry. Neither waits on Colab validation. Task 12 onward adds software and
should follow a clean run.

The shape of every external addition stays the same as `run_antismash(saved_results=...)`:
the engine reads output the operator saved. No subprocess, no version pin, no pickle.
External calls land in `region["annotations"]` as facts in the existing shape, and
nothing in `_decide`, `calibration.py` or `review._verdict` reads them — a functional call
that enters a decision ladder stops being downstream, and at that point it does confound.
Report it beside the decision, never inside it.

### 8. Surface the chemistry already parsed

Do this first. `antismash_evidence.py` already extracts A-domain substrate calls,
consensus and trans-AT calls, and polymer/SMILES scaffold predictions per region. None of
it reaches `summary.csv` or the pair comparison. Wire it into both, marking each value as
unknown, from a characterised homolog, or a model call. Zero new dependencies.

These are the facts task 7 needs: what separates a rediscovery from an analog is almost
never the distance, it is one adenylation domain selecting a different residue or one
tailoring enzyme present on one side and absent on the other. Surface them in a form the
comparison can cite per gene, not as a single collapsed string per region.

This changes the `summary.csv` schema, so update `README.md` and `COLAB_RUNTIME.md` in
the same change rather than leaving new columns undocumented.

### 7. Findings store and two-BGC review

Unblocked by the completed retrieval work. Scope:

- One `findings` table keyed by `isolate_id`, `genome_sha256` and `locus_id`,
  with `sample_id` when the finding came from a measured sample, plus finding
  kind, evidence strength, source pointer and result. Reject references to
  unknown loci rather than manufacturing links.
- `register-finding` on the existing `python -m npkey.project` CLI.
- `python -m npkey.review PROJECT.sqlite EVIDENCE.json --out candidate_review.csv`,
  one row per reviewed pair: query and neighbour IDs, scopes, coverage,
  relevant differences, source finding IDs, decision and reason.
- An ordered decision list, not an aggregate score: incomplete or ambiguous
  core coverage takes precedence and yields `unresolved`; comparable loci with
  a credible module or tailoring difference yield `possible_analog`; comparable
  loci without such a difference but with documented chemistry on the neighbour
  yield `check_rediscovery`; otherwise `related_only`. Add a state for
  `assigned_family_has_no_reference_members`.
- Keep measured findings distinguishable from predicted ones at all times.

Keep findings keyed to the assembly they were observed on. **Do not build an
ID-migration layer** — a new assembly reaches its own earlier findings through
the sequence search, as `prior_genome_same_isolate`.

The decision list is fixed; implement it in this order and do not turn it into a score:

1. Core coverage incomplete or ambiguous — the locus runs off a contig edge, or the
   compared spans do not cover the same core — yields `unresolved`. This takes
   precedence over everything else. A truncated locus cannot be told apart from one
   genuinely missing a module, and if truncation can produce `possible_analog` then
   contig breaks become a novel-compound generator.
2. Comparable loci with a credible module or tailoring difference — a disagreeing
   substrate call, or a tailoring gene present on one side only — yield
   `possible_analog`.
3. Comparable loci without such a difference, but with documented chemistry on the
   neighbour, yield `check_rediscovery`.
4. Otherwise `related_only`.
5. `assigned_family_has_no_reference_members` gets its own state: the assignment is real
   and there is simply no documented chemistry to compare against.

Record which step fired, so a verdict can always be traced to the fact that produced it.

**Done when:** three fixture cases reach the intended decisions — an exact
rediscovery, a credible analog, and a locus truncated at a contig break.

### 9. Keep the coordinates, not just the scalar

The query database BiG-SLiCE returns carries `bgc_features`: a sparse vector per BGC over
its biosynthetic domain HMMs. That is the space every distance is computed in, and the
engine currently reads one number out of it (`domain_features`) and discards the rest.

Persist, per comparison unit: the distance to each of the N nearest reference families,
and the feature vector itself with domain names resolved from the reference's own `hmm`
table. Raise the default `ranks` so the profile is more than three numbers, and document
the cost in `README.md`.

This makes collection-level questions answerable without re-running anything: which unit
is farthest from everything documented, which units across isolates are near-duplicates
of each other, which isolate covers space the others do not. Axes are named reference
families and named domains, so a position can be read as a sentence.

**Do not** add a projection, a plot, a viewer, or a graph database. A 2-D embedding of a
sparse high-dimensional space invents neighbourhoods that are not in the data, and a
decision made from positions in such a plot is a decision made from the projection.
The engine emits coordinates and distances; anything visual happens outside it.

**Done when:** a completed run's ledger holds each unit's distance profile and feature
vector, and reruns on identical inputs stay byte-identical.

### 10. Promote KnownClusterBlast to a co-primary axis — BUILT

Do this first. It is the cheapest task in the plan and it fixes the most important
problem: the best-measured chemistry proxy available is already parsed and is sitting in
`summary.csv` as a secondary column while the worst-measured one drives the decisions.

`antismash_evidence.py` already reads `antismash.modules.clusterblast` → `knowncluster`
and keeps `similarity`, `core_gene_hits` and `pairings` per ranked hit. Nothing new needs
parsing. What needs to change is standing: KnownClusterBlast similarity goes beside the
BiG-SLiCE distance everywhere the distance appears — ledger row, CSV, review — and the
two are read together rather than one being the finding and the other a footnote.

Where they disagree sharply on the same locus, that locus is the interesting one and
should say so: BiG-SLiCE sees domain composition with no gene-order term at all, and
KnownClusterBlast sees homology to a specific characterised cluster. A high
KnownClusterBlast similarity with a large BiG-SLiCE distance usually means a real
relative that the domain vector missed.

One honest limit to record beside it: KnownClusterBlast's lead is partly artefactual — it
omits pairs below a homology threshold, and in one documented case it scored 100% in one
query direction and 31% in the reverse, against a true product Tanimoto of 0.09. It is
the least bad measure, not a good one. Neither metric explains more than a quarter of the
variance in actual product similarity.

**Done when:** both numbers appear side by side in the CSV and the ledger, and a run
reports how many loci the two measures disagree on.

### 11. Extract the RiPP masses antiSMASH already computes — BUILT

The highest-value task in the plan, and it needs no new tool, no dependency and no
network. antiSMASH 8's RiPP modules already compute candidate masses and throw them away
at our parser boundary.

The `Prepeptide` class in `antismash/common/secmet/features/prepeptide.py` is shared
across lanthipeptides, thiopeptides, lassopeptides and sactipeptides, so **one extractor
covers all four classes**. Its `to_json()` emits `leader`, `core`, `tail`,
`peptide_class`, `peptide_subclass`, `monoisotopic_mass`, `molecular_weight`,
`alternative_weights`, `location`, `score`, `locus_tag`, `tool` and `detailed_info`. The
walk is `records[].modules[<ripp module>]["motifs"]` — a dict keyed by locus — which is
structurally parallel to the `antismash.modules.nrps_pks` walk already implemented.

`alternative_weights` is a **list**, so model each prediction as a *set* of candidate
masses, not one value. Carry the core peptide sequence with it: for a RiPP the precursor
largely is the structure, which is why this class is legible in a way NRPS/PKS is not.

This is the only place in the entire landscape where sequence yields a number that could
go into a mass spectrometer unchanged. It is the one output that stops being a prediction
the moment any MS data arrives.

Two caveats to record, not to fix. antiSMASH 8 dropped MEME/FIMO from the default tool
set, which degrades `rodeo_score` for exactly these four classes; and lassopeptide
precursor calling was deliberately made less generous in v8, so v7 counts will not
reproduce.

For NRPS/PKS, **no tool emits a mass as a first-class output**. Summing monomer masses
from the `polymer` string gives a scaffold mass systematically below the true compound by
an unknown amount — every methylation, halogenation and glycosylation is missing. Compute
it if useful as an explicitly labelled **lower bound and size statistic**; never use it as
a search key. Also flag in output that antiSMASH's `ordering` assumes colinearity, which
fails for trans-AT and iterative systems — a quiet soft spot in what is already extracted.

**Done when:** every RiPP region in a run carries its core sequence, peptide class and
full candidate-mass set, and a per-genome candidate mass list falls out of the CSV.

### 12. Add BiG-SCAPE 2.0 for the collection-level view — READER BUILT, RUN PENDING

BiG-SCAPE 2.0 and BiG-SLiCE 2.0 were released together in *Nature Communications*
17:2000 on 24 January 2026. **The scaling argument that justified choosing BiG-SLiCE is
gone**: up to ~10,000 input files their runtimes are comparable, and a few hundred genomes
yields roughly 3,000–10,000 BGCs. At cutoff 0.5 BiG-SCAPE is the second-best chemistry
predictor measured (ρ = 0.40 against BiG-SLiCE's −0.19).

It answers what BiG-SLiCE structurally cannot. Its distance combines a Jaccard index over
domain types, **an Adjacency Index over adjacent domain pairs — a synteny term BiG-SLiCE
lacks entirely** — and domain sequence similarity. Two clusters with identical domain
content but rearranged gene order are indistinguishable to BiG-SLiCE and separated by
BiG-SCAPE, and rearrangement often does change the product.

Input is the antiSMASH region GenBanks already written. Output is TSV plus SQLite plus
HTML with per-GCF phylogenies (which absorbs CORASON, now stale as a standalone). Join by
region GenBank filename. Keep it in its own distance namespace — never merge BiG-SCAPE
and BiG-SLiCE numbers into one column.

Two traps: do **not** run with `--mix`, which collapses all BGCs into one all-vs-all bin
and is the main way to make this expensive; and 2.0 defaults every class to the `mix`
*weight* distribution where 1.x tuned weights per class, so published 1.x cutoffs do not
transfer.

**Reader built** (`npkey/bigscape_results.py`). Schema read off the 2.0.1 source; the output
writer is byte-identical across the whole 2.0.x line. Corrections to what this task
originally assumed:

- **The default cutoff is 0.3, not 0.5.** 1.x defaulted to a list spanning 0.30–0.80; 2.0
  takes a single `--gcf-cutoffs 0.3`. The benchmark figure quoted above is at 0.5, so say
  which cutoff is meant whenever the number is used.
- **Read the SQLite database, not the TSVs.** The TSVs round every number to two decimals,
  and `distance`/`jaccard`/`adjacency`/`dss` only exist at full precision in the database.
  Cutoff values render as `c0.3`, not 1.x's `c0.30`.
- **The join key is the region GenBank filename**, which this pipeline already stores per
  region as `bgc_path`. BiG-SCAPE never keys on the GenBank record id or accession.
- **A family id means nothing on its own**: ids are unique only within one (run, cutoff,
  bin\_label), a reused database accumulates runs, and the reader therefore refuses to guess
  when more than one combination matches.
- Needs `Pfam-A.hmm` (`-p`) and FastTree, the latter avoidable with `--no-trees`. Output
  directories carry a timestamp in their name, always.
- The three component scores are *similarities* while `distance` is a distance — opposite
  polarity. Kept in separate fields for that reason.

**Done when:** the collection has a genome→GCF table from BiG-SCAPE sitting beside the
BiG-SLiCE distances, and near-duplicate loci across isolates are identifiable from it.

### 13. Collection-level readout — BUILT

With task 12's table in hand this is a few dozen lines and no new tool. The readout:

- A **GCF accumulation curve with a Chao1 asymptote** — is further isolation still paying
  off, or is the collection saturating? No standard implementation exists; studies do it
  ad hoc over the Hill-numbers framework.
- GCF counts split into singleton / low-abundance / widespread.
- Each GCF's banded BiG-SLiCE distance beside its best KnownClusterBlast similarity.
- The contig-edge fraction reported next to both.

**Flag redundancy, never collapse it.** Martinet et al. 2020 studied 18 *S. lunaelactis*
strains at 98–100% ANI — which any dereplication step treats as one organism — and found
only 18 of 42 BGCs conserved, with the type strain never the top producer of any
compound. Their words: "strain prioritization can certainly prevent the utilization of
the best naturally engineered producers." For closely related isolates from one source,
which is exactly the coral-symbiont case, near-identical genomes are not interchangeable.

One framing caution: *Salinispora* yields 305 GCFs against 31 chemically characterised
compound families. A GCF count measures **genetic** biosynthetic diversity. Calling it
chemical space coverage overstates what the data supports. And no method found measures
*gaps* — everything available measures what is present.

### 14. ARTS, as an additive target hypothesis — READER BUILT, RUN PENDING

The one functional-prediction tool worth the integration cost, and the only one whose
signal BiG-SLiCE structurally cannot see. The canonical published 2025 bacterial
discovery pipeline is this project's stack plus exactly this step.

**What it tells you.** A bacterium making a compound that inhibits an essential protein
must protect its own copy, usually by carrying a duplicated resistant paralog near the
cluster. So a duplicated housekeeping gene inside a BGC reads as *"this cluster's product
probably inhibits this protein"* — a target hypothesis, which is the kind of claim
sequence can actually support. ARTS tests four criteria: duplication against a phylum
baseline, BGC proximity, phylogenetic incongruence, and a known-resistance HMM hit.

**Why it is independent.** Duplication and incongruence are computed over the genome's
housekeeping-gene complement, not over cluster enzymes. A duplicated *gyrB* or *fabB*
inside a region moves the GCF distance essentially not at all while being the whole ARTS
signal. Two loci with identical BiG-SLiCE vectors can differ completely in ARTS status.

**Integration specifics.** Local CLI, GPLv3: `python artspipeline1.py [options] input
refdir`, taking a GenBank file or an existing antiSMASH JSON. Feed it the antiSMASH 8
output already produced, so region coordinates stay identical between the two tools.
Outputs paired TSV and JSON in `<resultdir>/tables/`: `coretable`, `duptable`,
`bgctable`, `knownhits`.

**The join is by interval overlap on (contig, start, end).** ARTS does not key on locus
tags — it parses IDs out of a pipe-delimited FASTA header and labels clusters with its own
`cluster-N` numbering, and its own proximity test is a raw coordinate overlap. There is a
`locus_to_region.pickle` that would give a clean join; it is a version-fragile pickle and
is not an interface. Prefer the TSVs: `duptable.json` truncates its last row. The TSV
column headers are undocumented everywhere, so the first task is one run and a look.

**Risks.** ARTS 2.0 (2020) is the last peer-reviewed release and targets antiSMASH 6, so
the antiSMASH 8 JSON path is untested and is the main risk — test it early. The fallback,
letting ARTS run its own antiSMASH, costs coordinate drift. Drop the phylogeny step on a
first pass; it dominates runtime. Reference sets are per-phylum, so select by GTDB phylum,
not habitat: Alphaproteobacteria, Gammaproteobacteria and Actinomycetota are well served,
and anything landing in the coarse "Group" sets is low-confidence.

**Reader built** (`npkey/arts_results.py`), with corrections read off the source of both the
2.0-era Bitbucket tree and the 3.0b2 GitHub tree. These change how the tool must be run:

- **Use the GitHub 3.0b2 code, not the 2.0 release.** The ARTS 2.0 parser recognises only
  antiSMASH 4's `Cluster number:` note and has no handling for `region` features at all, so
  it reads **zero clusters** from antiSMASH 5+ output. Only the 2024 GitHub tree parses
  regions. This is the single most expensive thing to discover by running it.
- **Feed it the antiSMASH JSON, not the GenBank.** In 3.0b2 the GenBank branch calls a
  function that exists only as a commented-out block, so an antiSMASH `.gbk` passed without
  `-ras` raises `NameError` outside any `try`. The JSON path works but re-runs antiSMASH in
  `--reuse-results` mode, so `-asp` is still required and **the antiSMASH binary must be the
  same version that produced the JSON**.
- **Coordinates come from `<input>.clust.tsv`**, whose columns are `#cluster_number`,
  `product`, `scaffold/record_number`, `start`, `end` — contig, start and end as separate
  fields. `bgctable.tsv` has the same numbers as one `"start - end"` string; the clust file
  avoids that. Both sides are Biopython 0-based half-open, so overlap compares directly.
- **Cluster labels are `cluster-<record>_<region>`** for antiSMASH ≥5, not `cluster-N`. The
  `cluster-N` form is antiSMASH 4 only. Treat the suffix as opaque.
- **Criteria are the strings `Yes` / `No` / `N/A` in `coretable.tsv`**, and `N/A` means the
  step did not run — not a negative result. Only `Yes` counts; `N/A` must never be scored
  as a failure, which is the same additive rule as the absence of a hit.
- Disable phylogeny by **omitting `phyl` from `-opt`** — there is no `--no-phylogeny` flag,
  and the README's `-opt 'phly'` example is a typo that silently disables it.
- `duptable.json` **drops its last row**; read `duptable.tsv`. `bgctable.tsv`'s gene list is
  a Python `repr`, not JSON, so `bgctable.json` is read instead.
- Every table write sits inside a bare `try/except` that only logs, so **a failed stage
  yields missing files rather than a non-zero exit.** Check the files exist.
- Only the `actinobacteria` reference ships with the repo; every other phylum is a separate
  ~2.2 GB download. ARTS has had no code commit since March 2024.

**Additive only, and this is not negotiable.** A hit is real information; an absence is
almost none. Target-directed mining sees one of three self-protection strategies, and is
blind by mechanism to siderophores, quorum-sensing molecules, membrane-active
lipopeptides, pigments — and most importantly here, **cytotoxins acting on
eukaryote-specific targets, because the producer has no homolog to protect**. That is a
large fraction of interesting marine natural products. Never penalise a cluster for
having no ARTS hit.

Expect roughly one gene model hitting three or more criteria per genome, so a few hundred
top-tier candidates across the collection. Be aware that no false-positive rate,
precision or recall has ever been published for ARTS by anyone, and that one independent
group reported "a large number of false positives" without quantifying it.

Do **not** substitute a plain CARD or AMRFinderPlus scan. Resistance genes appear in ~52%
of BGCs in marine genomes, 59% of them efflux pumps; a signal present in half of all
clusters cannot rank them. ARTS's value is the duplication-against-a-taxon-baseline test,
which is roughly fiftyfold more selective.

### 17. Make the output readable — BUILT

Added after the readers, because they produced information that reached no file a person
opens. Two gaps closed: `summary.csv` was 40 columns with no bottom line and its nearest
thing to a verdict (`gcf_decision`) describes the *instrument*, not the biology — its normal
value `uncalibrated` reads like a failure to anyone who has not read this document. And
roughly 97% of loci carry the same three uninformative answers, so whatever is interesting
was buried.

`npkey/readout.py` assembles facts already computed into one sentence per locus, carried in
a `readout` column:

> `contig_2 region 5: NRPS/T1PKS, 52.0 kb, complete. Orphan band (distance 0.81, cutoff 0.4).
> No characterised relative found. ARTS: gyrB: DNA gyrase subunit B (duplication, bgc
> proximity, phylogeny), 3 of 4 criteria.`

Completeness is named every time, because a truncated locus has fewer domains and so sits
further from everything — a distance quoted without that caveat is the most misleading
number this pipeline produces.

Beside it, `shortlist.csv` holds only the loci at least one named statement is true of: a
characterised relative the distance missed, a RiPP that produced a searchable mass, an ARTS
target hypothesis at two or more criteria, or both measures agreeing the locus is already
known. **A filter, not a score** — it does not rank, does not order by any measure, and
names its reason on every row, which keeps it consistent with the decision above that
distance is banded and never ranked on. Two of the four reasons point *away* from a locus;
dereplication is what this pipeline is actually good at.

ARTS also reaches `summary.csv` now (`arts_criteria_met`, `arts_criteria`,
`arts_core_genes`) and `main.py` takes an `arts_dir`, applied after the measurement so that
nothing in the assignment, the calibration or the review verdict can read it. A blank ARTS
cell is an absent run, never a negative result.

**Still missing:** the sentence cannot say "present in 1 of 12 isolates", because a run sees
one genome. That line belongs in the collection report once task 12 has been run.

### 15. Measure the fragmentation penalty — AFTER RUNS, NOT BEFORE

The most decisive number missing from the literature, and it is generated from data this
project already has.

On a short-read draft of a known organism, **not one called BGC was complete and not one
reference cluster was recovered within a single contig**; mean called length collapsed
from 37.4 kbp to 5.7 kbp, and BGC counts *rose* purely from long clusters splitting.
35% of BGCs in the 1.2-million-BGC global survey were contig-edge.

A truncated BGC genuinely has fewer domains, so a sparser vector, so a larger distance to
every centroid. **Fragmentation manufactures false novelty, one-directionally** — and it
lands disproportionately in the bin that looks most interesting. No tool corrects for it
and no fragmentation penalty has been published for either BiG-SLiCE or BiG-SCAPE.

The experiment: take complete, non-contig-edge regions from the collection, truncate them
in silico at varying fractions, re-run feature extraction, and measure how far the
distance moves. That says how much of the collection's apparent novelty is assembly
quality. It is also the decisive experiment before any second detector is considered.

`contig_edge` is already carried per region; it should appear beside every distance, and
a high-novelty call on a contig-edge locus should read as provisional.

### 16. Other local experiments worth running — AFTER RUNS, NOT BEFORE

All run on data the pipeline already produces, and each settles a question the literature
leaves open.

- **Product-class concordance.** For loci where antiSMASH gives a confident rule-based
  class and BiG-SLiCE a confident family, count three-way agreement with any ML
  product-class model. ~95% agreement settles the redundancy question with evidence
  rather than argument, and the model gets dropped.
- **Similarity-stratified confidence.** Bin loci by KnownClusterBlast identity and check
  whether a predictor's confidence collapses in the distant bins. If it does, the tool is
  re-reporting homology, not generalising. This reproduces the single best validation
  design in this literature (NPF's own).
- **ARTS versus BiG-SLiCE independence, measured.** The independence argument above is
  mechanistic, not empirical — nobody has correlated ARTS criteria hits against GCF
  distance across a genome set. Cheap here, and publishable.
- **The self-resistance recall ceiling.** What fraction of known bioactive MIBiG 4.0 BGCs
  carry a duplicated-target resistance gene? That is the upper bound on what
  target-directed mining can ever find. No source quantifies it.
- **BiG-SCAPE 2.0's Benchmark workflow accepts a BiG-SLiCE run as input** — the supported
  route to compare the two metrics on this collection's own data.

---

## Part 3 — Do not build

- **Drug-likeness scoring on predicted structures.** On 80 known polyketide clusters from
  MIBiG, antiSMASH and PRISM each recovered **zero** structures exactly; best-case
  similarity was Tanimoto 0.65. Molecular weight, cLogP and polar surface area are
  dominated by precisely the tailoring chemistry a predicted scaffold omits — one missing
  sugar is ~162 Da and a large PSA shift while barely moving a fingerprint Tanimoto. So a
  respectable Tanimoto is fully compatible with meaningless Lipinski output. Separately,
  bacterial NRPS/PKS products sit in "beyond rule of 5" space and Ro5 would preferentially
  discard glycopeptides, macrolides and lipopeptides — the most interesting antibacterials
  there are. If a chemistry-derived metric is ever wanted, NP-likeness is the only
  tolerable candidate, because it scores scaffold character rather than additive
  whole-molecule properties. Never threshold on it.
- **DeepBGC's activity classifier.** Mean AUC 0.603, mean recall 0.310, trained on 370
  BGCs; antifungal recall 0.073. Simultaneously the least accurate and most redundant
  model in the landscape.
- **DeepBGC / BiGCARP / BGC-MAC / BGCat product-class models.** All four are supervised
  re-reads of a vector the pipeline already computes, and their class labels duplicate
  antiSMASH's rule-based call. BGC-Bench — an external benchmark from a group with no tool
  of its own to defend, accepted at NeurIPS 2026 — concludes that "no single representation
  dominates" and "pretrained encoders do not consistently outperform other representations."
  BGCat is the one to watch, but it emits rank-ordered class indices rather than
  probabilities and publishes no metrics.
- **PRISM 4.** Hosted web service under commercial control, no documented batch API, no
  stated licence, patented. Does not emit masses. An earlier version of this plan listed
  PRISM masses as a task; that was wrong on the facts.
- **"BGC-MLM."** No tool appears to exist under that name. An earlier version of this plan
  banned it as though it did. The real language-model line is BiGCARP → BGC-MAC → BGCat.
- **NPBdetect**, except as disposable triage. Peer-reviewed (*JCIM* 2025) and the most
  deployable of the classifiers — antiSMASH 7 GenBank in, one CSV out, Docker, MIT,
  CPU-only — but its own authors report surfactant, antiprotozoal and antiviral essentially
  undetected and inhibitor's ROC resembling a random classifier, and its precision trails
  NPF's on every shared class. Four of eight classes are noise.
- **BiG-FAM as an automated step.** Web form keyed on an antiSMASH job ID, no API, and its
  GCF models were built with BiG-SLiCE **v1.0 at Euclidean T=900** — numerically
  incompatible with v2's 0–2 cosine scale. To ask "far from everything *observed*" rather
  than "far from everything *characterised*", the route is a locally assembled second
  reference tier: public genomes from the relevant genera clustered on the same v2 metric.
  The informative quadrant is far from both.
- **BiG-MAP** (three of four modules need reads; its family module is superseded by
  BiG-SCAPE 2.0's Dereplicate workflow) and **standalone CORASON** (Docker image ~5 years
  stale; absorbed into BiG-SCAPE 2.0's output).
- **clinker** as a collection tool. Its author states the alignment stage "will scale very
  poorly"; it is a figure tool for 5–30 chosen loci.
- **Parallel BGC callers: GECCO, DeepBGC's detector, SanntiS, MAG and FASTA intake.**
  Deferred until the current pipeline is validated on real genomes, and then only with the
  fragmentation penalty from task 15 measured first. The mechanism matters: detectors call
  boundaries that differ roughly two-fold on the same genome (antiSMASH mean 37.4 kbp,
  GECCO 19.4, DeepBGC 16.8), and a shorter region carries fewer domains, so **the same
  locus called by GECCO looks more novel than when called by antiSMASH** — a false-novelty
  generator. GECCO's own documentation confirms BiG-SLiCE always marks GECCO-derived BGCs
  as fragmented. On the one independent genome tested GECCO contributed exactly one unique
  BGC of twelve, while antiSMASH kept 16 unique. If one is ever added, its output lives in
  a separate distance namespace, never merged into one GCF table.
  Do not use `--antismash-sideload`: the documentation does not state whether a sideloaded
  area extends region coordinates, and it **silently ignores** annotations whose record
  name does not match — a real hazard for draft assemblies.
  **The one permitted use is a report:** run a second caller independently and count the
  regions it calls that no antiSMASH region overlaps. That audits what the rule set misses.
  A count and a coordinate list for manual follow-up — never a locus entering the
  measurement.
- **Kawano et al.'s bgc-transformer** (*PLOS Comput Biol*, Feb 2026). Identified: a RoBERTa
  masked language model over Pfam-domain tokens for *designing* artificial BGCs, trained on
  239,021 antiSMASH regions and evaluated against antiSMASH's own class labels — circular
  for detection. Not a parallel caller. Its only defensible use here would be as an
  alternative embedding experiment.
- **NPBDetect-style antiSMASH 7 dependencies** generally. The parser hard-fails anything
  that is not schema 4 and version 8; a compatibility layer is not worth it.
- **ESM-2 as a general BGC embedding.** BGC-Bench (an independent group with no tool of its
  own to defend) found pretrained protein-language-model encoders do not consistently beat
  plain compositional baselines. For a pipeline that already holds a composition vector that
  is close to a direct statement that the increment is small. So: no whole-BGC embedding, and
  no embedding-derived distance beside the two already here.
  **But that finding does not cover the one use worth keeping open**, which is a different
  question: not classification, but *within-family resolution*. A domain vector sees
  "adenylation domain: present". Substrate choice lives in roughly ten residues lining the
  binding pocket, so two clusters differing in exactly the residues that set the product are
  the same cluster to BiG-SLiCE, by construction. The narrow experiment — take loci BiG-SLiCE
  called identical, embed only their A-domains, ask whether they separate — is untested by
  BGC-Bench and belongs in task 16, because it can only run on loci a real run has already
  called identical. Note that **task 12 closes part of this gap for free**: BiG-SCAPE's third
  term is a domain *sequence* similarity, an alignment within each domain rather than an
  embedding, needing no GPU. Do task 12 and look at the result before reaching for ESM-2.
- **No atlas import, workflow scheduler, graph database, or model adapter framework.**

---

## What the pipeline can honestly say

The strongest defensible statement about one locus is negative, reference-relative and
version-stamped:

> antiSMASH 8 predicts a BGC of class *X* here. Its domain composition places it at
> BiG-SLiCE 2.0 distance *D* from the nearest MIBiG 4.0 family centroid — the *p*th
> percentile among loci of the same class from the same genus in this collection. The
> nearest characterised family is *F*, encoding *C*, at KnownClusterBlast similarity *S*%.
> No characterised cluster in MIBiG 4.0 matches this locus. The region is
> [complete / contig-edge-truncated].

What it deliberately does not say: that the product is novel, that it differs from *C*,
that any product is made at all, or that it has activity.

Three things to keep in view while building the rest.

**"Far from MIBiG" is the default state, not a finding.** MIBiG 4.0 holds 3,059 entries
against an estimated >90,000 bacterial GCFs. Observed base rates run from ~54% to ~97%
"novel" depending entirely on threshold and reference choice — a spread driven by the
cutoff, not by biology. When the base rate approaches 1, novelty has almost no
discriminating power.

**The coral-symbiont premise is partly circular.** Novelty is defined as distance from
MIBiG; MIBiG is built overwhelmingly from well-studied terrestrial taxa; so any
understudied lineage scores novel by construction. No study was found comparing
marine or symbiont novelty rates against soil Actinobacteria with matched methods,
database version and threshold. The one large per-genome ranking available does not
favour marine symbionts. Non-marine isolates in the collection should compete on equal
terms.

**Nothing has ever been discovered by a distance.** Every bacterial success in the
retrievable literature was won by a mechanistic hook — a resistant target copy, a
precursor peptide motif, an enzyme signature. No case was found between 2021 and 2026
where BiG-SLiCE distance alone selected a cluster that yielded an isolated novel compound.
Heterologous expression of prioritised clusters succeeds 11–32% of the time, so a
shortlist needs to be ten to twenty deep to expect one hit — which is only affordable if
the shortlist criterion is mechanistic rather than distance-based.

Full evidence, with citations, in `reports/BGC characterisation tool landscape.md`.
