# BGC Comparison and Gene Cluster Family (GCF) Tooling

Scope: tools for comparing BGCs to each other and grouping them into GCFs, assessed for a private collection of several hundred bacterial genomes (~3,000–10,000 BGCs), where a BiG-SLiCE 2.0 QUERY-mode pipeline against frozen MIBiG 4.0 already exists.

**The single most important finding for this assignment:** BiG-SCAPE 2.0 and BiG-SLiCE 2.0 were released together and described in one paper — Kautsar/Terlouw et al., *"BiG-SCAPE 2.0 and BiG-SLiCE 2.0: scalable, accurate and interactive sequence clustering of metabolic gene clusters"*, **Nature Communications 17:2000 (2026)**, DOI [10.1038/s41467-026-68733-5](https://www.nature.com/articles/s41467-026-68733-5), preprint [bioRxiv 2025.08.20.671210](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full). Most pre-2026 advice about these tools (especially "BiG-SCAPE doesn't scale") is now out of date. Nature Index lists the publication date as 2026-01-24 ([Nature Index record](https://www.nature.com/nature-index/article/10.1038/s41467-026-68733-5)).

---

## Key Question 1: For each tool — exact inputs, exact outputs, parseability, and status

### Takeaway

BiG-SCAPE 2.0 is now the clear default for a collection of this size: it takes antiSMASH GenBanks, emits TSV + SQLite + HTML, and at ≤10,000 records runs in time comparable to BiG-SLiCE. Every tool here except clinker consumes antiSMASH GenBank directories; all produce stable parseable text except CORASON (SVG/Newick) and clinker (HTML/JSON, though it has a TSV matrix option).

### Cited Findings

**BiG-SCAPE 2.0**

- Status: complete Python rewrite, not a patch of 1.x. The authors state they chose to "start from zero" with modularity and interoperability as design principles — [Springer Nature Research Communities, Behind the Paper, 18 Mar 2026](https://communities.springernature.com/posts/behind-the-paper-big-scape-2-0-and-big-slice-2-0-scalable-accurate-and-interactive-sequence-clustering-of-metabolic-gene-clusters)
- Release trail (search-derived, Zenodo deposits): pre-release v2.0.0-beta.1 published 9 Dec 2025 ([Zenodo 17865734](https://zenodo.org/records/17865734), [Zenodo 17865391](https://zenodo.org/records/17865391)); v2.0.2 dated 3 Feb 2026 ([Zenodo 18470863](https://zenodo.org/records/18470863)); v2.0.3 dated 1 Apr 2026 ([Zenodo 17865391/latest](https://zenodo.org/records/17865391/latest)). The GitHub Releases page rendered empty when fetched — [github.com/medema-group/BiG-SCAPE](https://github.com/medema-group/BiG-SCAPE)
- **Four workflows**, documented on the wiki: **Cluster** (main GCF clustering; equivalent to BiG-SCAPE 1's `bigscape.py`), **Query** (one-vs-all: finds BGCs similar to a user-supplied query BGC/.gbk), **Dereplicate** (protein-sequence redundancy removal using sourmash branchwater), **Benchmark** (compares a BiG-SCAPE 2 Cluster run, a BiG-SCAPE 1 run, *or a BiG-SLiCE run* against user-provided BGC-to-GCF assignments, via V-measure) — [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki), [bioRxiv preprint](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- Input: antiSMASH-processed GenBank files, plus reference BGC GenBanks (user-defined, MIBiG, or both). `--force-gbk` accepts minimal GenBank files but disables antiSMASH-dependent features — [GitHub README](https://github.com/medema-group/BiG-SCAPE), [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- Output: tab-delimited files; a **SQLite database storing all generated results**; an HTML visualisation with the BGC similarity network and **CORASON-like multi-locus phylogenies for each GCF** — [GitHub README](https://github.com/medema-group/BiG-SCAPE)
- The SQLite database enables reuse across runs (incremental re-analysis as the collection grows) — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- GCCs (gene cluster clans) are **no longer computed** in 2.0 — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- antiSMASH record hierarchy is explicit: region → candidate cluster → protocluster (protocore + flanking neighbourhood). Any level can be the working record; "topological links" (dashed edges) connect records from the same region — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

**BiG-SLiCE 2.0**

- Version 2.0.0; GitHub releases list v2.0.0rc (02 Mar), v2.0.0 (05 Mar), v2.0.1 (20 Nov, bugfix), v2.0.2 (11 Aug, adds antiSMASH 8 support, latest). The releases page shows day/month only, no years — [github.com/medema-group/bigslice/releases](https://github.com/medema-group/bigslice/releases)
- Two modes: **clustering** (default) `bigslice -i <input_folder> <output_folder>`; **query** `bigslice --query <antismash_output_folder> --n_ranks <int> <output_folder>`, which queries the latest clustering result in the output folder — [GitHub README](https://github.com/medema-group/bigslice)
- Output: SQLite3 database; TSV tables of BGCs and GCFs via `--export-csv` (added in v2.0.0); an interactive Flask web app via `start_server.sh` — [GitHub README](https://github.com/medema-group/bigslice), [releases](https://github.com/medema-group/bigslice/releases)
- Non-antiSMASH BGCs (ClusterFinder, DeepBGC, manually refined borders) can be converted with a provided script taking a genome GenBank plus a comma-separated descriptor file — [GitHub README](https://github.com/medema-group/bigslice)
- Parameters: `--threshold` default **300**, mutually exclusive with `--threshold_pct` (default -1, off); `-1` disables thresholding. `--n_ranks` default **5**. `--complete` uses only antiSMASH >4.2 BGCs with `on_contig_edge = False` when building GCF models. `-t/--num_threads` default **56**. `--query` takes a folder of antiSMASH or MIBiG GenBanks (`clusterXXX.gbk`, `regionXXX.gbk`, `BGCXXXXXXX.gbk`) with `--query_name` — [bigslice wiki, Program parameters](https://github.com/medema-group/bigslice/wiki/Program-parameters)

**BiG-FAM**

- Kautsar et al., *Nucleic Acids Research* 49(D1), published online 2020-10-03, DOI 10.1093/nar/gkaa812 — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- Contents: **29,955 GCFs** covering **1,225,071 BGCs** from **209,206** genomes and MAGs — 188,622 genomes from NCBI RefSeq/GenBank (181,521 bacterial, 5,939 fungal, 1,162 archaeal) plus 20,584 MAGs — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- Built with **BiG-SLiCE v1.0, `--complete-only --threshold 900`**, BGCs predicted with antiSMASH v5.1.1 — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- Includes 1,910 experimentally characterised MIBiG 2.0 BGCs and cross-links to 1,910 MIBiG and 43,117 antiSMASH-DB entries as metadata — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- Query mechanism: users submit a **finished antiSMASH run by job ID**; BiG-FAM matches each BGC to precalculated GCFs. A 36-BGC genome was processed in under a minute. Matches under distance threshold 900 are highlighted. The paper does **not** describe direct file upload or an API; a REST API is listed as *planned* — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- BiG-FAM is explicitly **not a sequence database** and holds no nucleotide sequences; it links out to MIBiG and antiSMASH-DB — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- No update schedule or release history is given in the paper. Database Commons leaves "Last update" and "Version" fields empty, and a WUR test-site page shows a blank version field — [Database Commons entry](https://ngdc.cncb.ac.cn/databasecommons/database/id/7311), [big-fam-test.containers.wur.nl](https://big-fam-test.containers.wur.nl/home). Live site: [bigfam.bioinformatics.nl](https://bigfam.bioinformatics.nl/)

**CORASON**

- Published alongside BiG-SCAPE in *Nature Chemical Biology* (Navarro-Muñoz et al. 2020); preprint [bioRxiv 445270](https://www.biorxiv.org/content/10.1101/445270v1.full.pdf)
- Function: searches for gene clusters similar to a given one and, where they share a genomic core, sorts them phylogenetically by that core — [corason wiki](https://github.com/nselem/corason/wiki)
- Inputs: GenBank or RAST files (two modes). Outputs: **Newick trees, a core functional report, and SVG files** — [corason wiki](https://github.com/nselem/corason/wiki), [BiG-SCAPE/CORASON site](https://bigscape-corason.secondarymetabolites.org/)
- Distribution: GitHub, Docker (`nselem/corason`), and a beta conda container — [Docker Hub](https://hub.docker.com/r/nselem/corason), [Carpentries genome-mining lesson](https://carpentries-incubator.github.io/genome-mining/06-corason/index.html)
- Maintenance signal: the Docker Hub image was last updated roughly five years before this search, and the conda build is described as beta — [Docker Hub](https://hub.docker.com/r/nselem/corason), [Carpentries lesson](https://carpentries-incubator.github.io/genome-mining/06-corason/index.html)

**clinker**

- Gilchrist & Chooi, *Bioinformatics* (2020) — [github.com/gamcil/clinker](https://github.com/gamcil/clinker)
- Inputs: GenBank files; GFF3 files require a same-basename FASTA (.fa/.fsa/.fna/.fasta/.faa) in the same directory. Optional `-r` scaffold ranges and `-gf` gene-function CSV — [GitHub](https://github.com/gamcil/clinker)
- Outputs: alignment scores to terminal or to a file via `-o` (configurable delimiter and decimal places); interactive or static **HTML** plot (`-p`) with SVG export; **session JSON** (`-s`); **cluster similarity matrix** (`-mo`) — [GitHub](https://github.com/gamcil/clinker)
- Metric: all-vs-all pairwise protein alignments using **Biopython's PairwiseAligner** (local or global); links filtered by minimum sequence identity `-i`, **default 0.3** — [GitHub](https://github.com/gamcil/clinker)
- Repo state: MIT licence, 666 stars, 83 forks, 194 commits; Releases section empty in the fetched page; v0.0.28 referenced in the colour-map docs. Also hosted on the CAGECAT webserver — [GitHub](https://github.com/gamcil/clinker)

**BiG-MAP**

- Purpose: "profile the abundance and expression of a collection of gene clusters across metagenomic and metatranscriptomic data", plus differential abundance/expression testing between conditions — [github.com/medema-group/BiG-MAP](https://github.com/medema-group/BiG-MAP)
- Four modules: `bigmap-download` (SRA), `bigmap-family` (groups clusters into GCFs with MASH, optionally BiG-SCAPE), `bigmap-map` (bowtie2 read alignment → RPKM, coverage, core coverage), `bigmap-analyse` (normalise/filter, heatmaps, Kruskal-Wallis and fitZIG with Benjamini-Hochberg) — [GitHub](https://github.com/medema-group/BiG-MAP)
- Inputs: antiSMASH v5.0+ or gutSMASH output folders; metagenomic/metatranscriptomic reads (paired or unpaired); a tab-delimited run-ID-to-group metadata file — [GitHub](https://github.com/medema-group/BiG-MAP)
- Outputs: BED and FASTA of GCF representatives plus JSON dictionaries (family); BIOM abundance tables (map); PDF/EPS heatmaps and TSV results (analyse) — [GitHub](https://github.com/medema-group/BiG-MAP)
- Practical friction: requires Python 3.11+, R, fastq-dump, Mash, HMMER, Bowtie2, Samtools, Bedtools, biom, and optionally BiG-SCAPE 2.0.0+. "Only been tested on Ubuntu." No published releases; 14 open issues — [GitHub](https://github.com/medema-group/BiG-MAP)

### Inferences

- **BiG-SCAPE 2.0's output is the most engineer-friendly of the set.** A SQLite database plus TSV plus a documented schema page ("03. SQLite Database" on the wiki) is a far better integration target than parsing HTML or SVG. For a pipeline that already writes structured results, reading BiG-SCAPE's SQLite directly will be more stable than its TSVs across versions.
- **BiG-MAP is not relevant to a genomes-only use case** — confirmed. Three of its four modules require reads. Its only genomes-only component, `bigmap-family`, has effectively been absorbed into BiG-SCAPE 2.0: the preprint states the new Dereplicate workflow follows BiG-MAP, using sourmash branchwater. There is no reason to install BiG-MAP's heavy dependency stack for dereplication alone.
- **CORASON as a standalone tool is effectively deprecated for this purpose.** BiG-SCAPE 2.0 ships CORASON-like multi-locus phylogenies per GCF in its HTML output, and the standalone container has not been updated in years. Treat CORASON as a feature of BiG-SCAPE, not a separate pipeline step.
- **BiG-FAM cannot currently be automated.** Query is by antiSMASH job ID through a web form, with no API. For a few hundred genomes that is not a scriptable workflow.

### Gaps

- The exact years for the BiG-SLiCE release dates could not be confirmed — the GitHub releases page renders day and month only. Ordering implies v2.0.0 ≈ Mar 2025, v2.0.1 ≈ Nov 2025, v2.0.2 ≈ Aug 2026, but this is inference, not a sourced fact.
- Whether BiG-FAM has had any data refresh since the 2020 BiG-SLiCE v1.0 build could not be established from any source. The live site did not surface a version string in the material retrieved.
- clinker's current released version number could not be confirmed; the GitHub Releases section returned empty.
- The BiG-SCAPE 2.0 wiki's "03. SQLite Database", "13. Parameters" and "08. Defining the Comparable Region" subpages were not retrieved individually, so the exact table schema and the full parameter list are not captured here.

---

## Key Question 2: The distance metrics — definitions, and how each relates to BiG-SLiCE's membership_value

### Takeaway

BiG-SCAPE and BiG-SLiCE measure different things on different scales: BiG-SCAPE computes an explicit pairwise distance combining domain content, domain *order*, and domain sequence identity, while BiG-SLiCE computes a distance from a BGC to a *centroid* in a fixed domain-feature vector space with no synteny term at all. **No published numeric cross-comparison of the two distances exists** — the 2.0 paper compares them only by V-measure against curated GCFs and by final GCF counts.

### Cited Findings

**BiG-SCAPE distance components**

- Pairwise distance is "the weighted combination of the Jaccard, Adjacency Index (AI) and Domain Sequence Similarity (DSS) indices" — [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki)
- **Jaccard Index (JI):** the percentage of shared domain types — distinct shared domain types divided by total distinct domain types. **Adjacency Index (AI):** distinct shared *adjacent domain pairs* divided by total distinct domain pairs (this is the synteny term). **Domain Sequence Similarity (DSS):** sequence similarity of aligned domains per domain type, split into an anchor-domain and a non-anchor-domain component — [BiG-SCAPE wiki, Distance Calculation](https://github.com/medema-group/BiG-SCAPE/wiki/09.-Distance-Calculation)
- Anchor domains are core scaffold domains (e.g. for PKS and NRPS) that receive higher weight in DSS; the default list lives in `config.yml` and is user-editable — [BiG-SCAPE wiki, Distance Calculation](https://github.com/medema-group/BiG-SCAPE/wiki/09.-Distance-Calculation)
- Class-dependent weights (JI / AI / DSS / anchor boost), the BiG-SCAPE 1 tuned values:

| Class | JI | AI | DSS | Anchor boost |
|---|---|---|---|---|
| PKSI | 0.22 | 0.02 | 0.76 | 1.0 |
| PKSother | 0.0 | 0.68 | 0.32 | 4.0 |
| NRPS | 0.0 | 0.0 | 1.0 | 4.0 |
| RiPP | 0.28 | 0.01 | 0.71 | 1.0 |
| saccharide | 0.0 | 1.0 | 0.0 | 1.0 |
| terpene | 0.2 | 0.05 | 0.75 | 2.0 |
| PKS-NRP_Hybrids | 0.0 | 0.22 | 0.78 | 1.0 |
| other | 0.01 | 0.02 | 0.97 | 4.0 |
| mix | 0.2 | 0.05 | 0.75 | 2.0 |

— [BiG-SCAPE wiki, Distance Calculation](https://github.com/medema-group/BiG-SCAPE/wiki/09.-Distance-Calculation)

- **Major 2.0 change:** BiG-SCAPE 1 tuned weights separately per class group; **BiG-SCAPE 2 defaults to the `mix` weight distribution** for everything. `--legacy-weights` restores the class-specific weights; `--legacy-weights` plus `--classify legacy` fully reproduces BiG-SCAPE 1 behaviour. The newer `--classify [mode]` requires GBKs from antiSMASH v6 or later — [BiG-SCAPE wiki, Distance Calculation](https://github.com/medema-group/BiG-SCAPE/wiki/09.-Distance-Calculation)
- Classification default in 2.0 is antiSMASH **class or category**, enabled by default so no manual updating is needed for new antiSMASH versions; the legacy 8-group classification remains available for antiSMASH up to v7 — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full), [GitHub Releases discussion](https://github.com/medema-group/BiG-SCAPE/releases)
- **Alignment changes in 2.0:** a new **local** mode performs LCS and match/mismatch extension but not glocal's shortest-arm extension; the match/mismatch unit changed from **CDSs to protein domains**; LCS finding prefers a "core LCS" containing domains from core CDSs; three extension strategies exist — **Legacy Extend** (default, strictest), **Simple Match Extend**, **Greedy Extend** (more tolerant of rearrangements) — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- **GCF calling in 2.0:** pairs are thresholded into a similarity network; **affinity propagation runs per connected component**; components with graph **density ≥ 0.85** get AP preference set to **-5** to reduce over-splitting. Both values are configurable in `config.yml`. Multiple cutoffs can be given in one run, producing a GCF set for each — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full), [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki)

**BiG-SLiCE metric and membership_value**

- Feature vectors (v1): presence/absence over **2,027 curated biosynthetic pHMMs** (a Pfam v32 subset plus 250 antiSMASH models), stored as 0 or 255; plus **3,889 sub-Pfam clade-level models** covering 293 core domains, where hits are ranked by bitscore and the top-K (K=3 default) get descending values 255 / 170 / 85, max kept per column — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- v1 distance is **Euclidean**; clustering is scikit-learn **BIRCH** in a flat-tree configuration building GCF centroids incrementally, described by the authors as spherical partitioning, "a trade-off for scalability" — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- **The membership value is the distance *d* from a BGC to a GCF centroid; lower is a closer match.** Each BGC is matched to its top-N GCFs (default N=3 in the paper, 5 in current code) with a membership score for each, so users can judge confidence. The v1 paper does not state an upper bound — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/), [bigslice wiki](https://github.com/medema-group/bigslice/wiki/Program-parameters)
- v1 threshold T: default derived by sampling — the average X-th percentile (default X=1) of pairwise distances among 100 × 1,000 sampled feature vectors; overridable with `--threshold`. T is a distance in the 0–255-scaled feature space. Values tested: **T = 300–1,500**; T=1,100 gave V-score 0.81 against MIBiG curated groups; the 29,955-GCF global analysis used **T=900** — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- **v2.0.0 replaced Euclidean distance with a cosine-like metric via L2-normalisation of the feature matrix**, explicitly to address sparsity imbalance across BGC classes, "notably RiPPs". The biosynthetic Pfam set was updated v32 → v35 and class definitions antiSMASH v5 → v8 — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full), [GitHub README](https://github.com/medema-group/bigslice), [releases](https://github.com/medema-group/bigslice/releases)
- **The v2 benchmarks swept thresholds from 0 to 1.2**, versus 0 to 1,500 for v1.1.1 — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- Accuracy: BiG-SLiCE 2.0 averaged a **17% V-measure increase** over v1 across nine curated datasets, and **106%** on RiPP-associated datasets. It was slightly worse than v1 only on Dataset H (Reclassification) and Dataset B (Divergent) — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

**Cross-comparison between the two metrics**

- **No numeric correlation between BiG-SCAPE and BiG-SLiCE distances is reported in the joint 2.0 paper.** Sensitivity is compared only qualitatively — BiG-SLiCE 2.0 is described as "nearing that of BiG-SCAPE". The only quantitative comparison is GCF counts on the full antiSMASH DB: **26,260 (BiG-SCAPE 2.0) vs 25,955 (BiG-SLiCE 2.0)**, which the authors describe as very similar — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- The one *mechanism* the authors provide for cross-comparison is the **BiG-SCAPE 2.0 Benchmark workflow**, which performs V-measure congruence analysis between curated GCF assignments and computed ones from a BiG-SCAPE 2 run, a BiG-SCAPE 1 run, **or a BiG-SLiCE run** — [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki), [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

### Inferences

- **Numerically the metrics are not interconvertible, and the structural reason is the synteny term.** BiG-SCAPE's AI component explicitly scores shared *adjacent domain pairs*; BiG-SLiCE's feature vector is a bag of domains with no positional information whatsoever. Two BGCs with identical domain content but scrambled gene order are near-identical to BiG-SLiCE and separated by BiG-SCAPE (strongly so for `saccharide`, where AI carries weight 1.0, and `PKSother` at 0.68). This is the single most predictable source of disagreement between the two, and it is a real biological signal — rearrangement often does change the product.
- **The second predictable disagreement is centroid-vs-pairwise.** BiG-SLiCE's membership_value is a distance to a *model*, not to another BGC. A BGC can sit 0.4 from a centroid while being much further from any individual member of that GCF, because BIRCH's spherical partitioning assumes roughly isotropic clusters. BiG-SCAPE's affinity-propagation-on-a-thresholded-network makes no such shape assumption. Expect BiG-SLiCE to over-merge elongated or irregular families.
- **A cosine distance on L2-normalised vectors has range 0–2 by construction**, consistent with the user's stated membership_value range and with the paper's 0–1.2 sweep range. The v1 scale (0–255 feature units, thresholds in the hundreds) and the v2 scale are therefore **not comparable at all**. Any threshold inherited from v1 literature, BiG-FAM, or older pipeline code is meaningless against a v2 value.
- **The BiG-SCAPE 2.0 default weight change is a silent behavioural break.** Moving every class to `mix` weights (0.2 JI / 0.05 AI / 0.75 DSS, anchor boost 2.0) means NRPS clusters, previously scored on DSS alone with a 4× anchor boost, are now scored with a Jaccard component and a weaker anchor boost. Results at cutoff 0.3 will not match BiG-SCAPE 1 results at cutoff 0.3. If the goal is continuity with published literature, `--legacy-weights --classify legacy` is required; if the goal is best current accuracy, the defaults are what the 2.0 benchmarks validated.

### Gaps

- **There is no published study cross-plotting BiG-SCAPE distance against BiG-SLiCE membership_value on a common BGC set.** This is a genuine hole in the literature, not a search failure — the joint 2.0 paper, which is where such an analysis would naturally live, does not contain one.
- The exact algebraic formulas for JI, AI and DSS (and how the three combine into the final distance) are not on the wiki page retrieved; only the conceptual definitions and the weights table. The formulas would need to be read from the source code or the original *Nature Chemical Biology* supplement.
- **The default `--threshold` for BiG-SLiCE 2.0 on the new cosine scale is not documented anywhere I could find.** The wiki Program-parameters page states default 300, which is a v1 Euclidean-scale value and is very likely stale. The release notes do not mention a threshold change. This must be verified against the installed version's `--help` output before relying on any default.
- Whether BiG-SLiCE 2.0's sub-Pfam feature construction and 0/255 encoding survived the move to cosine distance unchanged is not stated in the sources retrieved.

---

## Key Question 3: Scaling and realistic compute cost at several hundred genomes (3,000–10,000 BGCs)

### Takeaway

**At this scale the O(n²) objection to BiG-SCAPE no longer holds.** The 2.0 paper states that up to roughly 10,000 input files, BiG-SCAPE 2.0 runtimes are *comparable to BiG-SLiCE 2.0*. The collection described sits right at or below that boundary, so the choice between them should be made on metric suitability, not speed.

### Cited Findings

- **Benchmark setup:** 16 cores, 750 GB RAM, partitions of 10 to 75,000 GenBank files — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- **BiG-SCAPE 2.0 is 2–8× faster than 1.1** (the abstract's "up to 8x" is the best case) and handles **at least 3× more input files** — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- **"Up to ~10,000 files, BiG-SCAPE 2.0 runtimes are comparable to BiG-SLiCE 2.0."** — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- BiG-SCAPE 2.0 uses **over twice less RAM** than 1.1 at 25,000 records. BiG-SCAPE **1.1 crashed at the largest sizes from RAM spikes**; its 50,000-file runtime is a projection, not a measurement — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- At ≥25,000 records, distance calculation dominates BiG-SCAPE 2.0 runtime. Using protocluster records adds slight runtime cost; the choice of extend strategy has little effect — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- **BiG-SLiCE 2.0 is 1.5× faster than v1** at tested sizes; clustering specifically runs 25–50% faster — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- **Full antiSMASH DB 4.0 run** (260,630 region files; 292,050 protocluster records; largest bin 32,295):

| | BiG-SCAPE 2.0 | BiG-SLiCE 2.0 |
|---|---|---|
| Runtime | 89.2 h | 6.1 h |
| Cores | 128 | 64 |
| Memory | ~1 TB | ~175 GB |
| Output | 20,570 CCs; 26,260 GCFs | 25,955 GCFs |

GCF counts exclude singletons; methods list a 3 TB server — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

- **BiG-SLiCE v1 historical figures:** 1,225,071 BGCs from 209,206 genomes/MAGs at T=300 took **~240 h (10 days) on a 36-core CPU**. The authors estimated BiG-SCAPE *1.x* would have taken ~37,000 h, i.e. BiG-SLiCE was **>150× faster**. Subsequent threshold runs reusing precalculated features averaged **~4 h each**. Memory is reported inconsistently: the Results text cites 252 GB and the Figure 5 caption 262 GB, with peak usage ~150 GB. **Most of the runtime went to feature extraction (hmmscan and SQL inserts), which mostly ran single-threaded** — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- The current BiG-SLiCE README still advertises processing 1.2 million BGCs in under a week on a 36-core / 128 GB machine — [GitHub README](https://github.com/medema-group/bigslice)
- **clinker scales badly by the author's own admission:** the alignment stage "will scale very poorly to multiple genomes with many genes", and visualisation is slow because of SVG element count. The author recommends Cactus for whole-genome work. Parallel alignment is available via `-j` — [GitHub](https://github.com/gamcil/clinker)

### Inferences

- **A 3,000–10,000 BGC run of BiG-SCAPE 2.0 is comfortably tractable on a single workstation.** Scaling the 89.2 h / 128-core / ~1 TB figure down is not linear (the cost is quadratic in bin size, and the largest bin in that run was 32,295 records versus perhaps 2,000–3,000 for the largest class bin here), so the dominant quadratic term shrinks by roughly two orders of magnitude. Hours, not days, on 16 cores is the right expectation — but confirm empirically on a subset before committing.
- **Binning by class is what saves BiG-SCAPE at this scale**, and `--mix` destroys that saving. The all-vs-all is performed per bin, so the quadratic cost is the sum of squares of bin sizes, not the square of the total. Running with `--mix` on 10,000 BGCs makes one 10,000-member bin and is the main way to accidentally make BiG-SCAPE expensive here.
- **BiG-SLiCE's cost profile is dominated by a single-threaded feature-extraction step in v1**, which pyHMMER in v2 should substantially improve. For an incrementally growing collection, BiG-SLiCE's architecture is the better fit: features are computed once per BGC and reused, so adding 50 new genomes costs only their own feature extraction plus a cheap re-clustering, whereas BiG-SCAPE must recompute pairwise distances against the whole set (mitigated, but not eliminated, by its SQLite result reuse).
- **clinker is not a collection-level tool and should not be positioned as one.** It is the right tool for making a figure of 5–30 related loci after another tool has identified them. Attempting it on even a few hundred BGCs will be painful.

### Gaps

- No runtime figure is published for either tool at the specific 3,000–10,000 BGC scale; the 10,000-file crossover statement is the closest available anchor. The per-dataset benchmark tables (Supplementary Tables S3–S5, Supplementary Figure S8) are in the Zenodo supplement ([Zenodo 17969757](https://zenodo.org/records/17969757), [WUR dataset record](https://research.wur.nl/en/datasets/supplementary-data-files-for-big-scape-20-and-big-slice-20-public/)) but were not retrieved, so exact wall-clock numbers per partition size are not captured here.
- No runtime figures were found for CORASON or for BiG-SCAPE 2.0's Dereplicate workflow.
- The bioRxiv full text was retrievable only in part (the first 100,000 of 129,803 characters); the Methods detail on feature construction and threshold semantics fell outside what was returned, and repeat fetches hit HTTP 429 rate limiting.

---

## Key Question 4: Which tool for "find loci that are near-duplicates across my isolates"?

### Takeaway

**BiG-SCAPE 2.0's Dereplicate workflow is purpose-built for exactly this** and is a principled upgrade over an ad-hoc 7-mer Jaccard: it is the same conceptual family (k-mer set comparison) but uses sourmash branchwater MinHash sketching, operates on protein sequence, and is maintained as part of the tool the rest of the pipeline would use anyway.

### Cited Findings

- BiG-SCAPE 2.0 **Dereplicate**: "removes near-identical sequences using a protein-sequence-based redundancy analysis" — [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki)
- The preprint specifies the implementation: Dereplicate performs "protein-sequence redundancy removal, **following BiG-MAP, using sourmash branchwater**" — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- A search result describes the Dereplicate workflow as reducing dataset size using Sourmash — [GitHub Releases / BiG-SCAPE](https://github.com/medema-group/BiG-SCAPE/releases)
- BiG-MAP's `bigmap-family` module, the precursor, groups gene clusters into GCFs by sequence similarity "using MASH and optionally BiG-SCAPE" — [GitHub](https://github.com/medema-group/BiG-MAP)
- For the complementary case of confirming a handful of candidates visually, clinker produces pairwise protein alignments with a configurable identity floor (`-i`, default 0.3) and a cluster similarity matrix output (`-mo`) — [GitHub](https://github.com/gamcil/clinker)

### Inferences

- **Yes, a proper tool is meaningfully better than the existing 7-aa word-set Jaccard, but the improvement is in calibration and cost, not in kind.** A raw 7-mer Jaccard over translated sequence has three specific weaknesses that MinHash sketching addresses: (a) it is sensitive to BGC length differences, so a fragmented locus scores artificially low against its complete counterpart purely because the word sets differ in size; (b) it is computed exhaustively, so it is itself O(n²) on full word sets rather than on sketches; (c) its threshold has no established relationship to any published identity measure, so results cannot be compared to anyone else's. sourmash sketches fix (b) outright and make (c) tractable because MinHash Jaccard has a known relationship to average nucleotide/amino-acid identity.
- **Weakness (a) is the one to watch and it is not fully fixed by switching tools.** Any set-overlap measure penalises a contig-split locus. For deduplication specifically this is a conservative failure (a fragment fails to be recognised as a duplicate and is retained), which is the safe direction, but it inflates apparent collection diversity.
- **The right shape of the answer for this user is two-stage:** Dereplicate (or the existing Jaccard, as a cheap pre-filter) to collapse the obvious near-identical set, then BiG-SCAPE Cluster at a tight cutoff on what remains. Near-duplicates across isolates will fall out as dense, high-density connected components — and notably, BiG-SCAPE 2.0's AP preference adjustment for components with density ≥ 0.85 is specifically designed for the over-splitting that such near-identical groups would otherwise cause.
- **Do not use BiG-SLiCE for this.** Centroid distances are the wrong instrument for a pairwise identity question; two BGCs assigned to the same GCF with similar membership_values are not thereby shown to be similar to each other.

### Gaps

- No benchmark was found comparing sourmash/MinHash BGC dereplication against naive k-mer Jaccard, or quantifying how much redundancy each removes at a given threshold.
- The Dereplicate workflow's default identity threshold and its output format are not documented in the material retrieved.

---

## Key Question 5: Which tool for "which loci are far from everything documented"?

### Takeaway

BiG-SLiCE query distance is the right *kind* of answer and the pipeline already computes it, but **querying against MIBiG alone badly understates how documented a locus is** — MIBiG is a few thousand characterised BGCs, whereas BiG-FAM's 29,955 GCFs over 1.2 million BGCs represents everything *observed*. The published operationalisation of novelty is BiG-SLiCE's core/putative/orphan banding.

### Cited Findings

- **The published novelty banding:** for the global map, BiG-SLiCE's authors labelled each BGC's best match (n_ranks=1) as **"core" (d ≤ T)**, **"putative" (T < d ≤ 2T)**, or **"orphan" (d > 2T)** — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- Query mode matches each BGC to its top-N GCFs with a membership score for each "so users can judge confidence" — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- Scale comparison: MIBiG 2.0 contributed **1,910** experimentally characterised BGCs to BiG-FAM, against **1,225,071** BGCs and **29,955** GCFs in the database overall — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- BiG-FAM's stated purpose includes exactly this: GCFs "provide insight into the novelty of putative BGCs, through dereplication with BGCs of known function" — [BiG-FAM / PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- BiG-FAM highlights matches under the distance threshold of 900 in its query results — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- BiG-SCAPE 2.0's **Query** workflow performs "one-vs-all comparison of a query record against user and MIBiG records" — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- A 2022 study introduced the **biosynthetic novelty index (BiNI)**, a genomic metric for ranking strains by how novel their clusters are, and used it to support the view that rare actinobacteria encode more novel clusters — [PMC9973853](https://pmc.ncbi.nlm.nih.gov/articles/PMC9973853)
- A survey of the UF Scripps NPDC collection compared it against RefSeq Actinobacteria and reported three new genera, hundreds of new species, and **about 7,000 new gene cluster families**; the authors note GCF grouping lets researchers "avoid redundant efforts and prioritize the most promising strains among thousands for fermentation" — [PMC10760148](https://pmc.ncbi.nlm.nih.gov/articles/PMC10760148)

### Inferences

- **The existing BiG-SLiCE-query-against-MIBiG number answers a narrower question than it appears to.** It measures distance from *characterised chemistry*, not distance from *everything sequenced*. A locus that is 1.4 from the nearest MIBiG GCF may be 0.2 from a GCF that appears in 400 RefSeq genomes — common, undescribed, and a poor novelty candidate. Conversely a locus close to MIBiG is genuinely well-documented. So the current metric is a reliable *negative* filter (high distance does not prove novelty; low distance does prove non-novelty) and should be presented that way.
- **The strongest available upgrade is a second reference tier.** The ideal would be querying the collection against BiG-FAM's GCF models, but this is blocked in practice: BiG-FAM's query is a web form keyed on an antiSMASH job ID with no API, and critically its models were built with **BiG-SLiCE v1.0 at Euclidean T=900**, which is numerically incompatible with v2's cosine 0–2 scale. A v2 pipeline cannot consume v1 centroids meaningfully.
- **The practical substitute is a locally assembled reference set.** Running BiG-SLiCE 2.0 clustering over the private collection plus a downloaded set of public reference genomes from the relevant genera puts both on the same v2 metric and lets "far from everything" be measured against observed as well as characterised diversity. This costs one feature-extraction pass over the reference set, which is reusable thereafter.
- **Port the core/putative/orphan banding rather than inventing thresholds.** It is the only published, citable operationalisation, it is scale-relative (defined in multiples of T, so it survives the v1→v2 rescale as long as T is redefined consistently), and it gives three defensible categories instead of an uninterpretable continuous distance.

### Gaps

- Whether BiG-FAM's models have been or will be rebuilt on BiG-SLiCE 2.0 could not be determined from any source. This is the key question for whether BiG-FAM becomes useful again to a v2 pipeline.
- The MIBiG 4.0 entry count was not confirmed in this research (the 1,910 figure is MIBiG 2.0 as incorporated into BiG-FAM in 2020). MIBiG 4.0 is substantially larger, so the MIBiG-only reference is less thin than that figure implies, but the exact count should be checked.
- BiNI's definition, formula, and whether any implementation is publicly available were not established — this finding comes from a search snippet of [PMC9973853](https://pmc.ncbi.nlm.nih.gov/articles/PMC9973853), whose full text was not fetched.

---

## Key Question 6: Handling of fragmented BGCs from draft assemblies

### Takeaway

Only BiG-SLiCE has an explicit, documented mechanism, and it is a single boolean inherited from antiSMASH: `on_contig_edge`. It is used to *exclude* fragments from model building, not to down-weight them in scoring. **No tool in this set corrects distance scores for fragmentation** — a split locus simply scores as more distant, silently.

### Cited Findings

- BiG-SLiCE uses **antiSMASH's `on_contig_edge` attribute** (antiSMASH v4.2 or later) to identify BGCs that may be incomplete — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- The `--complete` option (called `--complete-only` in the Results) **builds GCF models only from non-fragmented BGCs**. In the global run, **802,287 BGCs (65%)** were used this way — meaning **35% of BGCs in that dataset were contig-edge** — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- Current wiki wording: `--complete` uses "only complete BGCs, meaning antiSMASH > 4.2 BGCs with `on_contig_edge` = False, when building GCF models" — [bigslice wiki](https://github.com/medema-group/bigslice/wiki/Program-parameters)
- **Fragmented BGCs are still queried against the models.** Their assignments are judged by membership values and the top-N list, not by a separate fragment flag; the paper does not describe an explicit fragmented output flag beyond the contig-edge attribute — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- The `--minlength 5000` filter used in the global study was an **antiSMASH dataset-preparation setting** (excluding contigs under 5 kb), **not a BiG-SLiCE parameter** — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/)
- BiG-SLiCE v1.1.1 changed `--complete` mode so that it **no longer treats MIBiG BGCs as complete BGCs** — [GitHub releases](https://github.com/medema-group/bigslice/releases)
- BiG-FAM's 29,955 GCFs were built with `--complete-only --threshold 900`, i.e. from the non-fragmented subset only — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)
- BiG-SCAPE 2.0: **the preprint does not explicitly address contig-edge BGCs.** The related points it does make are that partial versus complete records are handled by the *alignment strategy*; that adjacent gene clusters merged by detection tools are mitigated by using protocluster records; that **local alignment mode targets small similar subsets within divergent records**; and that `--force-gbk` processing loses antiSMASH-based alignment and classification — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- BiG-SCAPE 2.0's three extension strategies — Legacy Extend (default, strictest), Simple Match Extend, Greedy Extend — differ in how far the comparable region is extended beyond the LCS — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

### Inferences

- **The 65%/35% split in the BiG-SLiCE global dataset is the most useful number here for setting expectations.** That dataset was heavily MAG-weighted, so a draft-assembly isolate collection should sit better than 35% contig-edge — but it establishes that fragmentation is a first-order effect at scale, not an edge case.
- **`--complete` creates a sampling bias that matters for diversity questions.** Excluding contig-edge BGCs from model building means GCF centroids are defined only by complete loci. If a class of large BGCs (NRPS/PKS-I, which are the longest and therefore the most likely to be split) is systematically more fragmented, those families are systematically under-modelled, and the fragments then query as more distant than they should be — inflating apparent novelty exactly where the user most wants reliability. Use `--complete` for model building (as the authors do) but report the contig-edge flag alongside every novelty call so it can be audited.
- **BiG-SCAPE 2.0's `local` alignment mode plus `glocal` is the nearest thing to fragmentation handling in that tool**, and it is implicit rather than explicit. Glocal/local alignment compares the shared region rather than demanding end-to-end correspondence, which is precisely the right behaviour for a locus truncated at a contig boundary. This means BiG-SCAPE's *alignment* tolerates fragmentation reasonably well — but the Jaccard component still penalises missing domains, because a truncated BGC genuinely has fewer domain types.
- **Neither tool flags a fragmented BGC in a way that propagates to the final GCF assignment.** For a pipeline, the correct engineering response is to carry `on_contig_edge` (and BGC length, and whether the locus starts/ends within N bp of a contig end) as first-class metadata through to the results table, and to treat any high-novelty call on a contig-edge locus as provisional pending reassembly or long-read confirmation.

### Gaps

- **No source quantifies how much a contig break shifts BiG-SLiCE membership_value or BiG-SCAPE distance.** There is no published "fragmentation penalty" calibration for either tool, which is a significant practical gap given how routine draft assemblies are.
- Whether BiG-SCAPE 2.0 reads or reports the `on_contig_edge` qualifier at all is not stated in the sources retrieved. The wiki page "08. Defining the Comparable Region" may address this and was not fetched.
- No tool in this set attempts to *stitch* BGC fragments across contigs; no source discusses whether any does.

---

## Key Question 7: Is there consensus on what GCF threshold corresponds to what degree of chemical similarity?

### Takeaway

**No, and the tool authors themselves say so.** BiG-SCAPE's 0.3 default is a convention supported by a small number of metabolomic validations rather than a calibrated chemical equivalence, and the BiG-SCAPE 2.0 authors explicitly state no single parameter set is optimal across datasets.

### Cited Findings

- BiG-SCAPE 2.0 changelog: "cutoffs now has a single default value: **0.3**"; clan clustering in BiG-SCAPE 1 used a cutoff of **0.7** — [BiG-SCAPE repository / git.wur.nl mirror](https://git.wur.nl/kauts001/BiG-SCAPE/-/tree/15c0ce6973b43c313594c785d2d41fb0e9c0aec9); a training lesson likewise notes the default cutoff 0.3 — [Carpentries genome-mining lesson](https://carpentries-incubator.github.io/genome-mining/04-bigscape/index.html)
- **The 2.0 authors give no single recommended numeric cutoff.** In their own benchmarks they chose, per tool and per run, the cutoff whose GCF count was closest to the curated count. They state that **no single parameter set is optimal across datasets** and recommend exploring parameters, while noting the defaults can capture evolutionary and chemical relationships — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)
- The original BiG-SCAPE/CORASON paper validated BiG-SCAPE "by correlating its GCF output to metabolomic data across **403 actinobacterial strains**" — [BiG-SCAPE/CORASON preprint, bioRxiv 445270](https://www.biorxiv.org/content/10.1101/445270v1.full.pdf)
- One chemically grounded threshold choice: a marine prokaryote study reports that a **median intra-cluster Tanimoto similarity of 0.81** was chosen, "corresponding to GCF and MF similarity thresholds of **0.3** and **0.55**, respectively" — [Microbiome 2023, 10.1186/s40168-023-01573-3, Figure 2](https://microbiomejournal.biomedcentral.com/articles/10.1186/s40168-023-01573-3/figures/2)
- **The blunt caveat from the tool authors:** gene cluster similarity "is based on sequence and architectural similarity, **not on the similarity of the molecules produced**" — [Springer Nature Research Communities](https://communities.springernature.com/posts/behind-the-paper-big-scape-2-0-and-big-slice-2-0-scalable-accurate-and-interactive-sequence-clustering-of-metabolic-gene-clusters)
- BiG-SLiCE side: T=1,100 gave the best agreement with MIBiG curated groups (V-score 0.81, lowest ΔGCF while maintaining V-score > 0.8) in the v1 threshold sweep, but the same figure notes **some GCFs need a stricter threshold for finer clustering while some singletons need a more lenient one** — [PMC7804863, Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/figure/fig3)
- Despite T=1,100 scoring best against MIBiG, the global 29,955-GCF analysis used **T=900**, and BiG-FAM was built at T=900 — [PMC7804863](https://pmc.ncbi.nlm.nih.gov/articles/PMC7804863/), [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)

### Inferences

- **The honest position is that GCF thresholds are calibrated against curated GCF assignments, not against chemistry.** Every validation found here optimises agreement with expert-assigned families (V-measure against MIBiG groups) or with GCF *counts*. The single Tanimoto-anchored datapoint (0.3 ↔ median intra-cluster Tanimoto 0.81) is one study's choice for one dataset, not a general calibration, and a *median* Tanimoto of 0.81 implies substantial within-GCF chemical heterogeneity in any case.
- **The fact that the BiG-SLiCE authors chose T=900 for their global map despite T=1,100 scoring best against MIBiG is itself informative**: threshold choice in practice is driven by the granularity the analysis needs, not by an objective optimum. That is a defensible way to work, but it means a GCF count is a function of an analyst's choice and is not comparable across studies that chose differently.
- **A single threshold is structurally unable to be chemically meaningful across classes**, because the genotype-to-chemotype mapping differs by class. For NRPS and PKS-I, a small A-domain or AT-domain specificity change alters the product substantially while barely moving a domain-content distance; for terpenes, near-identical clusters can yield different products via a single cyclase residue. BiG-SCAPE 1's class-specific weights were an attempt to compensate; BiG-SCAPE 2's move to uniform `mix` weights by default trades that compensation for consistency and maintainability.
- **Practical recommendation that follows from the evidence:** run multiple cutoffs in one pass (BiG-SCAPE 2.0 supports this natively and produces a GCF set per cutoff) and treat GCF count as a curve rather than a number. Report the threshold explicitly with every GCF statistic. Do not describe GCFs as "chemical families" in any output.

### Gaps

- **No systematic study calibrating GCF distance against measured chemical similarity across classes was found.** This appears to be a real absence in the literature rather than a search failure — the question is frequently raised and apparently not systematically answered.
- No published critique or commentary specifically examining the 0.3 cutoff was located, despite targeted searching.
- The Microbiome 2023 Tanimoto finding comes from a figure caption surfaced in search; the full study context (organism group, number of BGCs, how the correspondence was derived) was not retrieved and should be checked before citing it as support.

---

## Key Question 8: Current best practice for "chemical space coverage" / biosynthetic novelty of a strain collection

### Takeaway

There is no standardised method. The de facto practice is GCF accumulation/rarefaction curves plus a novelty count against a public reference, borrowing the Hill-numbers rarefaction framework from ecology. Published collection-scale surveys do this informally rather than following a named protocol.

### Cited Findings

- **Salinispora, the clearest quantitative example:** 96 strains from a single 1 m² sediment plot yielded **100 GCFs**, with about a third detected in either one strain or all strains. Across **118 globally sourced strains**, the authors detected **305 GCFs** — far more than the **31 natural product families chemically characterised** from the genus. **Over half of this diversity comes from clusters seen in only one or two strains**, likely acquired by horizontal gene transfer — [PMC12838356](https://pmc.ncbi.nlm.nih.gov/articles/PMC12838356)
- **UF Scripps NPDC collection survey:** compared against RefSeq Actinobacteria, reported three new genera, hundreds of new species, and **~7,000 new GCFs**; the authors frame GCF grouping as the mechanism that lets researchers "avoid redundant efforts and prioritize the most promising strains among thousands for fermentation" — [PMC10760148](https://pmc.ncbi.nlm.nih.gov/articles/PMC10760148)
- **Rarefaction curves are used directly:** an Amycolatopsis study plotted rarefaction curves representing the BGC richness of four phylogenetic subgroups — [search result, edepot.wur.nl/570433](https://edepot.wur.nl/570433)
- The rarefaction framework commonly cited in this literature is **Chao et al. 2014, on Hill numbers for sampling and estimation in diversity studies** — [reference list of Nature Microbiology 10.1038/s41564-022-01110-2](https://www.doi.org/10.1038/s41564-022-01110-2)
- **A named novelty metric exists:** the **biosynthetic novelty index (BiNI)**, a 2022 genomic metric for ranking strains by cluster novelty — [PMC9973853](https://pmc.ncbi.nlm.nih.gov/articles/PMC9973853)
- **Within-species diversity is large, which is the argument for collection-level analysis:** a marine actinomycete study built gene cluster similarity networks against the JGI IMG database and found rare marine genera carried high novelty (Corynebacterium, Gordonia, Nocardiopsis, Saccharomonospora, Pseudonocardia showed the highest cluster diversity); its authors argue that **sequencing a single strain of a species misses much of that species' natural product repertoire** — [PMC5756490](https://pmc.ncbi.nlm.nih.gov/articles/PMC5756490)
- BiG-FAM's stated contribution to this question: GCFs "provide insight into the novelty of putative BGCs, through dereplication with BGCs of known function" — [PMC7778980](https://pmc.ncbi.nlm.nih.gov/articles/PMC7778980/)

### Inferences

- **GCF accumulation curves are directly implementable from a BiG-SCAPE or BiG-SLiCE output table and require no new tool.** The input is a genome → GCF membership table; the computation is standard rarefaction (repeated subsampling of genomes, counting distinct GCFs). Chao1 or Hill-number estimators give an estimated asymptote, i.e. "how many GCFs does this taxonomic/geographic sampling frame contain", and the curve's slope at full sample size answers "is further isolation still paying off". This is the single highest-value derived metric the user can add, and it is a few dozen lines of code over data the pipeline already produces.
- **The Salinispora numbers set a sobering calibration for the collection's expected shape.** If over half of GCF diversity sits in singletons and doubletons, then the rarefaction curve will not saturate at a few hundred genomes, and a large fraction of the collection's apparent novelty will be in loci seen once. That makes the fragmentation question (Key Question 6) directly consequential: a singleton GCF arising from a contig-split copy of a common family is a false novelty call, and at this diversity structure such errors land disproportionately in the most interesting-looking bin.
- **The 305 GCFs versus 31 characterised chemical families ratio is the honest framing for "chemical space coverage".** It shows that GCF count massively exceeds known chemistry, so a GCF-based coverage metric measures *genetic* biosynthetic diversity and should be labelled as such. Describing it as chemical space coverage overstates what the data supports.
- **A defensible reporting set for this collection:** (1) GCF accumulation curve with a Chao1 asymptote estimate; (2) GCF count partitioned into singleton / low-abundance / widespread; (3) each GCF's best BiG-SLiCE distance to MIBiG, banded core/putative/orphan; (4) the contig-edge fraction, reported alongside (2) and (3) so novelty claims can be discounted appropriately.

### Gaps

- **No standard, named, reusable implementation of GCF rarefaction was found** — no package or script that takes a BiG-SCAPE/BiG-SLiCE output and produces accumulation curves. Published studies appear to implement it ad hoc.
- BiNI's formula and availability were not established; only its existence and purpose, from a search snippet.
- Several findings in this section (Amycolatopsis rarefaction, BiNI, the marine actinomycete study, the NPDC survey) come from search result snippets whose full texts were not fetched. The specific numbers quoted should be verified against the primary articles before being used in a publication-facing document.
- No source was found that addresses how to measure "gaps" in chemical space — i.e. where a collection is *missing* diversity relative to a reference. All the methods found measure what is present, not what is absent.

---

## Key Question 9: Newer (2023–2026) BGC comparison and GCF tools

### Takeaway

Apart from the BiG-SCAPE/BiG-SLiCE 2.0 release, the 2025–2026 crop is almost entirely unreviewed preprints. None displaces the established tools for this use case, though BGC Atlas v2 is worth tracking as a potential BiG-FAM alternative.

### Cited Findings

- **BGC Atlas v2** — adds taxonomic assignments and harmonised environmental metadata and uses an updated GCF clustering approach "to organize biosynthetic diversity at substantially increased scale". bioRxiv preprint — [biorxiv.org/content/10.64898/2026.09.14.751540v2.full](https://www.biorxiv.org/content/10.64898/2026.09.14.751540v2.full)
- **PanBGC / PanBGC-DB** — "a pangenome-inspired framework for comparative analysis of biosynthetic gene clusters"; a web platform that identifies core, accessory and unique genes within each family and implements openness metrics — [ResearchGate record](https://www.researchgate.net/publication/398050886_PanBGC_a_pangenome-inspired_framework_for_comparative_analysis_of_biosynthetic_gene_clusters)
- **BGC-QUAST** — "a quality assessment tool for genome mining software"; compares BGC *predictions* across tools and samples rather than grouping clusters into families, and explicitly does not assess biological correctness of predicted BGCs. Preprint — [biorxiv.org/content/10.64898/2026.05.04.722653v1.full](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- **novelBGC** — "an interactive dual-score framework for biosynthetic gene cluster novelty assessment and candidate prioritisation" (Shukla, Merugu & Sharma, 2026). Preprint — [biorxiv.org/content/10.64898/2026.06.15.732227v1](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1)
- **BGX** — "a comprehensive pipeline for genomic insight into bioactivity prediction, genomic surveillance, and novel biosynthetic gene cluster assessment" — [ResearchGate record](https://www.researchgate.net/publication/410797103_BGX_A_Comprehensive_Pipeline_for_Genomic_Insight_into_Bioactivity_Prediction_Genomic_Surveillance_and_Novel_Biosynthetic_Gene_Cluster_Assessment)
- **CAGECAT** — "the CompArative GEne Cluster Analysis Toolbox for rapid search and visualisation of homologous gene clusters", a webserver hosting cblaster and clinker — [bioRxiv 2023.02.08.527634](https://www.biorxiv.org/content/10.1101/2023.02.08.527634.full.pdf), also referenced from the [clinker repository](https://github.com/gamcil/clinker)

### Inferences

- **PanBGC's core/accessory/unique framing is the most conceptually interesting of the new tools for this user's questions**, because it addresses something BiG-SCAPE and BiG-SLiCE do not: *within*-GCF structure. Knowing which genes are conserved across all members of a family versus which vary between isolates is directly relevant to deciding whether two near-duplicate loci are functionally identical. But it is an unreviewed preprint with a web platform, so it is a research lead, not a pipeline component.
- **novelBGC and BGX overlap with what the existing pipeline already does** (novelty scoring from BiG-SLiCE distances). Neither appears to offer a metric with better provenance than the published core/putative/orphan banding.
- **BGC Atlas v2 is the one to watch** specifically because BiG-FAM appears frozen at its 2020 BiG-SLiCE v1.0 build. If BGC Atlas v2 offers programmatic query against modern GCF models, it would fill the reference-tier gap identified in Key Question 5.

### Gaps

- **The BGC Atlas v2 preprint could not be fetched** (HTTP 429 rate limiting on bioRxiv), so its scale, clustering method, threshold, query capability and API availability are unconfirmed — all of which are exactly what would determine whether it is useful here.
- None of these tools' publication status (peer-reviewed vs preprint-only as of late 2026), maintenance state, or real-world adoption could be verified.
- No independent benchmark comparing any of these newer tools against BiG-SCAPE or BiG-SLiCE was found.

---

## Cross-cutting practical summary (engineer-facing)

### Takeaway

Use BiG-SCAPE 2.0 Cluster as the primary collection-level tool, keep BiG-SLiCE 2.0 query for the novelty axis, add Dereplicate for redundancy, and skip BiG-MAP, standalone CORASON, and collection-scale clinker entirely.

### Cited Findings

- Both tools accept the same input the pipeline already produces — antiSMASH GenBanks — and both emit SQLite plus TSV — [BiG-SCAPE README](https://github.com/medema-group/BiG-SCAPE), [bigslice README](https://github.com/medema-group/bigslice)
- BiG-SCAPE 2.0 Benchmark can consume a BiG-SLiCE run, making it the supported route to compare the two on the collection's own data — [BiG-SCAPE wiki](https://github.com/medema-group/BiG-SCAPE/wiki)
- Runtime parity holds to ~10,000 records — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.08.20.671210v1.full)

### Inferences

Ordered by value for this specific pipeline:

1. **BiG-SCAPE 2.0 Cluster** on the antiSMASH GenBank directory, multiple cutoffs in one run, reading results from SQLite. This is the one addition that answers the most collection-level questions at once (near-duplicates, families, GCF counts for rarefaction) and is now affordable at this scale.
2. **GCF accumulation / rarefaction curves** computed from that output. No new tool, highest information gain per line of code.
3. **BiG-SCAPE 2.0 Dereplicate** to replace or validate the existing 7-mer Jaccard, with the existing method retained as a cheap pre-filter if useful.
4. **Keep BiG-SLiCE 2.0 query** for the novelty axis, but reframe its output as "distance from characterised chemistry" and report it banded (core/putative/orphan) rather than raw. Verify the installed version's default threshold on the cosine scale before trusting it.
5. **clinker** on demand, for figures of 5–30 loci once candidates are chosen.
6. **Skip:** BiG-MAP (needs reads; its family module is superseded by Dereplicate), standalone CORASON (unmaintained; subsumed into BiG-SCAPE 2.0's HTML), BiG-FAM as an automated step (no API, v1 models incompatible with v2 distances).

Two specific traps to avoid:
- **Do not run BiG-SCAPE with `--mix` on the full collection** unless deliberately wanted — class binning is what keeps the all-vs-all tractable here.
- **Do not compare any BiG-SLiCE v2 distance to a v1-derived threshold** (900, 1100, 300, or anything from BiG-FAM). The scale changed from Euclidean over 0–255-scaled features to cosine over L2-normalised features.

### Gaps

- No source gives a recommended parameter set for a private collection of a few hundred bacterial isolates specifically; all published guidance is either for curated benchmark sets or for database-scale runs.
