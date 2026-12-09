# Chemical Structure Prediction from Bacterial BGCs, and the Defensibility of Drug-Likeness Scoring on Predicted Structures

Scope note: bacterial focus; current as of 2026-11; publication dates stated inline. Where a figure comes from a preprint or from a tool's own developers, that is flagged. Two primary sources (the DeepSeMS preprint full text, and PMC's rendering of the PRISM 4 paper) were blocked by rate limiting / CAPTCHA and are reported second-hand with explicit flags.

---

## 1. What chemistry and mass information antiSMASH 8 actually emits, and under which JSON keys

### Takeaway
antiSMASH 8 emits exactly two kinds of chemistry: (a) **NRPS/PKS scaffold predictions** as a monomer `polymer` string plus a `smiles` string (core scaffold only, no tailoring, no stereochemistry, no mass), and (b) **RiPP prepeptide predictions** which *do* carry explicit `monoisotopic_mass`, `molecular_weight` and `alternative_weights` floats. The RiPP masses are the only directly MS1-checkable numbers antiSMASH produces. Nothing in `cluster_compare` or `tfbs_finder` carries chemistry; the new antiSMASH 8 terpene module emits a *product name* (e.g. geosmin), not a structure or mass.

### Cited Findings

**Paper and release**
- antiSMASH 8.0 was published in *Nucleic Acids Research* 2025, vol. 53, issue W1, pp. W32–W38, doi 10.1093/nar/gkaf334 — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- Detectable cluster types increased from 81 (v7) to 101 (v8) — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- Minimum Python raised to 3.11 — [antiSMASH 8.0 changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

**RiPP modules: the mass-bearing output (field names verbatim from source)**
- `Prepeptide.to_json()` emits these keys: `leader`, `core`, `tail`, `peptide_class`, `peptide_subclass`, `monoisotopic_mass`, `molecular_weight`, `alternative_weights`, `location` (as string), `score`, `locus_tag`, `tool`, and `detailed_info` (only when detailed information is set) — [antismash/common/secmet/features/prepeptide.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/common/secmet/features/prepeptide.py)
- The matching GenBank/`.gbk` qualifiers on the **core** feature are: `prepeptide="core"`, `locus_tag`, `peptide` (= peptide class), `predicted_class` (= peptide subclass), `score` (2 dp), `molecular_weight` (1 dp), `monoisotopic_mass` (1 dp), `core_sequence`, `leader_sequence`, `leader_location`, `tail_sequence`, `tail_location`, `alternative_weights` (list of 1-dp strings), `aSTool`, `tool`, `note` — [prepeptide.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/common/secmet/features/prepeptide.py)
- Separate `leader` and `tail` features are emitted with `prepeptide="leader"` / `prepeptide="tail"` and the predicted sequence in `note` — [prepeptide.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/common/secmet/features/prepeptide.py)
- `Prepeptide` is the **shared** class across RiPP modules, so lanthipeptides, thiopeptides, lassopeptides and sactipeptides all serialise through the same key set — [prepeptide.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/common/secmet/features/prepeptide.py)
- Lanthipeptide-specific: `LanthiResults.to_json()` top-level keys are `record_id`, `schema_version`, `motifs`, `new_cds_features`, `protoclusters`, `comparippson`; `motifs` is a dict keyed by locus whose values are `Prepeptide.to_json()` outputs — [antismash/modules/lanthipeptides/specific_analysis.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/modules/lanthipeptides/specific_analysis.py)
- The `Lanthipeptide` object exposes `core`, `leader`, `molecular_weight`, `monoisotopic_mass`, `alternative_weights` (list of floats), `number_of_lan_bridges`, `score`, `rodeo_score`, `lantype` (`'Class-I'`/`'Class-II'`/`'Class-III'`), `end`, plus boolean modification flags `aminovinyl_group`, `chlorinated`, `oxygenated`, `lactonated`. The detailed qualifier carries `(number_of_lan_bridges, rodeo_score, aminovinyl_group, chlorinated, oxygenated, lactonated)`. Feature name is `<cds_name>_lanthipeptide`, product `"lanthipeptide"` — [specific_analysis.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/modules/lanthipeptides/specific_analysis.py)

**NRPS/PKS module: scaffold only, no mass**
- The consumer pipeline in this repo already reads `region_predictions` → per-region list of objects with `smiles`, `polymer`, `ordering` keys (ground truth from the repo's own fixtures and parser) — `c:\Users\jagoe\Projects\wilson labs sprint 1\tests\test_antismash.py:139`, `c:\Users\jagoe\Projects\wilson labs sprint 1\npkey\antismash_evidence.py:8`
- antiSMASH generates a predicted core structure as a SMILES string for PKS-derived clusters based on docking-domain sequence and assumed colinearity; the SMILES prediction is displayed only when the predicted polymer composition "is specific enough" — [MicroScope antiSMASH docs](https://microscope.readthedocs.io/en/stable/content/metabolism/domainviewer.html)
- antiSMASH 8 NRPS/PKS changes: new domain profiles `Interface` and `IBH_Asp` (improve confidence in NRPS modules spanning multiple genes), new profiles for siderophore-associated β-hydroxylases and a generic α/β-hydrolase; CoA-ligase (CAL) domains now detected as **starting** modules; C and E domains checked for catalytic residues and flagged inactive when missing; trans-AT PKS rules gained an `EXTENDS` condition so modules are detected when the trans-acting AT is distant — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- **Breaking-ish for polymer parsing:** "NRPS/PKS modules containing CoA-ligase domains are now included in polymer predictions" — i.e. polymer strings in v8 can contain monomers that v7 omitted — [antiSMASH 8.0 changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- PARAS appears only as a **link in NRPS domain tooltips**, not as an integrated substrate predictor; antiSMASH 8's own consensus call is unchanged in mechanism — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [antiSMASH 8.0 changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

**Terpene module (new in v8) — names, not structures**
- Terpene analysis returns in v8 after being dropped in antiSMASH 5, based on curated pHMMs. Each prediction gives terpenoid class (e.g. diterpene, sesquiterpene) and chain length; for well-studied subfamilies it can add subclass (e.g. indole diterpenoid), initial cyclizations (e.g. C1–C15), and a **product name**. The paper's Figure 1A example is the *S. coelicolor* A3(2) geosmin BGC, predicting germacradienol and geosmin — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)

**RiPP detection-rule changes that affect what you get**
- Thiopeptide and linear azole-containing peptide (LAP) rules were **merged** into one "azole-containing RiPPs" rule; ~16% of thiopeptide and ~29% of LAP calls overlapped in the current database — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- New rules added for archaeal RiPPs (`archeael-RiPP`), atropopeptides, darobactins (`darobactin`), `lysine`, polyynes and isocyanides — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- Lanthipeptide precursor detection improved; lassopeptide precursor detection made **less generous** (fewer calls than v7) — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- **Degradation risk:** MEME/FIMO were removed from the default webservice and Docker tools, which affects the RODEO score for lanthipeptide, sactipeptide, lassopeptide and azole-RiPP precursors, and effectively disables CASSIS — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

**cluster_compare and tfbs_finder**
- ClusterCompare, KnownClusterBlast and CompaRiPPson databases updated to **MIBiG 4.0**; scoring improved for references with only a single gene match; protocluster-to-region scoring for single-protocluster regions now matches region-to-region — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- **Parsing break:** "the quantitative cluster similarity metric on the overview page is replaced with a qualitative value" — overview now reports high (≥75%), medium, or low (50–15%), and similarities below 15% are no longer shown — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/); [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- `tfbs_finder` binding sites extended with **CollecTF** data; no chemistry emitted — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

**Other v7 → v8 changes relevant to a batch pipeline**
- Circular GenBank records handled; clusters spanning the origin of replication now detected and reported correctly (coordinate handling reworked) — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- A dedicated "tailoring" tab added, with halogenase substrate predictions at finer granularity; gene-function classification covers more functions — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)
- GlimmerHMM removed as a fungal gene-finding option (use AUGUSTUS); ClusterBlast SVG generation moved to JavaScript, reducing file size — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- "Additional results and information are added to the JSON output." The changelog does **not** announce a JSON schema version bump — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

### Inferences
- The pipeline's existing `region_predictions` → `polymer`/`smiles`/`ordering` extraction captures essentially all of antiSMASH's NRPS/PKS chemistry. The **unexploited** chemistry is the RiPP prepeptide block: `core`, `peptide_class`, `peptide_subclass`, `monoisotopic_mass`, `molecular_weight`, `alternative_weights`, `score`. Adding a walk over `records[].modules[<ripp module>]["motifs"]` would yield, per genome, a set of concrete candidate masses — the single most MS1-actionable output available with no MS data in hand today.
- `alternative_weights` is a *list*, so each RiPP prediction should be modelled as a **set** of candidate masses, not one value. (The usual chemical interpretation is differing numbers of dehydrations, i.e. ~18.011 Da steps, but I did not find that stated in a citable source — see Gaps.)
- Because `Prepeptide` is shared, one generic RiPP extractor covers lanthipeptides, thiopeptides, lassopeptides and sactipeptides; per-class extras (lanthionine bridge count, RODEO score, modification flags) sit under `detailed_info`.
- The cluster_compare similarity change from quantitative to qualitative means any v7-era parsing of a numeric similarity from the overview will silently degrade on v8 output. Numeric similarity is likely still present in the per-module JSON, but the paper/changelog confirm only the overview change.
- The terpene module is best consumed as a **compound-name lookup**: a predicted name like "geosmin" resolves to a known formula and exact mass via any NP database, so it becomes MS1-checkable by dereplication rather than by de-novo mass calculation. But by construction it predicts *known* terpenes, so it is near-useless for the user's novelty objective.

### Gaps
- The exact antiSMASH 8 JSON module key for the new terpene module, and its internal field names, were not found in the sources retrieved. The repo's own `COLAB_RUNTIME.md` already contains a module-enumeration snippet; running it against one real v8 result file is the fastest way to confirm (`records[].modules` key listing).
- Whether antiSMASH 8's JSON `schema` integer changed from 4 is not stated in the changelog or paper. Must be read off a real v8 output.
- Thiopeptide-specific extras (the `mature_weights` concept seen in older antiSMASH) could not be confirmed for v8 from a primary source.
- No source confirms the semantics of `alternative_weights` (dehydration ladder vs something else).

---

## 2. PRISM 4 and successors: what is predicted, how accurate, what it costs

### Takeaway
PRISM 4 (Skinnider et al., *Nature Communications*, 2020) is the most comprehensive BGC→structure predictor and it does output SMILES and a combinatorial library per cluster, but it does **not** output masses or formulas, and its published accuracy is reported almost entirely as significance tests rather than as interpretable median Tanimoto values in the text. It is a web service hosted by a commercial entity (Adapsyn); no standalone/Docker distribution or licence is stated in the paper.

### Cited Findings
- PRISM 4: Skinnider, …, Magarvey, *Nat Commun* 11:6058 (2020), doi 10.1038/s41467-020-19986-1 — [Europe PMC full text](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Predicts **complete chemical structures for 17 biosynthetic families** and detects BGCs for 11 more, using **1,772 HMMs** and **618 virtual tailoring reactions** — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Combinatorial output: where enzyme substrates are ambiguous, PRISM considers all possible sites and combinations — "the complete set of potential biosynthetic pathways, or a large random sample thereof, is inferred". A cap of **100 predicted structures per BGC** was applied in the comparison analysis — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Coverage on a gold-standard set of **1,281 BGCs**: detected **1,230 (96%)**, an increase of 40% over the original PRISM, and generated at least one structure for **1,157 of those (94%)**, versus **753** for antiSMASH 5 — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- False-positive comparison (PRISM authors' own manual annotation): up to **55%** of antiSMASH-only BGCs were false positives, versus up to **37%** of PRISM-only BGCs — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Accuracy metric is Tanimoto coefficient between chemical fingerprints of predicted vs true structure. Significance only: predicted-vs-true Tc exceeded random non-matched pairs with *** p < 0.001 / ** p < 0.01 / * p < 0.05 (two-sided t-test, Fig. 2e); max-vs-median Tc per cluster p < 10⁻¹⁵; head-to-head on n = 385 BGCs, PRISM 4 beat antiSMASH 5 and NP.searcher at p < 10⁻¹⁵ (paired Brunner–Munzel) — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- **The actual median Tc values, overall and by class, appear only in Figure 2e and are not stated in the body text** — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- For many clusters the true product is unknown, so direct accuracy testing is limited: "Because the true structures of the metabolites encoded by these loci are not known, the authors were unable to directly assess the accuracy of structure prediction" — [Nat Commun 2020 via search](https://www.nature.com/articles/s41467-020-19986-1)
- Earlier PRISM lineage figures (different papers, do **not** attribute to PRISM 4): RiPP-PRISM reported a median Tanimoto of about **0.70** on known compounds; thiotemplated (NRPS/PKS) predictions a median near **0.25** — [search summary of PRISM lineage](https://pmc.ncbi.nlm.nih.gov/articles/PMC7699628/)
- Output: "PRISM generates rich interactive web pages as output, including HTML5-based graphics"; PRISM output files for the analysed genomes were deposited **in JSON format** on Zenodo; predicted structures are compared as **SMILES** — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Web server: http://prism.adapsyn.com . Only the *analysis* code is on GitHub (https://github.com/Adapsyn/prism-4-paper). **Standalone/Docker availability and licence for PRISM 4 itself are not stated in the paper** — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- **Masses/formulas:** not an output. Molecular weight was computed with **RDKit** by the authors for analysis purposes, and structures under 100 Da were filtered out — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Bioactivity component: SVMs over five activity classes (antibacterial, antifungal, antiviral, antitumour, immunomodulatory), validated by ten-fold cross-validation and judged by AUC against random expectation (Wilcoxon rank-sum, all p < 10⁻¹⁵). Chemical-fingerprint models beat Pfam-domain models by "a mean increase of 7.5% in the AUC" (p < 10⁻¹⁵). **Per-class AUC values appear only in Fig. 4a.** At 10% FDR, PRISM 4 called 1,589 antibacterial, 331 antiviral, 289 immunomodulatory, 272 antifungal and 248 antitumour BGCs — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- Runtime: not reported per genome; optimisation reduced runtime "by approximately an order of magnitude over PRISM 3", and the web app distributes runs horizontally over cloud infrastructure — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- A granted US patent covers the approach: US 11,842,798, "Natural product and genetic data analysis and discovery system, method and computational platform therefor" — [USPTO](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/11842798)

**Successors / adjacent 2024–2025 tools**
- **Seq2PKS** (Mohimani lab, *Nat Commun* 15 (2024), doi 10.1038/s41467-024-49587-1): predicts mature type I cis-AT polyketide structures and couples them to computational MS. Its ExtraTrees domain classifier is cited at **94% accuracy** by a 2025 review (separate from the structure benchmark) — [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1); [2025 review](https://www.mdpi.com/1660-3397/23/7/261)
- **DeepSeMS** (bioRxiv 2025.03.02.641084, March 2025): a large-language-model approach mapping BGCs to SMILES. Reported comparison table gives antiSMASH 7 a 63.50% "success rate" and **0.00% structure recovery**, and PRISM 4 88.96% / **8.11%** — [DeepSeMS preprint](https://www.biorxiv.org/content/10.1101/2025.03.02.641084v1.full). **Flag:** the full text could not be retrieved (HTTP 429 on two attempts); these numbers come from a search-engine summary of the preprint, are developer-reported, and the metric definitions were not verified.

### Inferences
- PRISM 4 is effectively a **hosted web service under commercial control** for the user's purposes. Submitting hundreds of bacterial genomes to prism.adapsyn.com is a throughput, terms-of-use and data-governance question, not just a technical one, and the paper provides no documented batch API, rate limit, or licence. Any plan that depends on PRISM at scale needs direct contact with Adapsyn before engineering against it.
- The paper's accuracy reporting style — significance against random, with the actual Tc distribution relegated to a figure — is itself a soft-ground signal. "Significantly better than random" on a Tanimoto scale is a very low bar and does not establish that a predicted structure is close enough for derived physicochemical properties to be meaningful.
- PRISM's own QSAR-on-predicted-structures component is the closest published precedent for what the user is contemplating in Topic 4, and its honest framing is instructive: the gain over a sequence-only (Pfam-domain) baseline was **7.5% AUC**. That is a real but modest gain, which bounds how much signal the predicted chemistry adds over simply using the BGC's domain content.

### Gaps
- Median Tanimoto values by compound class for PRISM 4 — in Figure 2e only; would need the figure or source data from the Zenodo deposit.
- Per-class bioactivity AUCs — Figure 4a only.
- Whether a PRISM 5 or any successor exists as of 2026 — no evidence found either way in the searches run.
- PRISM 4 licence terms, rate limits, and whether a batch/programmatic API exists.

---

## 3. RiPP-specific prediction tools

### Takeaway
RiPPs are genuinely the special case: a predicted core peptide plus a predicted set of post-translational modifications yields a candidate mass almost directly, and antiSMASH already does this. The dedicated tools mostly add **precursor discovery in novel/unannotated classes** (decRiPPter, NLPPrecursor, RiPPER) or **cross-link/structure elaboration** (RiPPMiner, seq2ripp), not better masses. Crucially, an independent three-way comparison found the ML precursor classifiers disagree wildly with each other and that their real accuracy "cannot be determined".

### Cited Findings

**RiPPMiner** (*Nucleic Acids Research* 2017, 45:W1, W80–W88)
- SVM-based; predicts cleavage site and cross-links — [NAR 2017](https://academic.oup.com/nar/article/45/W1/W80/3819234)
- Input: "amino acid sequence of RiPP precursor in fasta format" for class prediction; cross-link prediction examples take a **core peptide sequence** — [NAR 2017](https://academic.oup.com/nar/article/45/W1/W80/3819234)
- Output: HTML with predicted structure and class, plus "chemical structures of the cross-linked RiPP in **SMILES** format" — [NAR 2017](https://academic.oup.com/nar/article/45/W1/W80/3819234)
- Cross-link prediction covers lanthipeptides, thiopeptides, lasso peptides and cyanobactins — [NAR 2017](https://academic.oup.com/nar/article/45/W1/W80/3819234)
- A separate SMILES-based search returns the closest known RiPP structures, bounded by top-*n* (default 10) or a Tanimoto cutoff — [NAR 2017](https://academic.oup.com/nar/article/45/W1/W80/3819234)
- A 2020 review lists the server at a legacy IP-based URL (http://202.54.226.242/~priyesh/rippminer2/), so the live address may have changed or lapsed — [CSBJ 2020 review](https://spj.science.org/doi/full/10.1016/j.csbj.2020.06.032)

**DeepRiPP / NLPPrecursor** (*PNAS* 2019, 116:52)
- NLPPrecursor reported a **98% positive predictive value** discriminating true RiPP precursors from non-precursor ORFs, and **95% accuracy** classifying precursors into biosynthetic subfamilies, validated on a dataset the authors state is entirely independent of the training set — [PNAS 2019](https://www.pnas.org/doi/10.1073/pnas.1901493116)
- N-terminal cleavage site prediction reported at ~90% accuracy (source text fragmentary; treat with caution) — [PNAS 2019](https://www.pnas.org/doi/10.1073/pnas.1901493116)
- Scale: identified **22,361** unique RiPP precursor peptides in genome-wide searches, more than 6× as many as RiPP-PRISM — [PNAS 2019](https://www.pnas.org/doi/10.1073/pnas.1901493116)
- Trained on >3,000 RiPP precursors, a much larger set than RiPPMiner's — [CSBJ 2020 review](https://spj.science.org/doi/full/10.1016/j.csbj.2020.06.032)

**decRiPPter**
- Single SVM finding precursors regardless of class, aimed at **novel** RiPP classes; builds on precursor calls to prioritise regions — [CSBJ 2020 review](https://spj.science.org/doi/full/10.1016/j.csbj.2020.06.032)
- A reported later version used a curated set of **501 validated precursor sequences from 39 classes**, with models reaching FPR < 0.05 (second-hand, from a review) — [CSBJ 2020 review](https://spj.science.org/doi/full/10.1016/j.csbj.2020.06.032)
- A Wageningen MSc thesis found predictions on decRiPPter-predicted putative precursors were "largely negative", flagging this as a concern about predictive value — [RUG thesis](https://fse.studenttheses.ub.rug.nl/29005/1/mBIO_2022_BoneschanskerMP.pdf)

**RiPPER**
- Works from a **user-defined biosynthetic enzyme**, collecting nearby small ORFs and clustering precursors; a review notes genomic proximity alone does not establish biochemical linkage — [CSBJ 2020 review](https://spj.science.org/doi/full/10.1016/j.csbj.2020.06.032)

**Independent head-to-head — the key reliability datapoint**
- A *Streptomyces* study ran NLPPrecursor, NeuRiPP and decRiPPter over the same small-ORF set. The three tools had only a small overlap (10,691 hits). NLPPrecursor called ~6× more positives than decRiPPter; NeuRiPP about half. The authors state plainly: "the exact accuracy of these tools cannot be determined, as it is unclear which of these hits are false positives, and which are hits in novel RiPP BGCs" — [figshare: "Three machine-learning-based RiPP precursor classifiers give highly different results"](https://figshare.com/articles/figure/Three_machine-learning_based_RiPP_precursor_classifiers_give_highly_different_results_/13479684/1)

**seq2ripp / HypoRiPPAtlas** (*Nature Communications* 14 (2023), doi 10.1038/s41467-023-39905-4) — the most MS-oriented RiPP tool
- An "Atlas of hypothetical natural product structures for in silico database search of tandem mass spectra", built by mining genomes with seq2ripp, an ML RiPP predictor — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)
- Source genomes: the paper reports hypothetical RiPPs from **22,671 complete microbial genomes**; the live server currently states 17,806 complete RefSeq genomes plus 77 plant transcriptomes (counts are version-dependent) — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4); [hyporippatlas.npanalysis.org](https://www.nature.com/articles/s41467-023-39905-4)
- Can also ingest BGCs from IMG-ABC, the antiSMASH database, and BiG-SLiCE — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)
- **Input:** complete-genome FASTA plus mass spectra as MGF, mzXML or mzML; each run needs a name — [seq2ripp README](https://github.com/mohimanilab/seq2ripp/blob/main/README.md)
- **Output:** four tables — theoretical BGCs, theoretical RiPP ORFs, theoretical RiPP cores, theoretical RiPPs — downloadable as **JSON or CSV**, plus FASTA for BGCs/ORFs/cores. For custom runs the RiPPs table adds a **Dereplicator+ molecule-spectrum matching score** for the best explaining spectrum — [seq2ripp README](https://github.com/mohimanilab/seq2ripp/blob/main/README.md)
- Hypothetical molecules can be filtered by taxonomic clade and queried with Dereplicator+ (available via GNPS); MS fragmentation is predicted for the hypothetical molecules alongside known RiPPs from PubChem and NP-Atlas — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)
- The authors note some predicted RiPPs may be spurious and need MS validation — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)
- NLPPrecursor was included in HypoRiPPAtlas's six-method genome-mining benchmark; it verifies whether an input sequence is a RiPP precursor and, if so, predicts class and core sequence — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)

### Inferences
- For a user with **no MS data today**, seq2ripp/HypoRiPPAtlas is the highest-value RiPP tool to pre-position: it produces a parseable JSON/CSV catalogue of theoretical cores and RiPPs now, and the same artefact becomes directly searchable the moment MS2 arrives, because Dereplicator+ scoring is already wired in. But its *input* contract (genome FASTA + spectra) means a genome-only run exercises only half the pipeline.
- The three-way classifier disagreement is the strongest reason to treat any single RiPP precursor caller's output as a *hypothesis-generation* list, not a filtered candidate set. A defensible design is consensus: count how many independent callers agree on a given small ORF, and rank by agreement rather than by any one tool's score.
- antiSMASH 8's built-in RiPP modules plus their `monoisotopic_mass`/`alternative_weights` already give what the dedicated tools mostly do not: numbers. The dedicated tools add **recall in novel classes** (decRiPPter, NLPPrecursor) and **cross-link chemistry** (RiPPMiner), which matter for structure but not for a first-pass mass list.
- The MEME/FIMO removal in antiSMASH 8 degrades RODEO scoring for exactly the four RiPP classes the user would most want to score, which raises the relative value of running an external precursor caller alongside.

### Gaps
- No 2023–2026 RiPP tool beyond seq2ripp/HypoRiPPAtlas was surfaced by the searches run. The searches did not specifically target 2024–2026 RiPP tooling; a dedicated search would be needed to rule out newer entrants.
- seq2ripp's dependencies, GPU requirement, runtime, licence and supported RiPP classes are not stated in its README content retrieved.
- RiPPMiner's current live URL and whether the server is still maintained.
- NeuRiPP's own reported accuracy (it appears only in the three-way comparison).

---

## 4. Drug-likeness and property scoring on predicted structures

### Takeaway
I found **no published study that computes Lipinski, QED, NP-likeness or synthetic accessibility on antiSMASH-predicted SMILES**, and the one published precedent for QSAR on BGC-predicted structures (PRISM 4's own bioactivity SVMs) gains only 7.5% AUC over a sequence-only baseline. Combined with benchmark evidence that antiSMASH and PRISM recover the exact structure of a known compound essentially 0% and ~8% of the time respectively, running classical drug-likeness metrics on predicted SMILES is not defensible as a filter. Separately, and independently of prediction error, Lipinski's Ro5 is the wrong question for bacterial natural products.

### Cited Findings

**Error propagation — the hard numbers**
- Seq2PKS benchmark on **80 known cis-AT polyketide gene clusters from MIBiG**: at a Tanimoto similarity threshold of **1** (exact structural match to the true compound), Seq2PKS recovered **8** molecules, while **PRISM and antiSMASH each recovered zero** — [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1)
- In the same benchmark, best Tanimoto similarity was **0.65 for PRISM** and **0.30 for antiSMASH**. The authors note antiSMASH predicts only hypothetical core structures rather than mature compounds, so a lower Tanimoto is expected — [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1)
- Seq2PKS's own looser-threshold figures conflict between copies of the paper (13 molecules at Tc ≥ 0.6 in one version; 7 and 4 for two versions of the tool in another) — [search comparison of paper copies](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11199612/)
- DeepSeMS preprint (March 2025) reports **structure recovery of 0.00% for antiSMASH 7 and 8.11% for PRISM 4** — [DeepSeMS preprint](https://www.biorxiv.org/content/10.1101/2025.03.02.641084v1.full). **Flag:** developer-reported, preprint, retrieved via search summary only (full text blocked).
- Upstream of structure: PARAS, the current best adenylation-domain substrate predictor, reports ~**88%** top accuracy on substrate-stratified splits and ~**83%** on taxonomy-stratified splits, with bacterial domains at ~**89%** vs fungal ~**48%** — [PARAS bioRxiv v2](https://www.biorxiv.org/content/10.1101/2025.01.08.631717v2.full.pdf). The v1 preprint reported ~91% on class-based splits vs ~59% for NRPSPredictor2 when "no call" counts as wrong — [PARAS bioRxiv v1](https://www.biorxiv.org/content/10.1101/2025.01.08.631717v1.full)
- Independent-ish check: DeepAden reports F1 0.754 vs PARAS 0.738; on a 201-domain benchmark its top-3 accuracy advantage over PARAS and NRPStransformer was only 2.5–5% and not statistically significant across all ranges. The same work reports PARAS handled single-substrate cases well but missed multi-substrate features — [DeepAden bioRxiv](https://www.biorxiv.org/content/10.1101/2025.05.21.655435v1.full); [v2](https://www.biorxiv.org/content/10.1101/2025.05.21.655435v2.full)
- General caution: heterologously produced lanthipeptides "will not necessarily be structurally identical to the authentic natural product but may be similar enough to still be bioactive" — i.e. even *experimentally produced* structures diverge from the authentic compound — [RSC Nat Prod Rep genome mining review](https://pubs.rsc.org/np/article/38/11/2100/735788/Genome-mining-methods-to-discover-bioactive)
- A reviewer of a 2025 pyoverdine genome-mining study: "predicting structures based on gene clusters is still challenging, especially pyoverdines as the gene clusters are often spread to different locations in the genome", and criticised the authors for not including MS/MS data, "making it impossible to validate their structures" — [eLife reviewed preprint](https://elifesciences.org/reviewed-preprints/96719/reviews)
- The genome–metabolome gap: only **25%** of predicted BGCs have known products — [MDPI 2025 review of 185 novel microbial NPs 2018–2024](https://www.mdpi.com/1660-3397/23/7/261)
- Low-quality, fragmented genomes produce low-quality BGC annotations in antiSMASH — [eLife reviewed preprint, metallophores](https://elifesciences.org/reviewed-preprints/109154/reviews)

**Published use of drug-likeness / property metrics in this space**
- **Negative finding:** a targeted search for studies applying Lipinski's Ro5 or QED to antiSMASH-predicted SMILES returned none; the results covered antiSMASH itself and not any downstream drug-likeness analysis — [search of antiSMASH + Lipinski/QED](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320115/)
- The closest published precedent is PRISM 4's own QSAR on predicted structures: chemical-fingerprint models of bioactivity outperformed Pfam-domain (sequence-only) models by a **mean 7.5% increase in AUC** (p < 10⁻¹⁵) — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- A 2025 *Medicinal Research Reviews* review of AI-driven NP drug discovery describes seeding generative models with NP scaffold libraries and then filtering with property predictors including **QED and synthetic accessibility**, alongside potency, novelty and selectivity objectives — [Lavecchia, Med Res Rev 2025](https://onlinelibrary.wiley.com/doi/10.1002/med.70098)
- **MS2Prop** takes the opposite direction — predicting chemical properties directly from MS/MS spectra rather than from genomes — [MS2Prop bioRxiv](https://www.biorxiv.org/content/10.1101/2022.10.09.511482v1.full.pdf)

**Is Ro5 even the right question for natural products?**
- Doak, Over, Giordanetto & Kihlberg, "Oral Druggable Space beyond the Rule of 5", *Chemistry & Biology* 2014: oral drugs exist far beyond Ro5; natural products and structure-based design from peptidic leads are key sources of oral bRo5 drugs. Proposed extended limits for oral bioavailability: **MW ≤ 1000 Da, −2 ≤ cLogP ≤ 10, HBD ≤ 6, HBA ≤ 15, PSA ≤ 250 Å², NRotB ≤ 20** — [Chem Biol 2014](https://www.cell.com/ccbio/fulltext/S1074-5521(14)00289-0)
- Kihlberg's three-zone framework: traditional Ro5; extended Ro5 (eRo5, the natural tail of the distribution); and bRo5, where hydrophobic collapse and internally satisfied HBD–HBA pairs govern permeability — [Chem Biol 2014](https://www.sciencedirect.com/science/article/pii/S1074552114002890)
- Counterpoint — many NPs *do* comply: 60% of the 126,140 unique compounds in the Dictionary of Natural Products have **no** Ro5 violations — [Developing a Drug-like Natural Product Library, J Nat Prod 2008](https://pubs.acs.org/jnprdf/article-abstract/71/3/464/1650268/Developing-a-Drug-like-Natural-Product-Library)
- Of 24 natural products that led to approved drugs (1970–2006), half sit in the "Lipinski universe" and half in a "parallel universe" violating the rules; the latter remain largely compliant on logP and HBD specifically — [search summary of NP drug-likeness analyses](https://ueaeprints.uea.ac.uk/id/eprint/35115/)
- Known oral bRo5 natural products: cyclosporine A (~1,202 Da), rifampicin (~800 Da, six HBDs, >50% oral bioavailability), paclitaxel, rapamycin, vinorelbine — [CASRAI Ro5 guide](https://casrai.org/guides/lipinski-rule-of-five)
- The Ro5 measures only physicochemical solubility and passive permeability and says nothing about biological potency; some NPs circumvent it by resembling endogenous metabolites (active transport) — [CASRAI](https://casrai.org/guides/lipinski-rule-of-five); [Wikipedia, Lipinski's rule of five](https://en.wikipedia.org/wiki/Lipinski's_rule_of_five)
- Lipinski is widely reported to have stated the rule does not apply to natural products. **Flag:** the clearest phrasing of this found was on a ResearchGate forum post, so it is second-hand — [ResearchGate discussion](https://www.researchgate.net/post/Lipinskis_Rules_Are_these_really_useful_to_check_drug_likeness2)

**Alternatives: NP-specific scoring**
- QED > 0.67 is the conventional "attractive"/drug-like threshold. In the NAPRORE-CR natural products database only **14.21%** of compounds met the typical drug-like profile — [NAPRORE-CR, J Chem Inf Model 2025](https://pubs.acs.org/jcisd8/article/65/19/10269/3687935/Natural-Products-Repository-of-Costa-Rica-NAPRORE)
- NP-likeness score separates compound classes strongly: mean **0.98** for the KEGG MINE of computationally predicted enzyme-promiscuity products, **0.77** for KEGG itself, and **−0.52** for a random 500,000-compound PubChem sample — [MINEs, J Cheminform 2015](https://pubmed.ncbi.nlm.nih.gov/26322134)
- Marine natural products "generally exhibit lower drug-likeness and synthetic accessibility due to their complex and sizable structures" — [NAPRORE-CR / marine NP analysis](https://pubs.acs.org/jcisd8/article/65/19/10269/3687935/Natural-Products-Repository-of-Costa-Rica-NAPRORE)

### Inferences
- The decisive argument is structural, not statistical. Drug-likeness metrics are **non-local functions of the whole molecule**: MW, cLogP, HBD/HBA counts and PSA are dominated by exactly the tailoring chemistry (glycosylation, halogenation, methylation, acylation, macrocyclisation) that antiSMASH's `polymer`/`smiles` scaffold omits by construction, and that PRISM enumerates combinatorially rather than resolves. A single missing sugar shifts MW by ~162 Da and PSA by a large margin while barely moving a fingerprint Tanimoto. So a Tanimoto of 0.65 to the true structure — PRISM's *best* on the Seq2PKS benchmark — is compatible with order-of-magnitude-irrelevant Lipinski output. A metric can be "significantly better than random" on Tanimoto and still be useless for property derivation.
- The combinatorial output makes this worse, not better. PRISM emits up to 100 structures per BGC with no calibrated probability over them. Computing QED across that library yields a *distribution* whose spread is an artefact of enumeration breadth, not of the biology. Taking the max, mean or any single member is arbitrary. If used at all, properties should be reported as a range with the library size stated, and never thresholded.
- Given 0/80 exact recovery for antiSMASH and ~8% for PRISM, the honest statement is: **predicted-structure drug-likeness is a ranking heuristic at best and a false-confidence generator at worst.** It should never gate a candidate out of the list, because a Lipinski violation computed on a wrong structure is not evidence about the real compound.
- Even with a perfect structure, Ro5 would be the wrong filter. Bacterial NRPS/PKS products sit squarely in bRo5 space, and the user's stated goal (novel metabolites with drug potential) includes antibiotic classes — glycopeptides, macrolides, lipopeptides — that are therapeutically important precisely because they violate Ro5. Applying Ro5 would preferentially discard the most interesting hits. Kihlberg's extended bRo5 limits (MW ≤ 1000, HBD ≤ 6, PSA ≤ 250 Å²) are a defensible alternative *if* a property filter is wanted at all.
- NP-likeness is the one metric where the prediction error may be tolerable, because it scores *scaffold character* (ring systems, sp³ fraction, fragment distributions) rather than additive whole-molecule properties — and scaffold character is the part antiSMASH and PRISM get least wrong. This is an inference from how the metrics are constructed, not a cited benchmark.
- A more defensible substitute for property scoring on hundreds of genomes with no MS: rank on **novelty and class** rather than predicted drug-likeness. Concretely — distance to MIBiG 4.0 / ClusterCompare references (already in the pipeline), GCF novelty, biosynthetic class priors (e.g. the user's target-class reasoning about which classes historically yield antibacterials), and the RiPP mass list. That uses only predictions whose accuracy is actually characterised.
- PRISM's own 7.5%-AUC-over-sequence-baseline result quantifies the ceiling: the predicted chemistry adds real but small information about bioactivity relative to just the BGC's domain content. Any in-house QSAR on predicted SMILES should be benchmarked against a domain-content-only baseline, or it is untestable.

### Gaps
- No quantitative study was found that directly measures **how far a derived physicochemical property (MW, logP, QED) drifts between a predicted and a true structure at a given Tanimoto similarity.** This is the exact number that would settle the question, and it does not appear to exist in the literature. It would be straightforward to generate in-house from the MIBiG gold-standard set.
- No explicit published *critique* of computing drug-likeness on BGC-predicted structures was found. The absence of both the practice and its critique in the literature is itself informative, but it means there is no citable authority to point to.
- DeepSeMS's metric definitions ("success rate" vs "structure recovery") could not be verified.
- Whether PRISM's combinatorial libraries carry any ranking or probability over the enumerated structures.

---

## 5. Predicting molecular formula or monoisotopic mass directly from a BGC

### Takeaway
Only the RiPP route gives a mass directly and today: antiSMASH's own RiPP modules emit `monoisotopic_mass`, `molecular_weight` and an `alternative_weights` list per predicted prepeptide, and HypoRiPPAtlas/seq2ripp industrialises this across tens of thousands of genomes. For NRPS/PKS there is **no tool that emits a mass as a first-class output**; masses are obtained indirectly by generating structures and letting an MS-matching engine (Dereplicator+, NRPminer, Seq2PKS) compute fragment masses, which requires MS2, not MS1.

### Cited Findings
- antiSMASH RiPP prepeptides carry `monoisotopic_mass`, `molecular_weight` and `alternative_weights` as explicit JSON keys and GenBank qualifiers — [prepeptide.py](https://raw.githubusercontent.com/antismash/antismash/master/antismash/common/secmet/features/prepeptide.py)
- PRISM 4 does **not** output masses; the authors computed MW with RDKit externally for analysis — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- HypoRiPPAtlas predicts MS fragmentation of its hypothetical molecules alongside known RiPPs from PubChem and NP-Atlas, and exposes them to Dereplicator+ search — [Nat Commun 2023](https://www.nature.com/articles/s41467-023-39905-4)
- Dereplicator+ builds a fragmentation graph for each predicted structure and scores each spectrum by how many peaks match fragment masses; it supports variable/"blind modification" search of any mass, so partial structures can still match — [NPOmix, PNAS Nexus 2022](https://academic.oup.com/pnasnexus/article/1/5/pgac257/6847575)
- NRPminer (*Nat Commun* 12 (2021), doi 10.1038/s41467-021-23502-4) predicts NRP structures from BGCs and matched 28 spectra representing 11 previously unreported cyclic NRPs to two BGCs; it reported a modification mass of **99.068** matching valine — [Nat Commun 2021](https://www.nature.com/articles/s41467-021-23502-4)
- NPDiscover generalises Dereplicator+ to predict whether a spectrum comes from a variant carrying an unknown mass shift, because exact-mode search "misses NRPs with unknown modifications" — [search summary of NPDiscover](https://image-ppubs.uspto.gov/dirsearch-public/print/downloadPdf/12712052)
- NPOmix is an ML classifier linking MS/MS fragmentation to BGCs; in its worked example GNPS and Dereplicator+ returned no library hits for the metabolite spectra, and NPOmix used Dereplicator+ predictions (e.g. brasilicardin A) to link a spectrum to its correct BGC — [PNAS Nexus 2022](https://academic.oup.com/pnasnexus/article/1/5/pgac257/6847575)
- Seq2Saccharide (2025) extends the same computational-MS + genome-mining pattern to oligosaccharides and aminoglycosides — [PubMed 40964993](https://pubmed.ncbi.nlm.nih.gov/40964993/)
- antiSMASH 8's terpene module names specific products (e.g. germacradienol, geosmin), which are known compounds with known exact masses — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805)

### Inferences
- **What is checkable with MS1 alone:** RiPP `monoisotopic_mass` and the `alternative_weights` ladder from antiSMASH; named terpene products resolved to formulas by database lookup. Both are mass lists, which is exactly the MS1 contract.
- **What needs MS2:** any NRPS/PKS prediction. The `polymer` string gives monomer identities but no tailoring, so summing monomer residue masses yields a scaffold mass that is systematically *lower* than the true compound by an unknown and variable amount (methylations, halogenations, glycosylations, oxidations). An MS1 search on that number would mostly miss. Dereplicator+/NRPminer work around this with blind-modification matching, which is intrinsically an MS2 operation.
- **What needs NMR:** stereochemistry, regiochemistry of tailoring, and macrocyclisation topology — none of which any of these tools determines reliably, and none of which MS resolves.
- Practical consequence for a no-MS-today pipeline: the defensible deliverable now is a **per-genome candidate mass list from the RiPP modules**, stored with its `score`, `rodeo_score`, class and core sequence, plus a seq2ripp theoretical-core catalogue. Everything NRPS/PKS should be stored as scaffold evidence and novelty signal, not as a mass or a property.
- Computing a scaffold mass from the `polymer` string anyway is still worth doing as a **lower bound**, provided it is labelled as such and never used as an MS1 search key on its own. It is a useful ordering statistic (big NRPS ≈ big molecule) and costs nothing.

### Gaps
- No tool was found that outputs a predicted **molecular formula** (as opposed to a mass) from a bacterial BGC.
- No published measurement of how large the scaffold-to-mature mass gap typically is for NRPS/PKS products (i.e. the expected Da offset from unmodelled tailoring), which would be needed to set an MS1 search window.
- Whether antiSMASH 8 emits any mass for the thiopeptide "mature" forms specifically.

---

## Cross-cutting: per-prediction-type reliability, MS-checkability, and where the literature disagrees

### Takeaway
Reliability degrades sharply down the chain: domain detection is solid, substrate calls are ~83–89% for bacteria, monomer ordering is unquantified, and full-structure recovery is near zero. The literature's disagreements are mostly artefacts of different tasks being compared as if they were the same task.

### Cited Findings — reliability by prediction type
| Prediction | Best evidence | Figure | Source |
|---|---|---|---|
| A-domain substrate call | PARAS, developer-reported, bacterial taxonomy-stratified split | ~89% | [PARAS v2](https://www.biorxiv.org/content/10.1101/2025.01.08.631717v2.full.pdf) |
| A-domain substrate call | PARAS, fungal taxonomy-stratified | ~48% | [PARAS v2](https://www.biorxiv.org/content/10.1101/2025.01.08.631717v2.full.pdf) |
| A-domain substrate call | Prior generation (NRPSPredictor2), no-call counted wrong | ~59% | [PARAS v1](https://www.biorxiv.org/content/10.1101/2025.01.08.631717v1.full) |
| PKS domain classification | Seq2PKS ExtraTrees, cited by review | 94% | [MDPI 2025](https://www.mdpi.com/1660-3397/23/7/261) |
| RiPP precursor vs non-precursor | NLPPrecursor, developer-reported PPV | 98% | [PNAS 2019](https://www.pnas.org/doi/10.1073/pnas.1901493116) |
| RiPP subfamily classification | NLPPrecursor, developer-reported | 95% | [PNAS 2019](https://www.pnas.org/doi/10.1073/pnas.1901493116) |
| RiPP precursor calling, independent | Three classifiers on same ORFs | Small overlap; "accuracy cannot be determined" | [figshare](https://figshare.com/articles/figure/Three_machine-learning_based_RiPP_precursor_classifiers_give_highly_different_results_/13479684/1) |
| BGC detection coverage | PRISM 4 on 1,281 gold-standard BGCs | 96% detected, 94% structured | [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML) |
| Exact full-structure recovery (cis-AT PKS, n=80) | Seq2PKS benchmark at Tc = 1 | antiSMASH 0, PRISM 0, Seq2PKS 8 | [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1) |
| Best-case structure similarity | Seq2PKS benchmark | PRISM Tc 0.65; antiSMASH Tc 0.30 | [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1) |
| Structure recovery (preprint, flagged) | DeepSeMS comparison | antiSMASH 7: 0.00%; PRISM 4: 8.11% | [DeepSeMS](https://www.biorxiv.org/content/10.1101/2025.03.02.641084v1.full) |
| Bioactivity class prediction | PRISM 4 fingerprint vs Pfam-domain baseline | +7.5% AUC | [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML) |

### Cited Findings — where the literature disagrees
- **BGC counts differ by tool and settings.** In a soil Actinomycetes study antiSMASH and PRISM predicted 629 and 295 BGCs respectively; the authors attribute much of the gap to antiSMASH being run in "relaxed" mode, an option PRISM lacks — [bioRxiv 2021.08.11.456034](https://www.biorxiv.org/content/10.1101/2021.08.11.456034v1.full)
- **False-positive rates are contested and author-aligned.** PRISM's developers report up to 55% of antiSMASH-only BGCs as false positives vs up to 37% of PRISM-only — [Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7699628/fullTextXML)
- **The tools are not doing the same task.** Seq2PKS explicitly notes antiSMASH predicts hypothetical *core* structures rather than mature compounds, so lower Tanimoto against the real compound is expected and not evidence of a worse tool — [Nat Commun 2024](https://www.nature.com/articles/s41467-024-49587-1)
- **No independent benchmark settles antiSMASH vs PRISM.** Every head-to-head retrieved was authored by one of the competing groups — [search across benchmarks](https://www.nature.com/articles/s41467-024-49587-1)
- Known-chemistry bias is acknowledged even by tool authors: a 2025 metallophore genome-mining preprint concedes its dependence on known chelating moieties and transporter families "constrains its ability to detect novel metallophore architectures" — [eLife reviewed preprint](https://elifesciences.org/reviewed-preprints/109154/reviews)

### Inferences
- Reporting conventions differ systematically between developer papers (which report significance vs random, or coverage) and benchmarks (which report exact recovery). A reader who sees only "significantly better than random Tanimoto" will substantially overestimate what these tools deliver. The pipeline's documentation should record *which* convention each stored number came from.
- The single most defensible accuracy claim in the whole chain, for bacteria, is the A-domain substrate call at roughly 83–89%. Everything downstream of it compounds. For an eight-module NRPS, independent 85% per-module accuracy implies ~27% chance of getting the full monomer set right — and that is before ordering, cyclisation and tailoring. This arithmetic is mine, not cited, but it is consistent with the observed 0/80 exact recovery.
- Monomer **ordering** accuracy is essentially unquantified in the retrieved literature. antiSMASH's `ordering` field assumes colinearity, which is known to fail for trans-AT and iterative systems. This is a silent soft spot in the pipeline's existing extraction.

### Gaps
- No published per-module or per-ordering accuracy figure for NRPS/PKS monomer ordering.
- No truly independent (third-party) benchmark of antiSMASH vs PRISM structure prediction.
- DeepSeMS and PARAS/DeepAden figures are all from preprints as of the searches run; peer-reviewed versions may differ.
