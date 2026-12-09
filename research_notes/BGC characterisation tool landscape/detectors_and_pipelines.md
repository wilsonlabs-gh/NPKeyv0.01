# Parallel BGC detectors and real-world natural-product discovery pipelines

Research date: 2026-11-26. All publication dates stated explicitly. Bacterial focus unless noted.
Scope note: Part A is background for deferred work; Part B is about what actually produced compounds.

---

## A1. What are the credible parallel detectors, and what do they actually do?

### Takeaway
Only three non-antiSMASH detectors have real traction — GECCO (CRF over protein domains), DeepBGC (BiLSTM over Pfam), and SanntiS (CNN+BiLSTM over InterPro) — and all three are domain-sequence learners that produce *shorter* regions than antiSMASH. The 2024–2026 wave is protein-language-model based and almost entirely preprint-stage; none has an independent benchmark.

### Cited Findings

**GECCO** (Carroll, Larralde, Fleck, Ponnudurai, Milanese, Cappio, Zeller — Zeller lab)
- Method: a conditional random field predicts, per feature (protein domain), whether it belongs to a BGC; predicted clusters are then sorted into MIBiG classes with a random forest. Posted as a bioRxiv preprint 2021-05-03 (doi 10.1101/2021.05.03.442509) — [bioRxiv](https://www.biorxiv.org/content/10.1101/2021.05.03.442509v1.full)
- Developer benchmark: GECCO was "over three times faster than both antiSMASH and DeepBGC" on a single CPU, and predicted "nearly twice as many BGCs as antiSMASH" across 12,221 genomes, but far fewer than DeepBGC — [bioRxiv preprint, via search summary](https://www.biorxiv.org/content/10.1101/2021.05.03.442509v1.full)
- Rule-free by design: a 2025 review of bacterial/phage protein function prediction notes GECCO "does not use a rule-based approach like antiSMASH, allowing the discovery of previously unrecognized biosynthetic gene clusters", and lists antiSMASH as liable to "miss highly novel biosynthetic gene clusters" — [MMBR 2025](https://journals.asm.org/doi/10.1128/mmbr.00022-25)
- Output/integration: GECCO emits GenBank plus TSV; its GenBank "only contain[s] standard features, but BiG-SLiCE requires additional metadata to load BGCs for analysis. Since v0.7.0, the `gecco convert` subcommand can convert GenBank files" (`gecco convert gbk --format bigslice`) — [GECCO integrations docs](https://gecco.embl.de/integrations.html)
- Packaged in nf-core/funcscan alongside antiSMASH and BiG-SLiCE — [funcscan 2.0.0 output docs](https://nf-co.re/funcscan/2.0.0/docs/output.html); [funcscan PR #519](https://github.com/nf-core/funcscan/pull/519)

**DeepBGC detector** (Hannigan, Prihoda et al., *Nucleic Acids Research* 2019, 47(18):e110)
- Pipeline: Prodigal gene calls → hmmscan against Pfam v31 (e-value < 0.01) → each domain encoded as a 102-dim vector (100-dim pfam2vec skip-gram embedding trained on domain order across 3,376 bacterial genomes, plus two flags for protein start/end) → bidirectional LSTM (128 units, dropout 0.2) scoring each domain → gene scores averaged → consecutive high-scoring genes merged into a BGC — [NAR 2019, PMC6765103](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Training set: 617 positive BGCs from the ClusterFinder training set; 10,128 *synthetic* negative clusters built by shuffling genes from reference genomes with BGC-similar regions removed — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Authors' own conclusion: ML models "should complement rule-based tools such as antiSMASH, not replace them" — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Repository: [github.com/Merck/deepbgc](https://github.com/Merck/deepbgc)

**SanntiS** (Sanchez et al., bioRxiv 2023.05.23.540769, v3; EBI/MGnify group)
- Works from InterPro signatures rather than Pfam alone; the authors report "a 13% increase in the number of annotated proteins in BGCs when compared with using Pfam alone" — [bioRxiv v3](https://www.biorxiv.org/content/10.1101/2023.05.23.540769v3.full)
- Architecture: a 1D convolutional layer plus a bidirectional LSTM, with a RandomForest post-filter, a MIBiG class head and an NPClassifier ensemble — [bioRxiv v3](https://www.biorxiv.org/content/10.1101/2023.05.23.540769v3.full); [HuggingFace model card](https://huggingface.co/microbiome-informatics/sanntis)
- Current release ships InterProScan 6.0.3.0 / InterPro 107.0 across 14 member databases — [HuggingFace model card](https://huggingface.co/microbiome-informatics/sanntis)

**2023–2026 wave (mostly preprints; treat claims as unverified)**
- **BGC-Prophet** — BGC "language processing" neural network; authors report it beats DeepBGC on false-positive rate and precision at the default 0.5 threshold, but trails on false negatives/recall — [bioRxiv 2023.11.30.569352](https://www.biorxiv.org/content/10.1101/2023.11.30.569352v1.full)
- **BGC-Finder / context-aware pLM** (bioRxiv 2025.04.29.651206, v1 posted 2025-04-29, v2 retitled "Uncovering Microbial Biosynthetic Potential with Genomic Context-aware Protein Language Model") — claims detection of "9.49% more biosynthetic-core genes and 27.70% more cytochrome P450s in 742 experimentally-validated BGCs" than traditional methods, plus attention-based identification of essential biosynthetic genes — [bioRxiv v2](https://www.biorxiv.org/content/10.1101/2025.04.29.651206v2)
- **BiGCARP** — models BGCs as chains of protein domains using ESM-1b transformer embeddings (Yang et al., PLOS Computational Biology) — [arXiv review citing it](https://arxiv.org/pdf/2603.20825)
- **GATOR-GC** (*Nucleic Acids Research* 2025, gkaf606) — targeted, architecture-based mining rather than de novo detection; authors report finding "over 4 million clusters resembling experimentally validated BGCs that antiSMASH version 7 misses" — [NAR 2025](https://academic.oup.com/nar/article/53/13/gkaf606/8192810)
- **DeepSeMS** (bioRxiv 2025.03.02.641084) — structure prediction from BGCs, not detection; claims structure predictions for 96.60% of cryptic BGCs — [bioRxiv](https://www.biorxiv.org/content/10.1101/2025.03.02.641084v1.full)
- **BGC-XPLORER** (2026) compares callers on a 42-locus set using GECCO v0.10.3 and antiSMASH v8.0.4 — [PMC13702941](https://pmc.ncbi.nlm.nih.gov/articles/PMC13702941)
- **PlantBGC** (arXiv 2607.27258, 2026) — plant-focused, out of scope here — [arXiv](https://arxiv.org/pdf/2607.27258)

### Inferences
- All three mature alternatives are *domain-sequence* models consuming the same Pfam/InterPro annotation layer. They are therefore correlated with each other and with antiSMASH's HMM layer; adding two of them buys less independence than the tool count suggests.
- GATOR-GC's "4 million clusters antiSMASH 7 misses" is a claim about *homologues of known clusters* found by architecture search, not about novel chemistry. For a group already running BiG-SLiCE against MIBiG, this overlaps heavily with what GCF assignment already does.

### Gaps
- I could not confirm whether the GECCO paper was ever published in a peer-reviewed journal; all searches returned only the 2021 bioRxiv preprint. Same for SanntiS (preprint v3, 2023) — flag both as preprint-only in the report.
- BGC-XPLORER's actual head-to-head numbers on its 42-locus set were not retrievable.

---

## A2. Is there a "Kawano 2025/2026" BGC paper? What is it?

### Takeaway
**Found, and it is not a detector.** Kawano et al. 2026 is a RoBERTa masked-language model over Pfam-domain tokens that predicts plausible domains in a BGC context, classifies compound class, and proposes domain combinations for *designing* artificial BGCs. It cannot be run as a parallel detector alongside antiSMASH, and it is trained on antiSMASH output.

### Cited Findings
- Full citation: Kawano T, Shiraishi T, Kuzuyama T, Umemura M. "A novel transformer-based platform for the prediction and design of biosynthetic gene clusters for (un)natural products." *PLOS Computational Biology*, 2026; 22(2):e1013181, doi:10.1371/journal.pcbi.1013181, PMID 41730013. Preprint 2025; accepted February 2026 — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- The framework is unnamed in the paper; the repository is `bgc-transformer` — [GitHub umemura-m/bgc-transformer](https://github.com/umemura-m/bgc-transformer); data/models at Zenodo doi:10.5281/zenodo.17577731
- Architecture: RoBERTa trained with masked language modelling; 8 hidden layers, 16 attention heads, hidden size 1,024, max 512 tokens, ~105.8M trainable parameters. Pfam domains are the tokens — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- Training data, four models: Model I = 239,021 antiSMASH-predicted bacterial BGCs (8.6M tokens); Model II = 2,664 Actinomycetes genomes; Model III = 9,748 bacterial genomes; Model IV = 11,884 bacterial + fungal genomes (70.5M tokens) — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- Domain-prediction benchmark on 2,492 MIBiG BGCs: Model IV ranked the true domain first in 58.3% of cases and in the top 10 in 83.0%; median rank 1 — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- Classification: overall accuracy / micro-F1 0.765, macro-F1 0.577 across antiSMASH classes, vs a Bag-of-Domains decision-tree baseline at 0.350 (depth 1) — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- Embeddings vs DeepBGC's pfam2vec: accuracy 0.81 vs 0.78, macro-F1 0.74 vs 0.69; but silhouette, Calinski–Harabasz and Davies–Bouldin scores were *worse* than pfam2vec's — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- **No benchmark against antiSMASH or GECCO as detectors.** antiSMASH supplies both the training labels and the class annotations; GECCO is not mentioned — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- Wet-lab validation is thin: a model-proposed FAD_binding_3 domain co-expressed with cyclooctatin genes cotB1–B4 in *Streptomyces albus* G153 gave trace amounts of an unknown metabolite whose formula matched cyclooctat-9-ene-5,7-diol but whose retention time differed — likely an isomer — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)

### Inferences
- This is a strictly circular artefact for detection purposes: trained on 239k antiSMASH regions, evaluated against antiSMASH class labels. Its one defensible use for this project would be as an *alternative embedding* for comparison-unit distances (a drop-in rival to pfam2vec), not as a second detector.
- Because it operates on Pfam token sequences, its output inherits whatever region boundaries the upstream caller produced — it cannot correct a boundary error, it only re-represents it.

### Gaps
- The paper gives no runtime, no genome-scale throughput figures, and no web server.

---

## A3. What changed in antiSMASH 8 detection versus antiSMASH 7?

### Takeaway
antiSMASH 8 (NAR 2025) went from 81 to 101 detectable cluster types, added ~15 new rule families and revised seven major existing rules — including NRPS, trans-AT PKS and terpene. Version-to-version rule changes alter both which regions exist and their extent, so any MIBiG distance is coupled to the antiSMASH version that produced it.

### Cited Findings
- Blin K et al., "antiSMASH 8.0: extended gene cluster detection capabilities and analyses of chemistry, enzymology, and regulation", *Nucleic Acids Research* 2025, 53(W1):W32, doi 10.1093/nar/gkaf334 — [NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [PMC12230676](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12230676/)
- Detectable cluster types expanded from 81 in version 7 to 101 in version 8 — [antiSMASH 8.0 changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/); baseline of 81 from [antiSMASH 7.0 paper, PMC10320115](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10320115/)
- New rules listed in the changelog: archaeal RiPPs, nitropropanoic acid, azoxy dimers and crosslinks, polyynes, deazapurines, polyhalogenated pyrroles, hydroxytropolones, hydrogen cyanide, darobactins, isocyanides, fungal CDPS, triceptides, lysine, CDPS, HR-T2PKS; the paper adds atropopeptides and bacterial/fungal cyclic dipeptides. Two azole-containing RiPP rules were *merged* into one "azole-containing RiPPs" rule — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- Rules **revised** (not merely added): terpene, mycosporine-like, NRPS-independent siderophore, trans-AT PKS, NRPS, NRPS-like, and fatty acid — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)
- Other detection-relevant changes: a CLI option to restrict detection to named rule types; improved handling of circular genomes including "cross-origin regions" spanning the origin; a terpenoid analysis module; new NRPS/PKS domains — [changelog](https://docs.antismash.secondarymetabolites.org/changelog/8.0/)

### Inferences
- A merged rule (the azole RiPP merge) and seven revised rules mean some v7 regions will have *different coordinates* in v8, not just different labels. For a pipeline that stores BiG-SLiCE distances, re-running detection with a new antiSMASH minor version is a breaking change to stored distances, and should be versioned as such.
- Cross-origin region support matters little for draft assemblies with contig breaks, but will change results for any closed genomes in the set.

### Gaps
- No published quantification of how many v7 regions shift coordinates or change product calls under v8. I found none.

---

## A4. Documented overlap and disagreement between antiSMASH and each alternative

### Takeaway
The one published genome-scale overlap number is DeepBGC's: only ~39% of DeepBGC predictions overlap antiSMASH, and ~5% of DeepBGC calls are found by no other method — of which ~70% have no confident class and half come from *Mycobacterium*. At the single-genome level the tools disagree wildly (antiSMASH 21, DeepBGC 97, GECCO 12 on the same genome).

### Cited Findings
- DeepBGC on reference genomes: ClusterFinder predicted 62,491 BGCs, antiSMASH 13,865, DeepBGC 10,926 (at 2% domain FPR) — [NAR 2019, PMC6765103](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Overlap: ~90% of DeepBGC predictions overlapped ClusterFinder, **~39% overlapped antiSMASH**, 35% overlapped both; 566 DeepBGC predictions (~5%) were found by no other method — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Quality of the novel fraction: of 227 novel DeepBGC BGCs with ≥5 domains, ~70% had no confident product class and ~49% came from *Mycobacterium* — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Sensitivity to antiSMASH's own calls: in *S. coelicolor*, DeepBGC recovered 21 of 28 antiSMASH BGCs at score threshold 0.1, but only 9 at threshold 0.9 — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- One concrete "antiSMASH missed it" example: a candidate *M. tuberculosis* cluster ~9 kb from neighbouring predictions, no confident class, low MIBiG similarity, containing acetyltransferase, glyoxalase/bleomycin-resistance and toxin–antitoxin genes; a related cluster (80% similarity) was found in another *M. tuberculosis* strain — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Counter-example of DeepBGC error: it classified a lycopene-like carotenoid cluster as terpenoid where antiSMASH treated it as primary metabolism — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- Single-genome three-way comparison (*Mycolicibacterium neoaurum* reference): antiSMASH 21 BGCs, DeepBGC 97, GECCO 12. 56 of 97 DeepBGC predictions were class "unknown". antiSMASH retained 16 unique BGCs (76% of its own predictions); GECCO had only **one** unique BGC — [BGC-QUAST preprint, bioRxiv 2026-05-07](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- GECCO's developers report ~2× as many BGCs as antiSMASH over 12,221 genomes — directionally the opposite of the BGC-QUAST single-genome result — [GECCO preprint](https://www.biorxiv.org/content/10.1101/2021.05.03.442509v1.full)

### Inferences
- **GECCO adds almost nothing on top of antiSMASH at the region level** on the one independent genome tested (1 unique BGC out of 12). The GECCO-vs-antiSMASH count ratio is evidently strongly genome- and version-dependent, since the developer claim (2×) and the independent test (0.57×) point opposite ways. Do not plan around either number.
- DeepBGC's genuine marginal yield is the ~5% no-other-method fraction, and the published characterisation of that fraction (mostly unclassifiable, half from one genus) makes it look like a low-precision tail rather than a vein of novel chemistry. For a hundreds-of-genomes bacterial project this is a poor return on an extra pipeline stage.
- No published overlap numbers exist for SanntiS vs antiSMASH at the *region* level (only aggregate F1), nor for antiSMASH 8 vs anything.

### Gaps
- No antiSMASH-vs-GECCO or antiSMASH-vs-SanntiS region-level overlap study at scale. Nothing at all for antiSMASH 8.
- No published "what fraction of the extra regions are real" figure for any tool — the only characterisation is DeepBGC's own descriptive account of its 227 novel calls.

---

## A5. Boundary differences: do tools call different boundaries for the same locus, and by how much?

### Takeaway
Yes, and the difference is roughly 2×. On the same genome, mean called length was 37.4 kbp (antiSMASH), 19.4 kbp (GECCO), 16.8 kbp (DeepBGC). antiSMASH's own documentation states there is no good method to predict gene cluster borders from sequence and that its rule offsets "generally tend to overpredict." This is a first-order problem for any domain-content-derived distance.

### Cited Findings
- Mean BGC length on *M. neoaurum*: antiSMASH 37.4 kbp, GECCO 19.4 kbp, DeepBGC 16.8 kbp; the authors attribute the difference partly to antiSMASH's "conservative boundary detection strategy", and note that pairwise overlaps between tools are **asymmetric** because of these length and boundary differences — [BGC-QUAST preprint, 2026-05-07](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- BGC-QUAST's tool-comparison mode uses overlap-based matching with a default threshold of **90% of a BGC's length** — i.e. a 2× length difference will frequently fail to match at all — [BGC-QUAST preprint](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- antiSMASH region construction: HMM profiles of conserved core enzymes fire a rule; the "core" is the set of rule-triggering gene products; the core is extended by a **neighbourhood** set by the rule's `EXTENT` parameter (e.g. 20 kb each side for a type I PKS rule); protoclusters are tested for overlap using `CUTOFF` and grouped into candidate clusters (chemical hybrid / interleaved / neighbouring / single) — [antiSMASH region docs](https://docs.antismash.secondarymetabolites.org/understanding_output/regions/)
- antiSMASH's own caveat, verbatim: "there is no good method available to accurately predict gene cluster borders"; the rule offsets are "empirically determined and generally tend to overpredict", so adjacent genes may be included — [antiSMASH region docs](https://docs.antismash.secondarymetabolites.org/understanding_output/regions/); the parent page repeats that there is "currently no reliable way to predict gene cluster borders from sequence data alone" — [antiSMASH output docs](https://docs.antismash.secondarymetabolites.org/understanding_output/)
- A 2025 methods paper exists specifically on determining BGC boundaries by comparative bioinformatics — [PubMed 40651826](https://pubmed.ncbi.nlm.nih.gov/40651826/)

### Inferences
- A GECCO region covering the same locus as an antiSMASH region will typically carry roughly half the flanking gene content, hence a materially different Pfam/biosynthetic-domain profile. Any BiG-SLiCE feature vector is a function of the domains inside the region, so the *same locus* called by two detectors will land at different points in BiG-SLiCE feature space and produce different distances to the same MIBiG GCF. Distances across detectors are not comparable, and mixing them in one GCF assignment table would be an error.
- Since antiSMASH over-extends by design and the ML tools under-extend, a hybrid "union of detectors" region set would be internally inconsistent in exactly the dimension (domain count) that drives the distance.

### Gaps
- No study reports the distribution of *coordinate offsets* (start/end deltas in bp) between tools on matched loci — only mean lengths and qualitative asymmetry. BGC-QUAST's supplementary figures may contain pairwise agreement figures; the main text does not.

---

## A6. BiG-SLiCE and non-antiSMASH clusters: the "always fragmented" issue

### Takeaway
Confirmed by GECCO's own documentation: BiG-SLiCE marks every GECCO-derived BGC as fragmented. Combined with BiG-SLiCE's `--complete-only` mode, which builds GCF models only from non-fragmented BGCs, this means GECCO-converted clusters can be *queried* against a model but can never *contribute* to one. I could not find the quantified downstream effect on distances.

### Cited Findings
- "Because of the way BiG-SLiCE loads BGCs coming from GECCO, they are always marked as being fragmented." — [GECCO integrations documentation](https://gecco.embl.de/integrations.html)
- The conversion itself is required because GECCO's GenBank output "only contain[s] standard features, but BiG-SLiCE requires additional metadata to load BGCs for analysis" — [GECCO integrations documentation](https://gecco.embl.de/integrations.html)
- BiG-SLiCE's `--complete-only` option relies on antiSMASH's contig-edge annotation: "when using gene cluster GBK files from antiSMASH v4.2 or higher, users can build GCF features only from non-fragmented BGCs" — [BiG-SLiCE repository](https://github.com/medema-group/bigslice)
- BiG-SLiCE does not detect BGCs; it consumes region GenBank files from antiSMASH and/or `gecco convert` — [nf-core/funcscan PR #519](https://github.com/nf-core/funcscan/pull/519)
- For other tools, the BiG-SLiCE README describes a converter script taking a genome GenBank plus a comma-separated descriptor file, for BGCs "from other tools such as ClusterFinder and DeepBGC" — [BiG-SLiCE repository](https://github.com/medema-group/bigslice)
- A historical peer review of the BiG-SLiCE paper reported the reviewer could not get it to accept standard GenBank files or files generated by other tools such as DeepBGC — [Publons review of BiG-SLiCE](https://publons.com/wos-op/review/9785059/)
- Reference fragmentation measurements that bound the problem: on a short-read MAG of *M. neoaurum*, **none** of the called BGCs were complete and none of the reference BGCs were fully recovered in a single contig; on the hybrid-assembly MAG only 6 of 23 called BGCs were complete — [BGC-QUAST preprint](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)

### Inferences (flagged as inference — not stated by the sources)
- Practical consequence 1: under `--complete-only`, GECCO-derived BGCs contribute zero to GCF centroids, so every GECCO cluster is scored against a model built entirely from antiSMASH geometry. That is a systematic, one-directional bias, not noise.
- Practical consequence 2 (compounding with A5): GECCO regions are ~half the length of antiSMASH regions, so they carry fewer biosynthetic domain hits, so their BiG-SLiCE feature vectors are sparser and their Euclidean distance to any antiSMASH-built centroid is inflated. A GECCO cluster will therefore *look more novel* than the identical locus called by antiSMASH. For a pipeline whose novelty signal is distance-from-MIBiG, this is a false-novelty generator.
- Practical consequence 3: this is not specific to GECCO. The same reasoning applies to any sideloaded or externally called region that changes region extent.
- The user's own situation already triggers the fragmentation flag independently: draft assemblies with routine contig breaks mean a large share of *antiSMASH* regions are also contig-edge/fragmented, so `--complete-only` may be discarding much of the real data before GECCO is even considered. Worth measuring in the current pipeline before adding detectors.

### Gaps
- No published measurement of how much a BiG-SLiCE distance changes for the same locus called by antiSMASH vs GECCO. This appears to be unmeasured in the literature; it is cheap to measure locally and would be the decisive experiment before adding any second detector.
- I could not verify from the sources whether BiG-SLiCE's fragmented flag affects *query* scoring as well as model building, or only the latter.

---

## A7. antiSMASH sideloading: what it does to regions, and the documented caveats

### Takeaway
Sideloading injects external predictions as JSON, as either **subregions** (display-only; explicitly stated not to affect the region's biosynthetic capability annotation) or **protoclusters** (whose `product` *is* added to the region's biosynthetic capabilities). The documentation does not state whether a sideloaded area extends region coordinates — a critical unanswered question, since region extent determines downstream domain content.

### Cited Findings
- Available since antiSMASH 6.0: users can load gene cluster predictions from other tools "such as ClusterFinder or DeepBGC" and display them alongside antiSMASH's own results, via a JSON specification — [antiSMASH sideloading docs](https://docs.antismash.secondarymetabolites.org/sideloading/)
- The JSON has a mandatory **tool** section (name, version, description, string-to-string configuration map) populating a results tab, and a **records** section — [antiSMASH sideloading docs](https://docs.antismash.secondarymetabolites.org/sideloading/)
- Each record's `name` must match the antiSMASH record ID exactly; **annotations that do not match any antiSMASH record are silently ignored** — [antiSMASH sideloading docs](https://docs.antismash.secondarymetabolites.org/sideloading/)
- **Subregions** are "used for highlighting areas of interest" and "do not affect the region's biosynthetic capability annotation" — [antiSMASH sideloading docs](https://docs.antismash.secondarymetabolites.org/sideloading/)
- **Protoclusters** label genes of a specific biosynthetic pathway, and the `product` value **is added to the region's biosynthetic capabilities** — [antiSMASH sideloading docs](https://docs.antismash.secondarymetabolites.org/sideloading/)
- Historical context linking the two mechanisms: the obsolete ClusterFinder `cf_putative` predictions "are now subregions, not clusters" — [antiSMASH glossary](https://docs.antismash.secondarymetabolites.org/glossary/)
- antiSMASH's region model (for interpreting the above): a region is the top-level unit formed from candidate clusters, which are themselves groupings of overlapping protoclusters (core + `EXTENT` neighbourhood), tested with `CUTOFF` — [antiSMASH region docs](https://docs.antismash.secondarymetabolites.org/understanding_output/regions/)

### Inferences (explicitly not confirmed by the docs)
- Because regions in antiSMASH are formed from candidate clusters *and* subregions as top-level constituents, a sideloaded subregion that overlaps or abuts an existing region should plausibly extend that region's span, and a sideloaded subregion in otherwise empty sequence should plausibly create a standalone region. If true, sideloading DeepBGC or GECCO calls would silently change the coordinates (and therefore the domain content, and therefore the BiG-SLiCE feature vector) of existing antiSMASH regions. **This must be verified empirically before sideloading is used in a pipeline whose output feeds a distance metric** — run antiSMASH with and without a sideload file on the same genome and diff region coordinates.
- Sideloading a protocluster is strictly more invasive than a subregion, since the product string enters the region's capability annotation and can change how the region is typed downstream.
- The silent-ignore behaviour on record-name mismatch is a real operational hazard for draft assemblies, where contig naming differs between the assembler output and whatever file the external tool consumed.

### Gaps
- The documentation page does not name the CLI flags (`--sideload-file` / `--sideload-annotation-file`); it points to a JSON schema in the antiSMASH GitHub repository and to a separate command-line page I did not retrieve.
- No documented statement anywhere I found on whether sideloaded areas extend or merge regions. This is the single most important undocumented behaviour for this project.

---

## A8. Independent benchmarks, and where the truth sets are circular

### Takeaway
There is no fair, independent, multi-genome head-to-head benchmark of BGC detectors as of November 2026. The three substantive benchmarks each come from a tool's own authors and each ranks its own tool first. The closest to independent is the BGC-QUAST preprint (May 2026), which is a benchmarking *framework* evaluated on a single genome, and whose own reference set is antiSMASH output.

### Cited Findings
- **Developer benchmark 1 (GECCO, 2021):** GECCO >3× faster than antiSMASH and DeepBGC; ~2× more BGCs than antiSMASH over 12,221 genomes — [GECCO preprint](https://www.biorxiv.org/content/10.1101/2021.05.03.442509v1.full)
- **Developer benchmark 2 (SanntiS, 2023):** on the "9 genomes" dataset, AUCPR significantly higher for SanntiS, then antiSMASH, GECCO, DeepBGC. F1: SanntiS 0.615, antiSMASH 0.608, GECCO 0.435, DeepBGC 0.233. The authors also report that SanntiS, antiSMASH and GECCO "performed similarly when using cluster-based metrics, with SanntiS displaying marginally better performance" — [SanntiS preprint v3](https://www.biorxiv.org/content/10.1101/2023.05.23.540769v3.full)
- **Developer benchmark 3 (DeepBGC, 2019):** domain-level AUC 0.946 (DeepBGC) vs 0.837 (original ClusterFinder) vs 0.912 (retrained ClusterFinder) on nine annotated genomes containing 291 BGCs; average precision 0.75 / 0.28 / 0.63. Positional AUC on 65 validated BGCs: 0.923 vs 0.847. 10-fold CV on MIBiG: 0.984 vs 0.936. Leave-class-out: 0.946 vs 0.865. **BGC-level precision 44% at 80% TPR** (ClusterFinder 9%) and 34% at 10% domain FPR (ClusterFinder 26%) — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- **Closest to independent (BGC-QUAST):** Kushnareva A, Tupikina D, Almessady H, McHardy AC, Gurevich A. bioRxiv, posted 2026-05-07, doi 10.64898/2026.05.04.722653. Three modes: compare-samples (counts, mean/total lengths, genes per BGC by product type and completeness), compare-to-reference (full / partial / missed recovery using QUAST coordinate mappings), compare-tools (overlap matching, default 90% threshold, Venn diagrams, combined GenBank). Tool comparison run on *M. neoaurum* only; reference set is ten genomes from Actinomycetota, Cyanobacteriota and Myxococcota from the CAMI II plant-associated dataset, mean BGC lengths 23.5–42.3 kbp — [BGC-QUAST preprint](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- **BGC-QUAST on circularity:** MIBiG "has limited experimentally validated BGCs and is widely used for training and testing", which makes it "less suitable for benchmarking"; and BGC-QUAST itself "does not assess the biological correctness of predictions, which requires experimental validation" — [BGC-QUAST preprint](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- **Circular truth set, concrete instance:** DeepBGC's positive training set is 617 BGCs from the ClusterFinder training set, and its negatives are 10,128 *synthetic* shuffled-gene clusters — i.e. the negative class is not real non-BGC genomic sequence — [NAR 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103/)
- **Circular truth set, second instance:** Kawano et al. 2026 train on 239,021 antiSMASH-predicted BGCs and evaluate classification against antiSMASH class labels — [PMC12956122](https://pmc.ncbi.nlm.nih.gov/articles/PMC12956122/)
- A 2025-era review states antiSMASH has "high potential for over-prediction; requires manual curation for cryptic clusters" — [*Biology* 2025, doi 10.3390/biology15080632](https://doi.org/10.3390/biology15080632)

### Inferences
- The benchmark landscape is structurally broken in two ways. (1) **Positive-set circularity:** all four tools are trained and/or evaluated against MIBiG or ClusterFinder/antiSMASH-derived sets, so "accuracy" measures agreement with the incumbent, and a tool that found genuinely novel biosynthesis would be scored as a false positive. (2) **Negative-set artificiality:** DeepBGC's negatives are shuffled synthetic clusters, which are far easier to reject than real primary-metabolism operons, so reported FPRs are optimistic lower bounds.
- Taken together, the honest statement for a planning document is: *no one knows the real precision of any BGC detector on novel chemistry, because there is no non-circular truth set.* The MIBiG-based F1 numbers (0.615 / 0.608 / 0.435 / 0.233) measure resemblance to antiSMASH-and-MIBiG-shaped clusters.
- BGC-QUAST is nonetheless the right instrument for this project's deferred evaluation: its compare-to-reference mode directly measures the draft-assembly recovery problem, and its compare-tools mode produces exactly the overlap/uniqueness table needed to decide whether a second detector earns its place.

### Gaps
- No benchmark at all includes antiSMASH 8; the SanntiS and GECCO benchmarks predate antiSMASH 7.
- No benchmark uses an experimentally validated, non-MIBiG truth set. I found no such set in existence.

---

## B1. Published genome-to-compound efforts, and the computational steps they actually used

### Takeaway
The dominant successful sequence-only pattern in 2025–2026 is **target-directed genome mining (TDGM)**: screen tens of thousands of genomes for a duplicated/mutated copy of an essential protein co-located with a BGC, then express and isolate. A canonical current pipeline is explicitly antiSMASH 8 → MIBiG 4.0 dereplication → ARTS/ARTS-DB resistance search → scoring → heterologous expression → HPLC-MS/MS and NMR → target assay. The second successful pattern is RiPP precursor mining (RODEO) with automated refactoring and heterologous expression.

### Cited Findings

**The canonical pipeline as written up in a 2025 review** — long-read genome sequencing; BGC annotation with **antiSMASH v8.0**; dereplication against **MIBiG v4.0**; resistance-gene searches with **ARTS / ARTS-DB** (bacteria), FunARTS (fungi), RGDB and BLAST; scoring by co-localisation, conservation and similarity to known resistance genes; target inference by domain analysis and phylogeny; prioritisation; then heterologous expression, isolation, HPLC-MS/MS and NMR, and target assays — ["Self-Resistance as a Functional Beacon: Target-Directed Microbial Genome Mining from Classical Discovery to Automated Pipelines", *Microorganisms* 2025, 14(8):1762](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)

**Worked examples ending in an isolated, characterised compound:**
1. **Streptoclipamide A** (Wang et al., *Angewandte Chemie Int. Ed.*, 2025, doi 10.1002/anie.202514683). Probe: ClpP protease homologues screened across **>34,000 actinomycete genomes → 530 candidate BGCs → 26 taken to experimental validation (~5%)**. Prioritisation criterion: a *mutated* ClpP encoded as a self-resistance element inside an NRPS cluster. Result: first reported natural-product ClpP inhibitor, IC50 480 nM, target assignment confirmed by a self-resistance-conferring T72P mutation — [Angew. Chem. 2025](https://onlinelibrary.wiley.com/doi/10.1002/anie.202514683); pipeline summary in [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)
2. **Vibriomycins A/B/B′** (Kishore et al., *JACS*, 2025). Probe: aminoacyl-tRNA synthetase homologue in *Vibrio ruber* DSM 16370 co-localised with a PKS-NRPS hybrid cluster. Validated by mutagenesis and isotope labelling; compounds are allosteric threonyl-tRNA synthetase inhibitors. Notably **not** an actinomycete — [*JACS* 2025, via PMC13698594](https://pmc.ncbi.nlm.nih.gov/articles/PMC13698594)
3. **Gammanonin** — chemotype- and target-driven mining for a bacterial peptide deformylase inhibitor; the *gam* BGC encodes an NRPS-PKS assembly line with a self-protection peptide deformylase GamD — [PubMed 40493376](https://pubmed.ncbi.nlm.nih.gov/40493376/)
4. **Pyxidicyclines A/B** (Panter et al.). Probe: pentapeptide repeat proteins, the resistance elements associated with gyrase-inhibitor clusters; activation by promoter engineering of the PKS cluster in *Pyxidicoccus fallax*; selective topoisomerase inhibitors — summarised in [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)
5. **FAST-RiPPs** (*Nature Communications* 2022, "A scalable platform to discover antimicrobials of ribosomal origin"): RODEO-based cluster selection → automated refactoring → heterologous expression in *E. coli* → **30 compounds across six RiPP classes**, a subset of the lanthipeptides with antibiotic activity — [Nat Commun 2022](https://www.nature.com/articles/s41467-022-33890-w)
6. **RODEO lineage** (Mitchell lab, tool published 2017): RODEO combines HMM analysis, heuristic scoring and machine learning to find RiPP BGCs and predict precursor peptides; it identified ~1,300 lasso peptides, and ~100 putative clusters had no discernible precursor. Five actinobacterial clusters were taken to native or heterologous production, yielding e.g. "moomysin", including a modification previously unseen in any RiPP and a novel lasso topology; later outputs include citrulassin and the ranthipeptide class — [RODEO paper, PubMed 28244986](https://pubmed.ncbi.nlm.nih.gov/28244986/); [lasso peptide genome mining review, *J Ind Microbiol Biotechnol* 2019](https://academic.oup.com/jimb/article/46/9-10/1371/6017432)
7. **Dipyrimicins A/B** (bioRxiv preprint, 2025-03-21): machine-learning predictions over orphan BGCs in *Amycolatopsis azurea* DSM 43854 guided isolation; the *dip* BGC was subsequently identified — [bioRxiv 2025.03.21.644653](https://www.biorxiv.org/content/10.1101/2025.03.21.644653.full.pdf)
8. **Bilothiazoles** — BGCs organised into gene cluster families with **BiG-SCAPE**, one family selected for follow-up, from an uncultured *Bilophila* sp. — summarised in [*Mar Drugs* 2022 prioritisation review, PMC9231227](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9231227/)
9. **Fungal TDGM comparators** (for pattern, not for bacteria): HB-35018 from *Aspergillus terreus* with acetolactate synthase as target, validated by cryo-EM and a murine aspergillosis model (Perlatti et al., *ACS Cent. Sci.*, 2026); restricticin/lanomycin via CYP51 self-resistance markers (Liu et al., *JACS*, 2021); fellutamide B via promoter exchanges in *A. nidulans* (Yeh et al., *ACS Chem. Biol.*, 2016) — all summarised in [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)

**Counter-examples where computation did not drive discovery:**
- **Burkethyl A and B** (ACS, December 2024): found by **high-throughput elicitor screening on agar media**; the cognate BGC was identified bioinformatically only *afterwards* — [ACS Biochemistry 2025, 64(1):20](https://pubs.acs.org/bichaw/article-abstract/64/1/20/3676824/Discovery-of-Cryptic-Natural-Products-Using-High)
- **Acrophialocinol**: bioactivity-guided isolation, with the resistance mechanism found afterwards; **mandimycin**: phylogeny-guided, explicitly not using self-resistance co-localisation — both listed as contrasts in [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)
- **Thioholgamides A and B**: the Qian group focused isolation on clusters from two bacilli, but it was a *fourth* strain, *Streptomyces malaysiense* MUSC 13657, whose fermentation yielded the two novel compounds — [*Nat Prod Rep* 2021 genome mining review, PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- **Corbomycin**: the search hook was an enzyme for a β-lactone warhead; one cluster gave the already-known complestatin, the other gave the new corbomycin — [*Nat Prod Rep* 2021 review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)

### Inferences
- Every bacterial success above used a **mechanistic hook** (a resistance gene, a precursor peptide motif, an enzyme signature), not a global novelty score. None of the documented worked examples was won by "this cluster is far from MIBiG."
- The user's existing stack (antiSMASH 8 + MIBiG 4.0 + BiG-SLiCE) is precisely the front half of the canonical 2025 pipeline. The missing piece in published successful pipelines is not a second detector — it is **ARTS/ARTS-DB resistance-gene annotation** layered onto the regions already being called.
- The thioholgamide and corbomycin stories are both "the prioritised cluster was not the one that paid off" in miniature, and they come from a pro-genome-mining review, which makes them more credible as admissions.

### Gaps
- Journal and year for gammanonin and pyxidicyclines were not confirmed from a primary source; the review summarising them had a citation error (two entries sharing DOI 10.1002/anie.202514683), noted by the extraction.
- I did not find a 2021–2026 example where BiG-SLiCE distance *alone* selected a cluster that then yielded an isolated novel compound. If one exists, I did not locate it.

---

## B2. Where sequence-only prioritisation was used, what actually picked the winner?

### Takeaway
In the documented wins the deciding criterion was a **self-resistance marker co-located with the BGC** (most 2025 bacterial examples) or an **unusual precursor/domain signature** (RiPP mining). Taxonomy and raw cluster count are explicitly warned against. Distance-from-known is used to *dereplicate*, i.e. to remove candidates, rather than to pick the winner.

### Cited Findings
- The review literature groups large-scale prioritisation into exactly three logics: "detecting presence of resistance genes, use of phylogenomics analysis as a guide, and targeting for specific chemical structures" — [*Mar Drugs* 2022, PMC9231227](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9231227/)
- ARTS flags a candidate using three criteria: **duplication** of a housekeeping/essential gene, **localisation within a BGC**, and **evidence of horizontal gene transfer**; duplicated targets often show unusual phylogenetic signal consistent with selection — [ARTS 2.0, *Nucleic Acids Research* 2020, 48(W1):W546](https://academic.oup.com/nar/article/48/W1/W546/5840579)
- ARTS-DB provides precomputed results across tens of thousands of genomes; ARTS-DB 2.0 (2026) extends to bacteria and fungi in one framework — [ARTS-DB, *NAR* 2022, 50(D1):D736](https://academic.oup.com/nar/article/50/D1/D736/6413592); [ARTS-DB 2.0, *Database* 2026](https://academic.oup.com/database/article/doi/10.1093/database/baag060/8835633)
- Worked application: 86 *Salinispora* strains were mined for target-modifying resistance genes, and an orphan PKS-NRPS cluster carrying a putative fatty-acid-synthase resistance gene was prioritised — [TDGM review, ResearchGate record](https://www.researchgate.net/publication/332432175_Targeted_antibiotic_discovery_through_biosynthesis-associated_resistance_determinants_target_directed_genome_mining)
- Dereplication role of distance: in a 2024 *Aspergillus fumigatus* study, every BiG-SCAPE family was **manually inspected** to confirm it did not resemble a known BGC, and the authors noted that many clusters still lack a linked product — [J. Fungi 2024 correction, PMC11433201](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11433201/)
- Streptoclipamide's funnel quantifies how aggressive a mechanistic hook is: >34,000 genomes → 530 candidate BGCs → 26 validated — [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)

### Inferences
- The funnel ratio matters for planning: a resistance-marker hook cut >34,000 genomes to 26 experiments, a ~1,300× reduction. No published novelty-distance criterion achieves anything like that selectivity, because distance has no threshold with a known precision.
- For a hundreds-of-genomes collection, a resistance-marker screen will likely return a handful of candidates — a tractable number for a lab with no MS. A pure distance ranking would return hundreds of "novel" GCFs with no way to choose among them.

### Gaps
- No source quantifies the hit rate of ARTS-prioritised candidates (how many of the 26 streptoclipamide candidates actually produced a compound is not stated in the source I read).

---

## B3. What practitioners say about prioritisation in practice, including admissions against interest

### Takeaway
The reviews are candid that prediction tools are biased toward known chemistry, that gene-to-molecule linkage is the real bottleneck, and that antiSMASH over-predicts. The TDGM review states outright that no quantitative benchmark of resistance-guided mining against untargeted mining exists, and calls the approach "a complementary enrichment tool", not a solution.

### Cited Findings
- "Most predictive tools rely on homologies to already characterized pathways" — so output is biased toward familiar biosynthetic logic and can miss genuinely novel pathways. And: "Once a BGC of interest has been detected, the next challenge is the link to the corresponding natural product", compounded by regulation making the right expression conditions hard to find — [*Nature Communications* 2021, "Mining and unearthing hidden biosynthetic potential"](https://www.nature.com/articles/s41467-021-24133-5)
- Named obstacles across the contemporary pipeline: "limited ecological sampling, silent and cryptic clusters, access to uncultured bacteria, inefficient metabolome mining, weak genome–metabolome integration, and incomplete target identification" — [*Nat Prod Rep* 2021, PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- On antiSMASH specifically: "High potential for over-prediction; requires manual curation for cryptic clusters" — [*Biology* 2025, doi 10.3390/biology15080632](https://doi.org/10.3390/biology15080632)
- Admission against interest from the TDGM review: "systematic quantitative benchmarking against untargeted genome mining strategies remains unavailable", and the approach is "a complementary enrichment tool best used alongside comparative genomics, metabolomics, and automation" — [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)
- The same review's list of TDGM failure modes: false positives (not every duplicated or BGC-adjacent gene is a true self-resistance determinant); false negatives (regulatory, physiological or dispersed resistance is computationally invisible, and "many important BGCs lack obvious resistance markers"); pseudogenes misannotated as functional resistance genes; transporters giving limited mechanistic insight; silent clusters and low heterologous expression blocking confirmation; database coverage poor for marine fungi, extremophiles and unculturable microbes — [*Microorganisms* 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC13515044/)
- On the necessity of metabolomics: "Genome mining provides biosynthetic hypotheses, but metabolomic validation is essential to confirm the chemical output of predicted BGCs"; the same review notes that AI prioritisation "does not eliminate the need for experimental validation" and that many models are trained on drug-like sets such as ChEMBL that do not capture natural-product chemistry — [Lavecchia, *Medicinal Research Reviews* 2025](https://onlinelibrary.wiley.com/doi/10.1002/med.70098)
- Benchmark tooling's own disclaimer: BGC-QUAST "does not assess the biological correctness of predictions, which requires experimental validation" — [BGC-QUAST preprint 2026](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)

### Inferences
- The consistent line across independent reviews is that detection is the *solved-enough* part and prioritisation/linkage is not. This argues directly for the user's sequencing of work: validate the existing antiSMASH→BiG-SLiCE pipeline and add a prioritisation hook, rather than adding detectors.

### Gaps
- I did not find a first-person statement from Medema, Moore, Clardy, Fischbach, Piel, Magarvey or Ziemert explicitly conceding that computational prioritisation was *not* what led to a specific discovery of theirs. The admissions I found are in review prose and in the Rigali group's case study (B4), not in named-lab confessionals. Targeted searching of those labs' perspective pieces did not surface one; this should be reported as a gap rather than filled by inference.

---

## B4. Documented failures and negative results on computational prioritisation

### Takeaway
The strongest documented negative result is Martinet et al. 2020: 18 *Streptomyces lunaelactis* strains with 98–100% ANI — which any dereplication step would collapse to one — differ substantially in BGC content and radically in metabolite output, and the type strain was never the best producer of anything. Separately, heterologous expression of prioritised clusters succeeds only 11–32% of the time.

### Cited Findings
- Martinet L, Naômé A, Baiwir D, De Pauw E, Mazzucchelli G, Rigali S. "On the Risks of Phylogeny-Based Strain Prioritization for Drug Discovery: *Streptomyces lunaelactis* as a Case Study." *Biomolecules* 2020;10(7):1027 — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)
- All 18 strains (one cave) were a single species by MLSA and ANI (98–100%). Genome mining found **42 BGCs across the strains vs 37 in the type strain MM109T**; five BGCs were absent from MM109T; two were unique to a single strain; **only 18 BGCs were conserved across all strains** — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)
- Within the conserved *bag/fev* cluster present in all strains there were **67 mutations** relative to MM109T (66 non-silent, one deletion); MM51 differed by 53, MM103 by two — i.e. presence/absence at the cluster level understates divergence — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)
- Metabolite output did not follow genotype: **MM109T was never the top producer of any known bagremycin**; of ten new bagremycin-like compounds, only three were detected in MM109T; MM37 produced ~3.5× more ferroverdin A than MM109T; MM91 lost ferroverdin production through a deletion in the regulator *fevR*; in profiling of 11 strains, 11 compound clusters were each produced by only one strain; **MM22 and MM78 had near-identical genome similarity but did not cluster together chemically** — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)
- Authors' verbatim warnings: "strain prioritization can certainly prevent the utilization of the best naturally engineered producers"; "identical strains does not automatically imply identical specialized metabolism" — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)
- **Downstream failure rate:** a 2023 review of bacterial natural product discovery by heterologous expression reports a success rate of **11–32%** across large-scale studies that collectively discovered at least 63 new bacterial natural product families; individual studies report 16%, 24% and 32% — [*Nat Prod Rep*-type review, PMC10727000](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10727000/); preprint version [ChemRxiv 2023](https://chemrxiv.org/doi/pdf/10.26434/chemrxiv-2023-hrpvd)
- "Most natural product biosynthetic gene clusters identified in microbial genomic and metagenomic sequencing efforts are silent under laboratory growth conditions" — [PMC10727000](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10727000/)
- The abstract of the lunaelactis paper reports 54% of BGCs as strain-specific, which is not reconcilable with "18 of 42 conserved" as extracted; **flag this inconsistency rather than quoting either figure alone** — [PMC7408125](https://pmc.ncbi.nlm.nih.gov/articles/PMC7408125/)

### Inferences
- Combining the two numbers gives a sobering expected value: if ~1 in 3 to 1 in 9 prioritised clusters yields a compound at all, a sequence-only shortlist needs to be ~10–20 clusters deep to expect one hit, and the shortlist criterion needs to be mechanistically motivated rather than distance-based to keep that list short.
- The lunaelactis result is a direct warning for a coral-symbiont collection: closely related isolates from one source are exactly the case where ANI/taxonomy dereplication looks most justified and is most dangerous.
- True negative results — "we prioritised cluster X computationally, expressed it, and got nothing" — remain essentially unpublished. The 11–32% figure is the closest proxy available and is itself derived from the studies that *did* report successes.

### Gaps
- No paper found that reports a named high-priority computational prediction and its experimental failure. Publication bias here appears total.

---

## B5. For a group with genomes only and no metabolomics, what is the realistic use of sequence-only analysis?

### Takeaway
Practitioners treat sequence-only analysis as producing *hypotheses and a shortlist*, not discoveries: inventory and dereplication at scale (antiSMASH + BiG-SLiCE/BiG-SCAPE), then one mechanistic hook (resistance genes or precursor signatures) to produce a handful of testable candidates. Every review consulted says the chemical output must eventually be confirmed experimentally; none claims sequence alone closes the loop.

### Cited Findings
- Inventory-and-compare is the stated role of this exact stack: antiSMASH plus BiG-SCAPE/BiG-SLiCE "let inventories be compared across thousands of isolate genomes and metagenome-assembled genomes, pointing to the strains and gene cluster families most likely to encode new chemistry" — [*Marine Drugs* special issue framing](https://www.mdpi.com/journal/marinedrugs/special_issues/6KC4ITLX77)
- BiG-SCAPE's documented function is to sort antiSMASH-predicted BGCs into gene cluster families by sequence similarity, with CORASON adding phylogenetic context — [*Mar Drugs* 2022 review, PMC9231227](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9231227/)
- The three sequence-only prioritisation logics available without metabolomics are resistance-gene presence, phylogenomics, and targeting a specific chemical structure class — [*Mar Drugs* 2022, PMC9231227](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9231227/)
- Recent metagenomic work explicitly prioritises **structurally complete** BGCs first, then applies bioactivity-oriented prioritisation, with synthesis and testing as follow-up, framed as "a practical route to connect metagenomic mining with downstream chemical synthesis and experimental validation" — [*Microbiology Spectrum* 2026, "GCF-anchored and target-oriented mining of metagenomic BGC space"](https://journals.asm.org/doi/full/10.1128/spectrum.01098-26)
- The opposing emphasis, stated plainly: "Genome mining provides biosynthetic hypotheses, but metabolomic validation is essential to confirm the chemical output of predicted BGCs"; NPLinker-style genome-to-metabolome linking is offered as the ranking mechanism once MS exists — [Lavecchia, *Med Res Rev* 2025](https://onlinelibrary.wiley.com/doi/10.1002/med.70098)
- Fragmentation is the binding constraint on sequence-only work with draft assemblies: on a short-read MAG, **no** called BGC was complete and **no** reference BGC was recovered fully within a single contig (71.4% of reference BGCs recovered at all); the hybrid assembly recovered 95.2% but still had only 6 of 23 called BGCs complete, and mean called length collapsed from 37.4 kbp (reference) to 22.9 kbp (hybrid MAG) to 5.7 kbp (short-read MAG). Higher BGC counts in MAGs reflect "the extensive fragmentation of long clusters", not extra detections — [BGC-QUAST preprint 2026](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- BGC-QUAST's fragmentation flag is configurable: a BGC is labelled fragmented if either boundary lies within `--edge-distance` (default 100 bp) of a contig edge — [BGC-QUAST preprint](https://www.biorxiv.org/content/10.64898/2026.05.04.722653v1.full)
- A free, maintained teaching pipeline for exactly this stack (antiSMASH → BiG-SCAPE/BiG-SLiCE → BiG-FAM) exists as a Carpentries-incubator lesson — [Genome Mining in Prokaryotes](https://carpentries-incubator.github.io/genome-mining/aio/index.html)

### Inferences
- The numbers above say the fragmentation problem is larger than the detector-choice problem for this project. Short-read draft assemblies inflate region counts, halve-to-sixth region lengths, and therefore corrupt both the "how many BGCs" statistic and every domain-content-derived distance. Quantifying the fragmented fraction of the current antiSMASH regions, and deciding explicitly how fragmented regions are treated in BiG-SLiCE, is higher-value than any second detector.
- A defensible sequence-only deliverable for this group: (1) a per-genome BGC inventory with an explicit completeness/fragmentation flag; (2) GCF assignment against MIBiG 4.0 with distances reported only for complete regions; (3) an ARTS/ARTS-DB resistance-marker overlay to turn "novel" into "novel and mechanistically interesting"; (4) a shortlist of ≤20 clusters with stated expected yield of roughly 2–6 compounds if all were expressed, per the 11–32% figure. Claims beyond that are not supported by the literature.
- Coral symbionts sit in exactly the database-coverage gap the TDGM review names (marine, often unculturable), so MIBiG-distance will be systematically large for them for reasons of database bias rather than genuine novelty. Distance-from-MIBiG should not be reported as a novelty measure for marine symbionts without that caveat.

### Gaps
- No survey or quantitative study of how often groups actually run sequence-only discovery to a compound without any MS. The examples in B1 all used MS/NMR at the isolation stage; the question "what can be concluded with genomes alone" is answered only normatively in reviews, never measured.
