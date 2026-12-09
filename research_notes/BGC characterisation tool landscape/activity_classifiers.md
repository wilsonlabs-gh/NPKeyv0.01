# BGC Activity / Product-Class Classifiers (ML tools predicting function from sequence)

Scope note: bacterial focus; DeepBGC's BiLSTM *detector* is explicitly out of scope (covered by another researcher) — only the downstream Random Forest classifiers are treated here. Research conducted 2026-11-26.

**Tools covered, with publication dates (flagging anything pre-2022 as potentially superseded):**

| Tool | Task | Venue | Date | Status |
|---|---|---|---|---|
| DeepBGC classifier (RF) | product class + activity | Nucleic Acids Res 47(18):e110 | Aug 2019 | **Pre-2022 — superseded in accuracy by every later tool, but still the de-facto default** |
| NPF (Walker & Clardy) | activity | J Chem Inf Model 61(6):2560–2571 | May 2021 | **Pre-2022 — but repo actively maintained (antiSMASH 8 support added)** |
| NPF fungal adaptation (Riedling et al.) | activity, fungal | Microbiol Spectrum | Jan 2024 | Out of main scope (fungal) |
| NPBdetect | activity (8 classes) | J Chem Inf Model 65(13):7193–7208 | Jun 2025 (preprint Jun 2024) | Current |
| BiGCARP | product class (+ detection) | PLoS Comput Biol 19(5):e1011162 | May 2023 | Current-ish; research code |
| BGC-MAC / BGC-MAP | product class / product matching | J Chem Inf Model 66(1):138–151 | Dec 2025 | Current |
| BGCat | fine-grained product class (NPClassifier) | Bioinformatics (btag559) | 2026 (preprint 2025-12-12) | Newest |
| BGC-Bench | independent benchmark | NeurIPS 2026 Datasets & Benchmarks | Nov 2026 | Independent evaluation |

---

## Q1: What are the exact input requirements of each tool?

### Takeaway
All of the activity/class predictors that matter take **antiSMASH GenBank output** as their entry point — none takes raw nucleotide directly — but they disagree sharply on antiSMASH version, and two of them (NPF, BGCat) need a second, non-antiSMASH input (RGI resistance-gene calls; a hand-built JSON of gene nucleotide strings).

### Cited Findings
- **DeepBGC classifier**: runs inside the DeepBGC pipeline on Pfam-annotated sequence; the classifier is a separate model file that can be swapped — "since version 0.1.10, you can pass your own classifier model file. The pipeline accepts a classifier path alongside the detector path" — [PyPI deepbgc](https://pypi.org/project/deepbgc/)
- **NPF (Walker & Clardy)**: requires **two** inputs that must share a base name (`cluster1.gbk` + `cluster1.txt`): an antiSMASH GenBank file and an **RGI (CARD resistance gene identifier) text file** (not the JSON). CLI flag `--antismash_version` accepts **4, 5, 6, 7 or 8** (default 5); `--rgi_version` accepts None, 3, 5 or 6 (default None). Publication used antiSMASH 4.0 and RGI 3.2.1 / CARD DB 1.1.9. The bundled Jupyter notebook supports **antiSMASH 4 output only** — [Natural-product-function README](https://github.com/allie-walker/Natural-product-function)
- NPF's documented antiSMASH invocation is the old-style one: `antismash --verbose --outputfolder OUTPUT_FOLDER --statusfile status.txt --full-hmmer --borderpredict INPUT_FILE` — [Natural-product-function README](https://github.com/allie-walker/Natural-product-function)
- **NPBdetect**: "The tool requires output files from antiSMASH (version 7)" — `.gbk`. Documented antiSMASH call includes `--fullhmmer --asf --pfam2go --smcog-trees --cb-general --cb-knownclusters --cb-subclusters --minlength 500 --genefinding-tool prodigal` — [NPBDetect README](https://github.com/cbl-nabi/NPBDetect)
- **BGC-MAC**: input is "a sequence of antiSMASH-annotated protein domains, each embedded with ESM-2 (650M parameters, 1,280-dim vector). AntiSMASH-format GenBank files are accepted" — [Lu et al., J Chem Inf Model 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964). BGC-MAP additionally takes a SMILES string (char-level tokenized, vocab 138).
- **BGCat**: input is **not** a GenBank file. It is "a JSON dictionary mapping BGC IDs to lists of genes, each gene a nucleotide string." For antiSMASH output the user must pre-filter to genes labelled `biosynthetic` and `biosynthetic-additional`, **excluding** `regulatory`, `transport` and `other` — [BGCat README](https://github.com/HassounLab/BGCat)
- **BiGCARP**: input is a sequence of Pfam domain tokens (vocabulary ~19,500 Pfam v31/32 domains), each embedded as a 1280-dim vector; a product-class token is prepended — [Rios-Martinez et al., PLoS Comput Biol 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)

### Inferences
- For a pipeline already running **antiSMASH 8**, NPF is the only tool with a declared antiSMASH 8 code path; NPBdetect declares antiSMASH 7 and BGC-MAC/DeepBGC declare older versions, so GenBank-schema drift is a real integration risk for those three and must be tested, not assumed.
- BGCat's input contract is the loosest coupling to antiSMASH (just gene nucleotide strings in JSON) and therefore the *easiest* to wire into an existing pipeline, because it sidesteps GenBank parsing entirely — but it pushes the "which genes count" decision onto the caller, which is a silent source of result variance.
- NPF's RGI dependency means adding a whole second annotation tool and the CARD database to the pipeline. This is also the single most interesting thing about NPF from the redundancy standpoint (see Q5).

### Gaps
- I could not confirm whether DeepBGC's current release accepts antiSMASH 8 GenBank or requires its own Pfam annotation step, and could not verify which Pfam release its shipped models were built against.

---

## Q2: What exactly does each tool emit? Is it a stable machine-readable file?

### Takeaway
Only NPBdetect (CSV) and BGCat (JSON) have a documented, program-readable output contract, and even those do not document their column names in public docs. DeepBGC emits per-class scores inside its standard TSV/JSON bundle; NPF's README does not document its output format at all; BGC-MAC/BiGCARP are research code with no specified file format.

### Cited Findings
- **DeepBGC classifier**: the paper describes output only as "real-valued prediction scores per class, converted to thresholded comparisons against binary label vectors. It gives no output field names or schema" — [Hannigan et al. 2019, NAR](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)
- **NPF**: "The README does not name the output files or describe their format or columns. It only says that `--output` sets the directory for predictions and `--write_features` sets the directory for saved features" — [Natural-product-function README](https://github.com/allie-walker/Natural-product-function). The paper describes output as "per-activity probabilities for a BGC… examples such as 60% for antibacterial activity, but does not describe the output file format" — [Walker & Clardy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8243324)
- **NPBdetect**: output is "a csv file containing the probability and prediction values for all bioactivity classes"; threshold is fixed — "probability ≥ 0.5 gives prediction = 1; probability < 0.5 gives prediction = 0." The README does **not** give the output file name or column names — [NPBDetect README](https://github.com/cbl-nabi/NPBDetect)
- **BGCat**: two-step CLI producing two JSON files: `./embed.py data/example-bgcs.json data/features.json` then `./classify.py data/features.json data/predictions.json`. `predictions.json` has keys `labels` (ordered list of **294** NPClassifier classes) and `bgcs` (BGC ID → rank-ordered list of the **top 20** predicted class *indices into `labels`*, most likely first) — [BGCat README](https://github.com/HassounLab/BGCat)
- **BGC-MAC**: "six independent scores from 0 to 1, one per class (positive call at >0.5)"; BGC-MAP emits a 0–1 probability — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)
- **BiGCARP**: outputs "per-window start entropy, per-domain entropy, and negative log-likelihood… Product class is obtained from the masked class-token prediction. The page does not describe a specific file format" — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)

### Inferences
- **BGCat's output is rank-only, not calibrated.** It returns the top-20 class *indices*, not probabilities. That makes it useful for prioritisation but unusable for any downstream step that wants a score to threshold or to combine with BiG-SLiCE distance.
- **NPBdetect is the most drop-in** of the activity predictors: one `.gbk` in, one CSV out, hard-coded 0.5 threshold, Docker image published (`mantrilabnabi/npbdetect`). It is the only one that can be shelled out to as a black box without reading its source.
- Every tool here buries the threshold at 0.5. Given the class imbalance discussed in Q6, 0.5 is almost certainly the wrong operating point for the rare classes, and a pipeline should capture the raw probability and re-threshold itself. NPBdetect's CSV reportedly carries both probability and binary call, so this is feasible there; BGCat's does not.

### Gaps
- Exact column headers for NPBdetect's CSV are not documented anywhere I could reach; they would have to be read off a test run or out of `NPBDetect.py`.
- I could not establish the meaning of NPBdetect's `--pred HC` vs `ORG` switch beyond that `ORG` gives the 8 bioactivity classes; the README itself is internally inconsistent here (it tells the user to "change output_type = from HC to ORG" without saying where that setting lives) — [NPBDetect README](https://github.com/cbl-nabi/NPBDetect).

---

## Q3: Model serialization, dependency pinning, GPU

### Takeaway
DeepBGC and NPF are the version-brittleness/pickle risks (scikit-learn-era models from 2019 and 2021 respectively); NPBdetect is PyTorch and explicitly CPU-trained; BGCat and BGC-MAC are protein-language-model pipelines that in practice want a GPU for the embedding step.

### Cited Findings
- **DeepBGC**: classifier is scikit-learn RandomForest, `n_estimators: 100`, `random_state: 0`, configured by a JSON template; models trained with **scikit-learn 0.19.1** — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103); [PyPI deepbgc](https://pypi.org/project/deepbgc/)
- **NPF**: publication environment is **Python 3.8.3, Biopython 1.77, NumPy 1.18.5, scikit-learn 0.23.1, Matplotlib 3.2.2**. Version 2 of the tool "uses saved previously trained models to speed up predictions" but "does not state the file format (pickle, joblib, or other)." Running with SSN features requires BLASTp against training-set SSN proteins and "makes predictions much slower"; `--no_SSN` is deprecated in v2 and the README states omitting SSN features "does not significantly reduce accuracy" — [Natural-product-function README](https://github.com/allie-walker/Natural-product-function)
- **NPBdetect**: PyTorch feedforward network, "implemented in PyTorch on CPU." Install is `conda create -n npbdetect python=3.10` then unpinned `pip install pandas scikit-learn biopython torch torchaudio torchvision torchtext torchdata`. Repo top level: `bin/ datasets/ model/ outs/ profiles/ test/ LICENSE NPBDetect.py README.md`; no `requirements.txt` listed. MIT licence — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full); [NPBDetect repo](https://github.com/cbl-nabi/NPBDetect)
- **BGCat**: requires **ESM Cambrian (ESM C) 600M** weights, file `esmc_600m_2024_12_v0.pth`, downloaded from Hugging Face `EvolutionaryScale/esmc-600m-2024-12` into `data/weights/`. Deps: Python ≥3.10, RDKit (conda-forge), `pip install esm`, `pip install httpx`. MIT licence. **GPU requirement not stated** — [BGCat README](https://github.com/HassounLab/BGCat)
- **BiGCARP**: ~34M parameters, 32 layers, hidden dim 256; each version trained 300 epochs on **one 32 GB NVIDIA V100** with mixed precision. Weights on Zenodo (doi 10.5281/zenodo.6857704); training code `github.com/microsoft/bigcarp`; inference via `github.com/microsoft/protein-sequence-models`. **No licence stated.** Inference requirements not specified — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)
- **BGC-MAC**: ESM-2 650M embeddings + multihead self-attention with rotary position embeddings; 9-model ensemble from 9-fold CV; Optuna/TPE hyperparameter tuning. Code at `github.com/EvoCatalysis/BGC_annotation`, data on Zenodo — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)

### Inferences
- **The pickle concern is real but concentrated.** DeepBGC's models were fitted under scikit-learn **0.19.1** (2017-era). scikit-learn does not guarantee cross-version unpickling, and unpickling executes arbitrary code by construction. A 2026 environment cannot be expected to load a 0.19.1 RandomForest cleanly; in practice DeepBGC pins old versions or ships re-fitted models, which must be verified before relying on it. NPF's 0.23.1 (2020) has the same class of problem one generation less severely. **This should be treated as a hard blocker to verify empirically, not a theoretical risk.**
- NPBdetect is the lowest-friction deployment (CPU-only PyTorch, Docker image, MIT) but has *zero* dependency pinning, which is its own form of brittleness — an unpinned `pip install torch` in 2026 pulls a torch generation that did not exist when the model was saved.
- BGCat and BGC-MAC both need a ~600M-parameter PLM forward pass per gene/domain. For a few hundred genomes' worth of BGCs that is a GPU job in practice even though neither README says so. BGCat's two-step design (`embed.py` then `classify.py`) at least lets the expensive step be cached and run once.

### Gaps
- Could not confirm the on-disk serialization format of either DeepBGC's or NPF's shipped classifiers (pickle vs joblib) from documentation; both would have to be inspected in the installed package.

---

## Q4: What features does each model actually consume?

### Takeaway
This is the crux. **DeepBGC's classifier, BiGCARP and BGC-MAC are purely functions of biosynthetic-domain content** and therefore substantially re-express what BiG-SLiCE already computes. **Only NPF (via CARD resistance genes) and NPBdetect (via nucleotide and protein k-mers) consume signal that is demonstrably not domain-composition.** BGCat sits between: ESM C embeddings of gene nucleotide/protein sequence are richer than a domain bit-vector but are still a function of the same protein sequences.

### Cited Findings
- **DeepBGC classifier — Pfam only.** "The article never explicitly names the random forest's input features. It says the classifier identifies classes 'by their Pfam domain composition' and can reveal 'the most influential Pfam domains,' so Pfam domains are the implied input. It does not say whether the model uses averaged pfam2vec vectors or binary domain-presence vectors. Gene order is not mentioned." — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)
- **NPF — 1,809 features over 1,003 BGCs**, kept only if seen ≥5 times, comprising: counts of **Pfam domains, CDS motifs, smCOG** and **PKS/NRPS monomer predictions** from antiSMASH 4.1; **sub-Pfam domains** created by clustering selected Pfams with sequence similarity networks (EFI-EST); and **resistance genes from RGI 3.2.1 / CARD** — [Walker & Clardy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8243324)
- **NPBdetect — 1,311 input features** combining "Pfam domains (score cutoff 40, frequency cutoff 4) with **6- and 8-mer nucleotide profiles and 2-mer protein profiles**." Architecture: dense 1311 → 100 → 50 → 8, GELU activations, layer normalization after each hidden layer, sigmoid 8-node output, BCE loss with **class weighting**, SGD (lr 0.001, momentum 0.9, weight decay 0.001), batch 64, 100 epochs — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full)
- **BiGCARP — Pfam domain tokens only**, embedded with ESM-1b-averaged or random init; dilated 1D-conv masked language model (ByteNet/CARP family); BERT-style masking (15% selected, 80/10/10) — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)
- **BGC-MAC — antiSMASH-annotated protein domains**, each ESM-2-650M embedded to 1,280 dims; training corpus has **78,075 unique domains** — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)
- **BGCat — gene-level ESM C 600M embeddings** of biosynthetic / biosynthetic-additional genes; "uses a pre-trained protein language model to create gene representations, then a deep neural network to predict class labels" — [BGCat README](https://github.com/HassounLab/BGCat); [Porokhin et al., Bioinformatics](https://www.citedrive.com/en/discovery/fine-grained-structural-classification-of-biosynthetic-gene-cluster-encoded-products/)
- **Independent benchmark finding on representation choice:** BGC-Bench evaluated "twelve encoders across nucleotide, amino-acid, and Pfam-domain sequences, including compositional baselines for each input type" and concluded "**No single representation dominates. The best granularity depends on the biological scale of the task**" and "**Pretrained encoders do not consistently outperform other representations across tasks and splits**" — [Xiao et al., BGC-Bench, arXiv 2611.02275 / NeurIPS 2026](https://arxiv.org/abs/2611.02275)

### Inferences
**Redundancy verdict against a pipeline that already has antiSMASH 8 + BiG-SLiCE 2.0 (sparse biosynthetic-domain HMM vectors, cosine distance to MIBiG GCF centroids):**

| Tool | Feature basis | Redundant with BiG-SLiCE? |
|---|---|---|
| DeepBGC product-class RF | Pfam domain composition | **Almost entirely.** A RandomForest over Pfam counts is a supervised re-read of the same vector BiG-SLiCE builds. The only thing it adds is a *supervised* mapping to the MIBiG class label rather than a nearest-centroid one. |
| DeepBGC activity RF | Pfam domain composition | **Entirely redundant in features**, and (see Q5) near-random in performance. Low value. |
| NPF | Pfam + smCOG + monomer predictions + sub-Pfam SSN clusters + **RGI/CARD resistance genes** | **Partly independent.** The resistance-gene channel is genuinely orthogonal: self-resistance determinants encode the *target*, not the scaffold, and BiG-SLiCE's biosynthetic-domain HMM set does not contain CARD models. The monomer predictions and sub-Pfam SSN clusters are a *finer* read of the same proteins — not independent, but at higher resolution than a domain bit-vector. |
| NPBdetect | Pfam + nucleotide 6/8-mers + protein 2-mers | **Partly independent.** Raw k-mer composition is not domain content. But 2-mer protein composition and 6/8-mer nucleotide composition are weak, largely GC-content- and codon-bias-driven signals; see Q5 for how much they actually buy. |
| BiGCARP | Pfam domain token sequence | **Entirely redundant in information content**, though it adds *ordering* (BiG-SLiCE's vector is order-free, BiGCARP's is a sequence model). Order is a genuine increment over a bag-of-domains. |
| BGC-MAC | ESM-2 embeddings of antiSMASH domains | **Mostly redundant**, with two real increments: continuous embeddings place *unseen* domains near known ones (BiG-SLiCE's sparse HMM vector gives an unseen domain a zero), and the self-attention sees domain order. |
| BGCat | ESM C embeddings of whole biosynthetic genes | **Mostly redundant at the information level** but at the highest resolution of any tool here, and it bypasses the Pfam/HMM bottleneck entirely — a gene with no Pfam hit is invisible to BiG-SLiCE but still embedded by BGCat. |

- The general shape: **the only two feature channels in this entire landscape that BiG-SLiCE cannot in principle see are (a) CARD resistance genes (NPF) and (b) raw k-mer composition (NPBdetect).** Everything else is a different function of the same protein-domain content, differing in resolution (binary HMM hit → sub-Pfam SSN cluster → PLM embedding) and in whether order is modelled.
- BGC-Bench's finding that pretrained encoders do not consistently beat *compositional baselines* is the strongest available external evidence that the PLM-based tools (BGCat, BGC-MAC, BiGCARP) are not adding as much over simple composition as their papers imply. For a pipeline that already has a composition vector, that is close to a direct statement that the increment is small.

### Gaps
- No paper in this set runs the specific ablation the user needs: *performance with domain-composition features removed*, or *performance conditional on BiG-SLiCE GCF assignment*. NPF comes closest — it does report feature importances and identifies resistance genes among informative features — but I could not extract a clean "accuracy with vs without RGI features" number.

---

## Q5: Claimed accuracy, test-set construction, and how much to trust it

### Takeaway
**Product-class prediction is a solved-ish, high-accuracy task (AUROC 0.90–0.96+) on almost entirely non-homology-aware splits. Activity prediction is not solved: the best honest numbers are balanced accuracies in the 57–80% range, DeepBGC's activity classifier is close to a coin flip (mean AUC 0.603), and every tool's validation has a homology-leakage problem that its own authors mostly acknowledge.**

### Cited Findings — DeepBGC Random Forest (2019)

Training: **MIBiG v1.3 JSON**. Product-class model: **1,355 labelled BGCs** from the `biosyn_class` field. Activity model: **370 BGCs** from the `chem_act` field, excluding BGCs with no known activity. Multi-label binary vectors. Product classes: Polyketide, NRP, RiPP, Saccharide, Terpene, Alkaloid, Other. Activity classes: antibacterial, cytotoxic, inhibitor, antifungal (the four most common). Validation: **5-fold cross-validation**, fold scores merged into one ROC — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)

Product class (RandomForest columns, Table 1):

| Class | n | AUC | Precision | Recall |
|---|---|---|---|---|
| Polyketide | 644 | 0.903 | 0.876 | 0.898 |
| NRP | 433 | 0.907 | 0.904 | 0.850 |
| RiPP | 199 | 0.907 | 0.935 | 0.823 |
| Saccharide | 179 | 0.811 | 0.906 | 0.631 |
| Other | 154 | 0.583 | 0.876 | 0.171 |
| Terpene | 120 | 0.824 | 0.867 | 0.658 |
| Alkaloid | 39 | 0.607 | 0.733 | 0.216 |
| **Average** | 252 | **0.792** | **0.871** | **0.607** |

Activity (RandomForest):

| Activity | n | AUC | Precision | Recall |
|---|---|---|---|---|
| Antibacterial | 180 | 0.629 | 0.615 | 0.508 |
| Cytotoxic | 140 | 0.706 | 0.694 | 0.542 |
| Inhibitor | 81 | 0.545 | 0.473 | 0.115 |
| Antifungal | 71 | 0.532 | 0.360 | 0.073 |
| **Average** | 118 | **0.603** | **0.536** | **0.310** |

- Internal inconsistencies in the DeepBGC paper: the text rounds product-class average AUC to 0.80 while the table gives 0.792; the activity "Average" sample count (118) is lower than every individual class count shown and is unexplained — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)
- Class imbalance for the RF: "Not addressed… The article reports no class weighting, resampling, or threshold adjustment for it. The upsampling it mentions applies to the DeepBGC leave-class-out test, not the classifier." The paper does not state whether the 5 CV folds were stratified or grouped by cluster family — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)

### Cited Findings — NPF / Walker & Clardy (2021)
- Training on **MIBiG 1.4** (1,003 BGCs, 1,809 features). Labels binary for antibacterial, anti-Gram-positive, anti-Gram-negative, antifungal, antitumor/cytotoxic, and a combined antifungal/antitumor/cytotoxic class. "A compound was labeled active if the literature documented the activity. **Inactivity was assumed when a different activity was reported.**" Multi-product BGCs counted active if any product was active — [Walker & Clardy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8243324)
- Models: ExtraTreesClassifier, linear and RBF SVM, elastic-net logistic regression (SGDClassifier). "The paper does not name one overall winner. It says performance was generally independent of the method."
- **Balanced accuracy (10-fold CV):** antibacterial / anti-Gram-positive / combined antifungal-antitumor-cytotoxic **74–80%**; antitumor-cytotoxic **69–73%**; anti-Gram-negative **66–70%**; **antifungal only 57–64%**. AROC 0.57–0.79 across classifiers.
- Precision/recall tabulated only in text for antifungal: "about 78% precision at 33% recall, or about 30% precision at 90% recall."
- **Holdout design:** the 258 BGCs *added in MIBiG 2.0*, stratified by antiSMASH knownclusterblast similarity to training (ND, 0, 0–25, 25–50, 50–75, 75–100%). **Holdout balanced accuracy tracked similarity**: 67–98% in the 75–100% similarity bin, up to 85% in the 50–75% bin.
- Authors' own caveat: "the reported accuracies may be overestimated because training and validation data are similar," and hyperparameters were tuned on the full training set, "which the authors note may still cause some overfitting."
- Imbalance handling: balanced accuracy metric; scrambled-feature baselines scored ~50%; significance by one-way ANOVA. Antifungal positives ~20% of dataset, anti-Gram-negative ~17%. Authors attribute weaker antifungal/anti-Gram-negative results to fewer positives and note "activity labels may be biased toward active compounds" — [Walker & Clardy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8243324)

### Cited Findings — NPBdetect (2025)
- Peer-reviewed: **J Chem Inf Model 2025 Jul;65(13):7193–7208, DOI 10.1021/acs.jcim.5c00465**, e-pub 2025-06-16; preprint bioRxiv 10.1101/2024.06.20.599829, 2024-06-25. Authors Goyat H, Singh D, Paliyal S, Mantri S — [Europe PMC record](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=NPBdetect&format=json&resultType=core)
- **Training: 1,295 BGCs.** Test: **NPB-LM, a literature-mined set of 572 BGCs** — i.e. a genuinely separate acquisition, not a random split of the training pool. The page cites MIBiG 1.4 for the original literature curation and MIBiG 3.1 for validating the "NPF-latest" subset; **it does not give a specific MIBiG version for the final training set** — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full)
- 8 classes: antibacterial, antifungal, antitumor/cytotoxic, siderophore, antiprotozoal, inhibitor, antiviral, surfactant — [NPBDetect README](https://github.com/cbl-nabi/NPBDetect)
- **Per-class performance is reported only as a figure (Fig 9A), not as a table in the text.** Qualitatively from the text: "Siderophore and cytotoxic/antitumor were detected best. Antibacterial and antifungal were reasonable. **Surfactant, antiprotozoal, and antiviral were essentially undetected. Inhibitor and the three lowest-performing classes had ROC curves resembling a random classifier.** Overall hamming loss was 0.20" — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full)
- **Head-to-head vs NPF** (deltas only, not absolutes): balanced accuracy ~+2% antifungal, ~+5% cytotoxic/antitumor, comparable antibacterial; recall +7% antifungal, +37% cytotoxic/antitumor; F1 +8% antifungal, +17% cytotoxic/antitumor; **precision *lower* by ~5%/8%/6% for antibacterial/antifungal/cytotoxic-antitumor**; AUC higher for antibacterial and cytotoxic/antitumor, while NPF's SGD had a slightly better antifungal AUC (by 0.05) — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full)
- **NPBdetect does not benchmark against DeepBGC.** "The page mentions DeepBGC only in the introduction, noting its 370-instance training set. It contains no performance comparison against DeepBGC" — [NPBdetect bioRxiv full text](https://www.biorxiv.org/content/10.1101/2024.06.20.599829v1.full)

### Cited Findings — Product-class-only models
- **BiGCARP** (MIBiG, ensemble): Polyketide AUROC 0.898 (P 0.838 / R 0.835); NRP 0.898 (0.791/0.849); RiPP 0.963 (0.616/0.875); **Saccharide 0.773 with precision 1.000 and recall 0.006**; Other 0.763 (0.318/0.343); Terpene 0.869 (0.815/0.367); **Alkaloid 0.820 with precision 0.222 and recall 0.051**. "The ensemble beats DeepBGC on AUROC for 4 of 7 classes, but DeepBGC has higher precision and recall overall." F1 and accuracy not reported for product classes; the ~75% "accuracy" quoted in the paper is the *self-supervised validation* task, not product classification. Pretraining corpus: antiSMASH 2.0 on 6,200 complete + 18,576 draft bacterial genomes → 142,821 BGCs across 55 classes; 127,294 after removing MIBiG/test overlap. Fine-tuning used DeepBGC's set (617 positive / 10,128 negative; positives from MIBiG v1.4) — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)
- **BiGCARP split design (weak):** "The 80/10/10 split was applied to the total set… No sequence-identity or homology clustering is described. The only redundancy control is removing examples that are strict substrings of examples in another split. In practice, the split appears random with substring filtering." Note the paper itself states that random splitting is generally avoided in biological sequence modelling, and then does something close to it — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)
- Internal inconsistency in BiGCARP: vocabulary given as 19,550 in Results and ~19,500 in Methods; MIBiG product-class table sums to 1,768 BGCs but Methods says 1,406 — [Rios-Martinez et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10241353)
- **BGC-MAC**: trained on **2,635 experimentally validated BGCs from MIBiG 4.0** (2,114 with characterized products); 3,824 BGC–product pairs, 3,551 unique NPs, 78,075 unique domains. Split: 10 folds, fold 10 held out as test (**263 BGCs** for MAC), 9-fold CV on the rest producing a 9-model ensemble. Test AUROC **>0.96 for NRP, polyketide, RiPP, saccharide, terpene**, but only **0.857 for "other."** Higher average AUROC and F1 than antiSMASH 7.0 and DeepBGC in most classes; for saccharides antiSMASH recall was very low (**F1 0.071 vs 0.764 for BGC-MAC**). BGC-MAP: ensemble overall AUC 0.843, precision 0.420, recall 0.617 — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)
- BGC-MAC authors' own limitations: "Small training set, especially for underrepresented classes. Attention patterns are diffuse… Performance drops when the candidate library is large and structurally redundant." In five genome-level product-to-BGC tests only two true BGCs ranked in the top three; across ~10,800 Natural Products Atlas candidates "several true pairs ranked in the top 300, but some ranked poorly" — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)
- **BGCat**: classifies to **NPClassifier** nomenclature (294 classes in the shipped label list). Authors report it "outperforms state-of-the-art approaches in coarse-grained product classification and is effective for detailed classification," and applied it to relabel "**over 100k BGCs in antiSMASH DB** that presently have minimal information about their products" — [Porokhin, Mevers, van der Hooft & Hassoun, Bioinformatics, DOI 10.1093/bioinformatics/btag559](https://www.citedrive.com/en/discovery/fine-grained-structural-classification-of-biosynthetic-gene-cluster-encoded-products/); [BGCat README](https://github.com/HassounLab/BGCat)

### Cited Findings — Fungal adaptation (out of main scope)
- Riedling, Walker & Rokas adapted the Walker–Clardy bacterial models to fungal BGCs; received Sept 2023, published Jan 2024 in **Microbiology Spectrum**. Balanced accuracies **~51–68%** for antibacterial, antifungal and cytotoxic/antitumor. Authors attribute the modest accuracy to the small fungal dataset and the few fungal pathways with known products/activities; **adding bacterial training data did not clearly help** — [Riedling et al., Microbiol Spectrum 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10846162)

### Inferences
- **Split quality, ranked honestly:**
  1. **NPF** — best of a bad field. The MIBiG-2.0-additions holdout *stratified by knownclusterblast similarity* is the single most informative validation experiment in this literature, because it directly measures the homology-leakage effect rather than hiding it. Its finding — accuracy rises monotonically with similarity to training, reaching 67–98% only in the 75–100% bin — is **the best available quantification of how much every other tool's number is inflated.**
  2. **NPBdetect** — a separately literature-mined 572-BGC test set is a real independent acquisition, better than a random split. But nothing indicates it was *homology*-filtered against training; literature-mined BGCs are overwhelmingly homologues of already-characterised ones, so leakage is likely still present.
  3. **BGC-MAC** — fold-10 holdout with no stated homology clustering. A random 10% of MIBiG 4.0 will contain many near-duplicates of the training 90% (MIBiG is full of near-identical variant clusters). **AUROC >0.96 on such a split should be read as "can recognise a homologue," not "can generalise."**
  4. **DeepBGC** and **BiGCARP** — plain k-fold / 80-10-10 with no family-aware grouping. Worst case.
- **DeepBGC's activity classifier should be regarded as non-functional for the user's purpose.** Mean AUC 0.603, mean recall 0.310, antifungal AUC 0.532 and recall 0.073, inhibitor AUC 0.545 and recall 0.115. Those are barely-above-chance numbers *on an optimistically split test set*, trained on only 370 BGCs. Under a homology-aware split they would plausibly fall to chance. The product-class RF is genuinely usable (mean AUC 0.792) but is the single most redundant model in the whole set relative to BiG-SLiCE.
- **Precision/recall are reported but asymmetrically, and the recall columns are where the field's weakness lives.** Note the pattern across three independent tools: DeepBGC Alkaloid recall 0.216, "Other" recall 0.171; BiGCARP Saccharide recall 0.006 at precision 1.000, Alkaloid recall 0.051. A precision of 1.000 at recall 0.006 is a model that has learned to say "no" — it is a reporting artefact, not a capability. Any paper quoting only AUROC or only accuracy for these classes is concealing this.
- **Class imbalance is handled properly by exactly two tools.** NPF uses balanced accuracy throughout plus scrambled-feature null baselines. NPBdetect uses explicit class weighting in the BCE loss and reports hamming loss. DeepBGC does neither, BiGCARP reports no F1 for product classes, and BGC-MAC reports F1 but on a 263-BGC test set where rare classes have single-digit counts.
- **NPBdetect's own results argue against using 5 of its 8 classes.** Surfactant, antiprotozoal, antiviral "essentially undetected"; inhibitor ROC "resembling a random classifier." That leaves siderophore, cytotoxic/antitumor, antibacterial and antifungal as the only ones with signal — i.e. roughly DeepBGC's and NPF's original class list, plus siderophore. Siderophore is the interesting addition and is also the easiest class to predict from domain content (IucA/IucC, salicylate synthase, etc.), which is itself a redundancy warning.
- **The accuracy-vs-imbalance question has a clean answer: no, the reported accuracy does not survive imbalance, and the papers that look best are the ones that report the least per-class detail.**

### Gaps
- NPBdetect's per-class numeric AUC/F1/precision/recall are locked in Figure 9A and are not in the extractable text; I could not obtain them. The published JCIM version is paywalled. **This is the most important missing number in these notes** — the only quantitative claims available are the deltas vs NPF.
- BGCat's actual performance figures (per-level accuracy, comparison numbers vs DeepBGC/BiGCARP, split methodology) could not be retrieved — the bioRxiv server rate-limited repeatedly and the README reports no metrics. Its split methodology in particular is unverified.
- No tool in this set reports performance conditioned on taxonomic novelty (e.g. held out by genus), which is the split that matters most for a discovery pipeline looking at new isolates.

---

## Q6: Independent third-party benchmarking

### Takeaway
There is **essentially no peer-reviewed third-party head-to-head benchmark of BGC *bioactivity* predictors.** The one substantial independent evaluation effort is BGC-Bench (NeurIPS 2026), which is a benchmark *framework* over representation learning rather than a tool bake-off, and its headline conclusions are unflattering to the PLM-based approaches. Every performance claim in Q5 is self-reported by the tool's own authors.

### Cited Findings
- **BGC-Bench**, Hanlin Xiao, Eriko Takano, Mauricio A. Álvarez, Rainer Breitling (Manchester). arXiv 2611.02275 (v1 1 Nov 2026, v2 11 Nov 2026), 43 pages, **accepted at NeurIPS 2026 Evaluations and Datasets Track**, CC BY 4.0. Five MIBiG-derived tasks from A-domain substrate prediction to BGC–molecule retrieval; evaluation under **genotype-shift and phenotype-shift splits**; an active-learning setting for label-scarce discovery; twelve encoders across nucleotide, amino-acid and Pfam-domain granularities including **compositional baselines for each input type** — [arXiv 2611.02275](https://arxiv.org/abs/2611.02275)
- BGC-Bench's critique of the existing literature: "existing benchmarks often rely on **coarse classification over small curated datasets**. This gives limited discrimination between models and little insight into downstream usefulness" — [arXiv 2611.02275](https://arxiv.org/abs/2611.02275)
- BGC-Bench's key findings: "No single representation dominates. The best granularity depends on the biological scale of the task." "**Pretrained encoders do not consistently outperform other representations across tasks and splits.**" "Most tasks remain data-limited. Encoder rankings change with labeling budget. Acquisition strategies yield only modest gains." — [arXiv 2611.02275](https://arxiv.org/abs/2611.02275)
- A separate NeurIPS 2026 paper audits prior BGC–spectrum linking systems and reports "that two tools returned no predictions for any uncharacterized BGCs in the validation genomes," and flags "evaluation practices that can inflate scores, such as removing low-confidence queries instead of counting them as failures," testing on organisms absent from training data — ["Benchmarking under Sparse Ground Truth: Cross-Modal Retrieval for Drug Discovery from Microbial Natural Products", NeurIPS 2026](https://neurips.cc/virtual/2026/163819)
- **BGC-QUAST**, a 2026 preprint, is "a quality assessment tool for genome mining software" using standardized metrics, but addresses BGC *prediction overlap*, not bioactivity — [BGC-QUAST preprint](https://sciety.org/articles/activity/10.64898/2026.05.04.722653)
- The only cross-tool comparisons that exist are author-run: NPBdetect vs NPF (NPBdetect's authors); BGC-MAC vs antiSMASH 7.0 and DeepBGC (BGC-MAC's authors, product class only); BiGCARP vs DeepBGC (BiGCARP's authors, product class only).

### Inferences
- The absence of independent bioactivity benchmarking is not an accident — there is no ground-truth bioactivity dataset of the size needed. MIBiG's `chem_act` field is itself the training label for nearly every tool, so any benchmark built on MIBiG is scoring tools on their own training distribution.
- BGC-Bench's inclusion of **compositional baselines at every granularity** is the design the user should care about: it is the closest thing in the literature to a test of whether PLM embeddings beat plain composition. The answer reported — that pretrained encoders don't consistently win — materially weakens the case for adding BGCat or BGC-MAC to a pipeline that already has a composition vector from BiG-SLiCE.
- The "two tools returned no predictions for any uncharacterized BGCs" finding in the retrieval audit is a warning that applies here too: tools validated on MIBiG often degrade to silence or to uninformative uniform scores on genuinely novel clusters, which is exactly the regime a discovery pipeline operates in.

### Gaps
- I could not extract BGC-Bench's per-encoder result tables (the PDF would not render to text), so I cannot say *which* of the twelve encoders won on which task, nor whether any of the named tools (DeepBGC, NPF, NPBdetect, BiGCARP) was evaluated as such rather than only their underlying representations. **This paper is worth a direct read — it is the single most relevant external source found.**

---

## Q7: Which of these can be checked TODAY with genomes only (no MS, no bioactivity assays)?

### Takeaway
**Product-class predictions are checkable today; activity predictions are essentially not.** The pipeline already generates two independent class labels (antiSMASH 8 rule-based product type, BiG-SLiCE nearest-MIBiG-GCF) that can be used as silver-standard ground truth for any product-class model. For activity, the only checkable cases are loci that hit a characterised MIBiG cluster, and those are precisely the cases where the prediction is redundant with simply looking up the reference compound.

### Cited Findings
- antiSMASH itself emits a rule-based product class, and BGC-MAC was benchmarked directly against antiSMASH 7.0's class calls — demonstrating that antiSMASH class output is usable as a comparison target; notably antiSMASH's saccharide recall was poor (F1 0.071 vs BGC-MAC's 0.764), so the two disagree substantially in at least one class — [Lu et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12744964)
- NPF's validation design is itself the template for a genomes-only check: it stratified holdout BGCs by **antiSMASH knownclusterblast similarity** to training and reported accuracy per similarity bin — a procedure that needs only genomes and antiSMASH — [Walker & Clardy 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8243324)
- MIBiG carries per-compound activity annotations (`chem_act`) — the field DeepBGC used to build its 370-BGC activity training set — so any locus matching a MIBiG entry has a lookupable activity label — [Hannigan et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6765103)
- BGCat demonstrated the "apply to unlabelled public BGCs" check at scale, labelling >100k antiSMASH DB BGCs — [Porokhin et al., Bioinformatics](https://www.citedrive.com/en/discovery/fine-grained-structural-classification-of-biosynthetic-gene-cluster-encoded-products/)

### Inferences
Concretely checkable today, in descending order of value:

1. **Product-class concordance triangle.** Run DeepBGC's product-class RF (or BGC-MAC/BGCat) on loci where antiSMASH 8 gives a confident rule-based class and BiG-SLiCE gives a confident MIBiG GCF assignment. Three independent-ish labels per locus. Disagreement rate is a direct, free measurement of marginal information. **If the ML class agrees with antiSMASH/BiG-SLiCE ~95% of the time, the redundancy question is answered empirically and the tool can be dropped.**
2. **Reproduce the NPF similarity-stratified holdout on the user's own data.** Bin loci by knownclusterblast identity to MIBiG (or by BiG-SLiCE cosine distance to the nearest GCF centroid) and look at whether any activity predictor's confidence collapses in the low-similarity bins. If predicted-activity distribution is flat or degenerate for distant loci, the tool is not generalising and is only re-reporting homology. This needs genomes only.
3. **MIBiG-hit retrospective.** For loci whose BiG-SLiCE centroid is a characterised MIBiG GCF, compare predicted activity against the MIBiG `chem_act` of the reference compound. This is an honest-ish check but is leakage-contaminated: those same MIBiG entries are in every tool's training set, so high agreement proves memorisation, not prediction. Treat a *failure* here as damning and a *success* here as meaningless.
4. **Siderophore as the one tractable activity call.** NPBdetect's siderophore class is reportedly its best-performing, and siderophore production is uniquely verifiable without MS or bioactivity assays — CAS agar assay is cheap, and the genomic signature is distinctive. This is the one activity prediction with a plausible same-week wet-lab check.

Not checkable today: antibacterial, antifungal, cytotoxic, antiviral, antiprotozoal, surfactant, inhibitor calls on novel loci. These need compound isolation or at minimum metabolomics.

### Gaps
- I found no published protocol or script for the concordance check described above; it would have to be written. No tool ships a "compare my prediction to antiSMASH's class" mode.

---

## Summary recommendation for the pipeline (inference, clearly labelled as such)

These are my conclusions, not sourced claims.

- **Do not add DeepBGC's activity classifier.** Mean AUC 0.603 on an optimistic split, trained on 370 BGCs from MIBiG 1.3, features are Pfam composition — it is simultaneously the least accurate and the most redundant thing in this landscape.
- **Do not add DeepBGC's or BiGCARP's or BGC-MAC's product-class model for information value**; all three are supervised re-reads of the domain vector BiG-SLiCE already builds. BGC-MAC is the best of them (AUROC >0.96) and may be worth it purely as a *convenience* label, not as new evidence. Its "other" class (AUROC 0.857) is where the real difficulty hides.
- **NPF is the most interesting tool for the redundancy criterion**, because the CARD/RGI resistance-gene channel is genuinely orthogonal to biosynthetic-domain content, and because its similarity-stratified holdout is the most honest validation in the field. Costs: a second annotation tool, a 2020-era scikit-learn environment, and accuracy that is 57–80% balanced — useful for ranking, not for calling.
- **NPBdetect is the most deployable** (antiSMASH 7 gbk → CSV, Docker, MIT, CPU, class-weighted loss, independent 572-BGC literature test set) and adds a partly-orthogonal k-mer channel, but by its own authors' account only ~4 of its 8 classes have real signal, and its precision is *worse* than NPF's on all three shared classes.
- **BGCat is the one to watch** — newest (Bioinformatics 2026), finest-grained (294 NPClassifier classes vs MIBiG's 7), cleanest input contract, and the only one whose output granularity would actually tell the pipeline something BiG-SLiCE's GCF centroid does not. But it emits ranks not probabilities, publishes no metrics in its README, and its split methodology is unverified.
- **Read BGC-Bench (arXiv 2611.02275) before committing to any PLM-based tool.** Its finding that pretrained encoders do not consistently beat compositional baselines is the closest thing to a direct answer to the redundancy question, and it comes from a group with no tool of its own to defend.
