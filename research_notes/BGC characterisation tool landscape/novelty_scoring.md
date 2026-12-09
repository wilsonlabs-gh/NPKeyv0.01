# BGC Novelty Scoring: Distance-to-Chemistry, Reference Bias, and Honest Claims

**Scope note:** Research conducted 2026-11-26. Bacterial focus. The consumer pipeline uses BiG-SLiCE 2.0 `membership_value` distance (0–2, cosine-like on L2-normalised biosynthetic-domain feature vectors) to nearest MIBiG 4.0-derived GCF centroid. The single most important finding below is that **this specific metric is the worst-performing of all benchmarked BGC similarity measures at predicting chemical similarity** — see Q1.

---

## Q1. The distance-to-chemistry relationship

### Takeaway

There is now one direct, quantitative benchmark (Oyedele & Walker, *Bioinformatics*, Nov 2025) correlating BGC similarity metrics against Tanimoto similarity of their true products. All methods correlate weakly-to-moderately; **BiG-SLiCE distance was the single weakest predictor tested (Spearman ρ = −0.19, i.e. ~4% of variance in product similarity explained)**, and the authors conclude overall gene content "may not be that predictive of its product structure." Any novelty score built on BiG-SLiCE distance alone is therefore resting on a near-null chemical signal.

### Cited Findings

**The primary benchmark**

- Oyedele AS & Walker AS, "Benchmarking methods for measuring biosynthetic gene cluster similarity and determination of gene cluster families," *Bioinformatics* 41(12): btaf636, published online **21 Nov 2025** (received 13 May 2025, accepted 12 Nov 2025). DOI 10.1093/bioinformatics/btaf636 — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Dataset: **1,438 MIBiG clusters** linked to products in **NPAtlas v2023_06** (downloaded 28 Feb 2024); MIBiG 4.0 (Zdouc et al. 2025) cited as BGC source. Chemical similarity = Tanimoto on RDKit fingerprints (8,192 bits); for multi-product BGCs the **maximum** pairwise Tanimoto was used — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Methods benchmarked: KnownClusterBlast (antiSMASH 7.1.0), BiG-SCAPE 1.1.2 (cutoffs 0.3/0.5/1.0), **BiG-SLiCE 2.0.0 (threshold 0.4)**, clust-o-matic (0.5 cutoff), lsaBGC 1.52 — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

**Overall Spearman ρ vs Tanimoto (all P < .0005). Only Spearman reported; no Pearson given.**

| Method | Spearman ρ |
|---|---|
| KnownClusterBlast (similarity) | **0.47** |
| BiG-SCAPE, 0.5 cutoff | 0.40 |
| BiG-SCAPE, 0.3 cutoff | 0.26 |
| BiG-SCAPE, 1.0 cutoff | 0.26 |
| lsaBGC, threshold 50 | 0.31 |
| clust-o-matic (distance) | −0.28 |
| clust-o-matic, distances >0.5 excluded | −0.19 |
| **BiG-SLiCE (distance)** | **−0.19** |
| lsaBGC (similarity) | 0.19 |

— [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

- Authors characterise the whole range (|ρ| 0.19–0.47) as **weak to moderate** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

**BiG-SLiCE ρ broken down by compound class** (hybrids included / hybrids excluded): PK −0.11/−0.21; NRP −0.23/−0.38; alkaloid −0.15/−0.25; RiPP −0.13/−0.14; saccharide −0.49/−0.58; terpene −0.37/−0.42; other −0.28/−0.26 — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

- BiG-SLiCE is weakest exactly where the drug-relevant chemistry mostly lives: **PK (−0.11) and RiPP (−0.13)** are its two worst classes with hybrids included — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Cluster-coherence (silhouette, method score / structure Tanimoto): BiG-SCAPE 0.3 best at **0.71 / 0.56**; **BiG-SLiCE 0.09 / 0.04**; lsaBGC 0.01 / −0.07. BiG-SLiCE GCFs are barely internally coherent even in BiG-SLiCE's own feature space, let alone in chemical space — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Supervised clustering agreement with chemical (Butina 0.2) clusters: best was clust-o-matic (0.5) — adjusted Rand 0.42, adjusted mutual information 0.48, V-measure 0.97, Fowlkes–Mallows 0.45. At Butina 0.3, BiG-SCAPE 0.5 led on adjusted Rand (0.31) and AMI (0.43) — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Correlation is **highly sensitive to the arbitrary cutoff**: BiG-SCAPE ρ = 0.40 at cutoff 0.5 but 0.26 at both 0.3 and 1.0; clust-o-matic improved from −0.28 to −0.19 when distances >0.5 were dropped; lsaBGC from 0.19 to 0.31 when thresholded at 50 — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Authors state explicitly that **default thresholds were designed for forming gene cluster families, not for judging similarity scores** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- KnownClusterBlast's leading score is partly an artefact: it omits pairs below a homology threshold, which the authors note may favour it — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- Authors' conclusion: all methods had "at best a moderate correlation" with product similarity; overall gene content "may not be that predictive of its product structure"; new methods are needed focusing on the genes most informative for structure — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

**Counterexamples — near-identical BGCs, different products**

- **BGC0002295 vs BGC0000375**: completely homologous by both KnownClusterBlast and clinker; one reported to make minimycin *and* indigoidine, the other only indigoidine. Authors suggest missing product records may explain it — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- **BGC0002426 (svetamycins) vs BGC0001512 (BE-24566B)**: scored 100% similarity despite being assigned to different biosynthetic classes (NRPS vs PKS); the first was subsequently found to be **misannotated in MIBiG** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- **BGC0002608 (ochratoxin A) vs BGC0001405 (chaetoviridin)**: scored 100% because the entry contained only one annotated gene with homology — attributed to truncation/annotation failure — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

**Counterexamples — divergent BGCs, similar products / asymmetry artefacts**

- **BGC0001703 vs BGC0002480**: KnownClusterBlast score 100% in one query direction, **31% in the reverse**, against an actual Tanimoto of **0.09**. Query direction alone swung the answer — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- **BGC0002078 and BGC0002079**: fully homologous in MIBiG but **split by antiSMASH**, artificially lowering their similarity score — a pure cluster-boundary artefact — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- In several outliers, one BGC carried extra transport or regulatory genes, so cluster similarity did not track product similarity — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

**BiG-SLiCE's own stated limits (from its authors)**

- Kautsar SA et al., "BiG-SLiCE: A highly scalable tool maps the diversity of 1.2 million biosynthetic gene clusters," *GigaScience* 10(1): giaa154 (2021) — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- The representation "only looks at absence/presence patterns of (sub-)Pfam features," so **copy-number variation is not captured** — directly relevant to PKS/NRPS module count, which controls chain length — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- The pHMM models "may fail to capture the diversity of certain tailoring domains" — i.e. precisely the enzymes that diversify a scaffold — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- **RiPP variation driven by precursor peptide sequence is not well represented** — the precursor is the structure, and it is essentially invisible to the feature vector — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Feature counts are uneven across BGC classes (polyketide BGCs yield high feature counts; NRP, terpene and RiPP BGCs yield low counts), producing a large GCF-size dichotomy — **so a given distance value does not mean the same thing across classes** — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Clustering is **non-deterministic**: k-means bin sizes depend on random initialisation, and 21 bins contained a single BGC — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- BIRCH produces spherical partitions and cannot find non-convex clusters the way Affinity Propagation can; the authors call this the main trade-off for scalability — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Authors' own membership categories — "core" (d ≤ T), "putative" (T < d ≤ 2T), "orphan" (d > 2T) — are described by them as **arbitrary** — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- The authors state **"a more robust approach needs to be designed for choosing a threshold for clustering"** and that the T = 900 used for their novelty analysis was "arbitrary" and possibly "too lenient in some cases" — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- The authors give a worked case of a BGC at d = 895 from a MIBiG BGC that encodes a **non-equivalent pathway** — they do not translate distance ranges into chemical difference anywhere — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)

**Version/metric caveat on the 0.4 threshold**

- BiG-SLiCE 1.0 operates in **Euclidean space** on bitscore-weighted features (Boolean biosynthetic-Pfam features coded 0/255; sub-Pfam features ranked 255/170/85), with thresholds on a T ≈ 300–1,500 scale. The paper does not mention cosine distance — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- BiG-FAM was built with BiG-SLiCE 1.0.0 at **T = 900**, yielding 29,955 GCF models — a different scale entirely from a 0–2 cosine-like distance — [Source](https://academic.oup.com/nar/article/49/D1/D490/5917658)
- The **0.4 cutoff is a BiG-SLiCE 2.0 / L2-normalised convention inherited by citation, not an independently chemistry-calibrated value**: Beck et al. (2023) state they regrouped BGCs "by L2-norm distance at a threshold of 0.4, **following Gavriilidou et al. (2022)**" — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/); the BGC Atlas product-classification work likewise used "BiG-SLiCE 2.0.0 with a distance threshold of 0.4," producing 18,596 GCFs — [Source](https://academic.oup.com/bioinformatics/article/42/8/btag559/8762631)

### Inferences

- ρ = −0.19 implies **ρ² ≈ 0.036**: BiG-SLiCE distance accounts for roughly **3–4% of the rank variance in product Tanimoto similarity**. For the user's pipeline this means a locus at distance 0.4 versus one at distance 1.2 carries almost no information about whether their products differ chemically. Treating `membership_value` as a chemistry-novelty axis is quantitatively unsupportable as a primary signal.
- The *sign* is correct (greater distance → lower chemical similarity) but the *magnitude* is near-noise. The honest engineering move is to use the distance as a **coarse 2–3 bin filter** (e.g. "has a close characterised relative" vs "does not"), never as a continuous rank-ordering score, and never with decimal precision implying resolution it does not have.
- The user's stated calibration ("~0.4 ≈ 92% cosine similarity") is a *geometric* restatement of the metric, not a *chemical* one. Geometric similarity in domain-presence space has been measured against chemistry and found to be ~4% explanatory. The two should never be conflated in the UI or in any claim.
- BiG-SCAPE at cutoff 0.5 (ρ = 0.40) and KnownClusterBlast (ρ = 0.47) are roughly **2–2.5× more informative about chemistry** than BiG-SLiCE. If the pipeline can afford BiG-SCAPE or can simply read antiSMASH's own KnownClusterBlast output (which it already computes), adding that as a second, better-correlated axis is the highest-value single improvement available.
- The silhouette result (0.09 / 0.04) suggests BiG-SLiCE GCF assignment itself is unstable near boundaries, so a locus's *assigned centroid* — and therefore its distance — may change between runs or with marginal input changes. Distances should be reported with an explicit stability caveat, and ideally the distance to the 2nd- and 3rd-nearest centroid should be shown so the user can see whether the assignment was decisive.
- Class-conditional behaviour matters: because feature richness differs systematically by class, a distance of 0.4 for a terpene BGC (few features) and 0.4 for a *trans*-AT PKS (many features) are not comparable. Any score should be **normalised within BGC class**, or at minimum must not rank across classes on raw distance.
- The documented counterexamples are not exotic edge cases — several arose from **database and annotation errors** (misannotation, truncation, antiSMASH splitting one cluster into two). A pipeline running on hundreds of draft genomes will hit the splitting/truncation failure mode at a much higher rate than a curated MIBiG-vs-MIBiG benchmark does, so the user should expect the real-world correlation to be *worse* than −0.19, not better.

### Gaps

- No study found that correlates BiG-SLiCE **2.0** cosine-like `membership_value` specifically against chemistry independently of Oyedele & Walker; that paper used BiG-SLiCE 2.0.0 at threshold 0.4, so it is directly applicable, but it is a single study with one dataset and has been published only ~12 months.
- No published mapping from any BiG-SLiCE distance value to an expected/confidence-bounded Tanimoto range. Nobody has published the calibration curve that would let a score say "distance 0.4 implies product Tanimoto X ± Y."
- Oyedele & Walker report only Spearman; no Pearson, no R², no confidence intervals on the correlations were extractable from the text retrieved.
- The total number of BGC–compound pairs behind the overall correlations was not reported as a single figure (per-class counts are in their Table 2, which I could not extract).

---

## Q2. Reference incompleteness versus true novelty

### Takeaway

MIBiG 4.0 holds only **3,059 curated entries** against an estimated >90,000 bacterial GCFs, and ~96.6% of GCFs from a 1.2-million-BGC survey had no MIBiG relative at all — so "far from MIBiG" is the default state of essentially every BGC, not a discriminating signal. The published strategies for separating reference-gap from true novelty are: (a) measure distance against the large *uncharacterised* corpus (BiG-FAM / BGC Atlas) as well as MIBiG, (b) correct taxonomically, using genus as the comparison unit, and (c) rarefaction. There is a second, subtler trap: antiSMASH detection rules are themselves derived from known chemistry, which bounds how unprecedented anything it finds can be.

### Cited Findings

**MIBiG 4.0 composition**

- Zdouc MM, Blin K, et al., "MIBiG 4.0: advancing biosynthetic gene cluster curation through global collaboration," *Nucleic Acids Research* 53(D1): D678–D690, **published 6 Jan 2025** — [Source](https://academic.oup.com/nar/article/53/D1/D678/7919508)
- **3,059 total entries**, a 22% increase over MIBiG 3.0 — [Source](https://academic.oup.com/nar/article/53/D1/D678/7919508)
- 1,655 entries linked to 3,604 biological activities; 2,634 entries have 5,002 associated chemical structures; **672 entries still lack any chemical structure** — [Source](https://academic.oup.com/nar/article/53/D1/D678/7919508)
- Entries carry a quality tier (high / medium / **questionable**). Of the 1,147 entries contributed in the 4.0 community effort (557 new, 590 modified by 267 contributors over 8,304 edits), only **464 (40%) had been peer-reviewed** at time of writing — [Source](https://academic.oup.com/nar/article/53/D1/D678/7919508)
- The authors state the repository "still only describes a part of the continuously growing known biosynthetic space," but give no fraction — [Source](https://academic.oup.com/nar/article/53/D1/D678/7919508)

**Taxonomic bias — direct and proxy evidence**

- The BiG-SLiCE authors report MIBiG contained **636 *Streptomyces* entries vs 88 *Aspergillus* entries**, and describe fungi as "underexplored" relative to bacteria — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- The same authors note NCBI is "biased toward abundant organisms that are easy to isolate such as *Streptomyces*," and that pathogens with many sequenced genomes inflate GCF richness counts — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Genome-sampling bias in a representative survey: *Staphylococcus* 7,228 genomes, *Mycobacterium* 2,890, *Pseudomonas E* 2,410, *Bacillus A* 1,208, *Streptomyces* 1,186 — i.e. clinical taxa are sequenced far more than biosynthetically rich ones — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- A *Streptomyces* pangenome study reported 21,404 BGCs (~30%) matched one of just **475 characterised MIBiG BGCs**, and explicitly notes its novel-BGC estimates "inherently depend on the completeness of the MIBiG database, potentially introducing bias" — [Source](https://link.springer.com/article/10.1186/s13059-024-03471-9)
- An older analysis found that within *Streptomyces*, **16S identity does not correlate with BGC content** — so taxonomy is a weak proxy for biosynthetic content even within a well-sampled genus — [Source](https://www.researchgate.net/publication/335939765_Taxonomic_and_Metabolic_Incongruence_in_the_Ancient_Genus_Streptomyces)

**How far "far from MIBiG" is the norm**

- Of 29,955 GCFs computed from 1,225,071 BGCs, **96.63% (~28,948) were uncharacterised** — i.e. distantly related to no MIBiG BGC; 1,040 came only from MAG datasets — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- 566,072 BGCs (46.2% of input) were classed as "related to MIBiG BGCs," leaving ~53.8% outside that category by arithmetic (the authors do not state this directly) — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)

**Methods used to separate reference-gap from true novelty**

- **Compare against the uncharacterised corpus, not just MIBiG.** BiG-FAM provides 29,955 GCF models built from 1.2M BGCs with BiG-SLiCE 1.0.0 at T = 900, specifically to let a query BGC be placed against *all known biosynthetic space*, characterised or not — [Source](https://academic.oup.com/nar/article/49/D1/D490/5917658)
- **BGC Atlas** adds taxonomic and environmental context at scale; v1 (*NAR* 2025, 53:D618–D624) reported ~1.8M BGCs from >35,000 MGnify metagenome datasets, found RiPPs the most common class, and found most GCFs show strong **environmental specificity** — [Source](https://academic.oup.com/nar/article-pdf/53/D1/D618/60197927/gkae953.pdf)
- **Taxonomic correction via genus-level comparison.** Gavriilidou et al. found biosynthetic diversity varies much less *within* a genus than across broader groupings, making genus the useful unit for comparison — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- **Rarefaction** was used by Gavriilidou et al. to extrapolate total GCFs in bacteria rather than to count observed ones — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- **GCF-confidence flag.** novelBGC's design checks whether at least one member of the *nearest GCF* is a curated MIBiG cluster — a direct operationalisation of "is my neighbourhood characterised at all?" — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- Beck et al. define a GCF as "characterized" iff it contains ≥1 MIBiG BGC, and immediately caveat that **MIBiG does not cover all known natural products, so some "uncharacterized" GCFs probably encode already-known compounds** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)

**The detection-rule ceiling (important and under-appreciated)**

- The BiG-SLiCE authors note the analysis covers only what antiSMASH detects, and that **most antiSMASH detection rules derive from MIBiG-type knowledge**, so detected BGCs are evolutionarily related, "albeit distantly," to at least one MIBiG BGC — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Correspondingly, extremely small BGCs "harboring only a few genes, are frequently overlooked as they usually do not pass hard-coded thresholds" — the cited case being **tryptorubin, a 1.2 kb cluster missed by genome mining** — [Source](https://www.beilstein-journals.org/bjoc/articles/18/178)
- The BiG-SLiCE authors also warn that a lenient threshold can lump low-feature BGCs into large GCFs, **inflating the "related to MIBiG" count** — the bias runs in the direction of under-calling novelty for feature-poor classes — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Their overarching caution: "care should be taken not to accept the numbers at face value," because many factors remain unconsidered — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)

### Inferences

- With 3,059 MIBiG entries against a rarefaction estimate of >90,000 bacterial GCFs (Q4), **MIBiG covers on the order of 3% of bacterial GCF space**. A distance-to-MIBiG score is therefore measuring, to first order, the sampling density of the curation effort near the query — not the chemistry.
- The practical consequence for the user: for a coral symbiont, P(far from MIBiG) ≈ 1 regardless of the truth. A score whose top output is "this is far from MIBiG" has **almost zero discriminating power** across hundreds of genomes, because nearly every locus will score that way. The score's job must be reframed from "is this far?" to "**is this unusually far, given its taxon and class?**"
- The strongest available correction is a **two-reference design**: distance to MIBiG (characterised space) *and* distance to BiG-FAM/BGC Atlas (all known biosynthetic space, mostly uncharacterised). The informative quadrant is **far from MIBiG AND far from BiG-FAM** — that is the only configuration that is evidence of genuine unprecedentedness rather than curation gap. Far from MIBiG but *close* to a populous BiG-FAM GCF means "common in nature, nobody has characterised it" — which is a different and arguably more tractable opportunity, but not unprecedented chemistry.
- A third useful axis follows from BGC Atlas's environmental-specificity finding: a GCF that is abundant across many unrelated environments is likely a widespread uncharacterised pathway; one that is restricted and rare is a better novelty candidate. Both are "far from MIBiG."
- **Taxonomic normalisation should be done as a within-genus (or within-family) z-score or percentile of distance**, following Gavriilidou's finding that genus is the natural comparison unit. "This locus is at the 95th percentile of distance-to-MIBiG among loci from its genus" is a defensible statement; "this locus is at distance 1.1" is not.
- The detection-rule ceiling imposes a hard honesty constraint: the pipeline **cannot detect genuinely unprecedented biosynthetic logic at all**, because antiSMASH only fires on rules abstracted from known chemistry. Everything the pipeline surfaces is, by construction, a variation on known biosynthetic paradigms. The novelty score should be labelled as measuring *distance within known biosynthetic paradigms*, which is a materially weaker claim than "unprecedented."
- The 40%-peer-reviewed and "questionable" quality tiers in MIBiG 4.0 mean some reference centroids are themselves unreliable. Where a locus's nearest centroid is built from low-quality or structure-less entries (672 entries lack structures entirely), the distance is being measured to a poorly-defined point. **Propagating MIBiG entry quality into the confidence of the distance** is a cheap, defensible improvement.

### Gaps

- I could not extract the **taxonomic breakdown table from the MIBiG 4.0 paper itself** (the NAR page is 238k characters and the relevant section fell outside the windows retrieved). The 636-*Streptomyces* figure is from the BiG-SLiCE paper describing an **earlier MIBiG version**, so the precise MIBiG 4.0 genus/phylum distribution is unconfirmed. The qualitative direction (heavy *Streptomyces*/Actinomycetota dominance) is well-supported across sources, but **do not cite a specific MIBiG 4.0 percentage without checking the paper's own statistics**.
- No published study found that *quantifies* how much of a given BGC's distance-to-MIBiG is attributable to taxonomic sampling gap versus genuine chemical difference — i.e. nobody has decomposed the variance. This is the central unanswered question for honest novelty scoring.
- No validated rarefaction or saturation methodology specific to a user's own genome collection (as opposed to global surveys) was found.

---

## Q3. Published novelty scores

### Takeaway

Implemented novelty scores from 2020–2026 exist but are thin: the explicit two-component schemes are **all recent, unreviewed preprints with user-adjustable weights and no published defaults**, and I found **no novelty score anywhere that has been prospectively validated by isolating the compounds it prioritised**. The most honest published artefacts are the *caveats*: one composite-score paper states outright that its ≤30% similarity cutoff "is not a validated predictor of chemical novelty," and the one ML bioactivity predictor with real accuracy numbers degrades precisely on the novel BGCs it is meant to rank.

### Cited Findings

**novelBGC (dual-score framework)**

- Shukla G, Merugu, Sharma; "novelBGC: An interactive dual-score framework for biosynthetic gene cluster novelty assessment and candidate prioritisation," **bioRxiv preprint, 2026 — not peer reviewed** — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1)
- Pipeline: assemblies (FASTA) → QUAST quality check → antiSMASH BGC prediction → three comparison modules (MIBiG, gene cluster families, CARD) → novelty scoring producing two metrics — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)
- **Reference Similarity: `RS = Σ wᵢ × similarity_featureᵢ`, clamped to [0,1]**, higher = closer to characterised families. Inputs: MIBiG hit density (coverage/density of antiSMASH MIBiG alignments) and GCF-related similarity such as distance to nearest GCF — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- **Novelty: `N = Σ vⱼ × novelty_featureⱼ − penalties`, clamped to [0,1]**, higher = more distinct. Inputs: distance to GCF, **GCF confidence** (whether ≥1 member of the nearest GCF is a curated MIBiG cluster), resistance gene presence, and **edge proximity** — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- **Weights wᵢ and vⱼ are user-adjustable and their defaults are not stated anywhere on the project site**; penalty values and the normalisation of features are likewise undefined — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- GCF placement uses BiG-SLiCE against **BiG-FAM anchor GCFs**, retrieving nearest GCF and distance metrics; CARD RGI results become "optional caution / interest flags," and the site does not say whether they feed RS, N, or only the flags — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- Interpretive categories, with **no numeric thresholds published**: Novel (high N, low RS); Likely Novel (elevated N, moderate RS, manual review suggested); Uncertain (conflicting signals, fragmented or edge clusters); Known/Similar (high RS). Confidence flags raised for short contigs, partial clusters, ambiguous distances — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- The project site provides **no benchmarking or validation data** — [Source](https://project.iith.ac.in/sharmaglab/novelbgc/about)
- The preprint's own rationale is a critique of single-axis scoring: antiSMASH similarity, BiG-FAM GCF distance, and self-resistance-enzyme filters such as ARTS "each surface a different facet of evidence, yet their isolated use **systematically over-ranks rediscovery-prone BGCs and overlooks genuinely orphan clusters**" — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)
- The preprint also concedes that its reference resources (MIBiG and BiG-FAM) will tend to **overestimate novelty** for some clusters — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)
- Reported internal inconsistency worth noting: a cluster flagged as high-novelty ranked only 10th by N within its own genome, which the authors attribute to targeted mining — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)

**Composite additive score (Research Square preprint)**

- "Comparative genome mining prioritizes low-reference-similarity biosynthetic gene-cluster families in a *Streptomyces clavuligerus*-enriched panel" — **preprint, not peer reviewed** — [Source](https://www.researchsquare.com/article/rs-10556669/v1)
- Score = **(100 − best KnownClusterBlast similarity) + bonus for families lacking a MIBiG anchor + bonus for families containing multiple query BGCs + a capped genome count** — [Source](https://www.researchsquare.com/article/rs-10556669/v1)
- The authors **explicitly stress that the ≤30% similarity cutoff is not a validated predictor of chemical novelty** — [Source](https://www.researchsquare.com/article/rs-10556669/v1)

**BGC-QDR**

- "BGC-QDR: A Quantum-Assisted Framework for Biosynthetic Gene Cluster Discovery and Drug-Potential Ranking," **bioRxiv preprint 2026, not peer reviewed**. ORF calling → Pfam annotation → BGC classification → novelty assessment against MIBiG 4.0 using **domain-set Jaccard similarity**, then ranking via a variational quantum classifier — [Source](https://www.biorxiv.org/content/10.64898/2026.06.21.733574v1.full)

**Bioactivity prediction as a ranking component (peer-reviewed)**

- Beck C, Song Y, Shuster, Miharia, Walker AS, "Diversity and taxonomic distribution of bacterial biosynthetic gene clusters predicted to produce compounds with therapeutically relevant bioactivities," *Journal of Industrial Microbiology & Biotechnology* 50(1): kuad024, **published 31 Aug 2023** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Models: random forest, logistic regression, SVM trained on **PFAM domains, CDS motifs, smCOGs, monomer predictions, and resistance genes**; predictions averaged across the three classifiers with a 0.5 probability cutoff — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Accuracy: **up to 80% for antibacterial activity, 57% for antifungal activity**. Critically: "**Accuracy decreases for more novel BGCs**" — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- GCFs counted as "characterized" iff containing ≥1 MIBiG BGC; authors caveat that MIBiG does not cover all known natural products — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)

**Other pipelines flagging novelty**

- LoReMINE (long-read microbial genome mining, bioRxiv preprint) flags BGCs with no similarity to known MIBiG clusters to support experimental prioritisation — [Source](https://www.biorxiv.org/content/10.64898/2026.02.02.703231v1.full)
- A commercial service ranks candidates by a novelty score based on similarity to known clusters alongside safety and detectability criteria — no methodology published — [Source](https://live-biotherapeutic.creative-biolabs.com/biosynthetic-gene-cluster-bgc-mining-metabolite-prediction-service.htm)

### Inferences

- The field has converged, informally, on roughly the same ingredient list: (1) similarity to characterised references (MIBiG/KnownClusterBlast), (2) distance to a GCF in a large uncharacterised corpus (BiG-FAM), (3) whether that GCF has any characterised member, (4) a resistance/self-resistance signal as a drug-relevance proxy, and (5) **completeness/fragmentation penalties**. That convergence is a reasonable design template even though no individual implementation is validated.
- Component (5) is the one most often skipped and most likely to matter at the user's scale. On hundreds of draft bacterial genomes, contig-edge truncation is common, and a truncated BGC loses domains → loses feature-vector mass → appears *more distant* from every centroid. **Fragmentation manufactures false novelty, and the direction of the bias is always toward over-calling.** This should be a hard gate, not a soft penalty: report contig-edge status and BGC completeness alongside every distance, and consider excluding edge-truncated loci from the top of the ranking entirely. Note that the BiG-SLiCE survey itself discarded 35% of its BGCs (used 802,287 of 1,225,071) as fragmented — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Separating novelty from reference-similarity into **two scores rather than collapsing to one** (novelBGC's core idea) is sound and is the design I would recommend: they answer different questions and have different failure modes, and collapsing them hides the "far from MIBiG but close to a known GCF" case that matters most for the user's underrepresented organisms.
- The "accuracy decreases for more novel BGCs" result is a general law for this whole class of tool, not a quirk of one model: every predictor is trained on characterised chemistry, so **all of them degrade monotonically along the exact axis the user wants to rank**. A novelty score and a bioactivity/drug-relevance score are therefore **anti-correlated in reliability**, and the product of the two is less trustworthy than either. The UI should never multiply a novelty score by a predicted-bioactivity score and present the result as a single confidence.
- Absence of any isolation-validated score is the headline honest finding for this question. The user should not expect to find, and should not claim, a precedent for "this scoring scheme was shown to work."
- Because every published scheme leaves weights user-adjustable with no defaults, **any weights the user picks are an assertion, not an inherited standard**. The defensible move is to make weights explicit and visible in the output, and to ship a sensitivity check showing how the ranking changes under alternative weightings — if the top 20 loci are stable across reasonable weightings, that is a much stronger result than any single ranking.

### Gaps

- **No novelty score found, in any paper 2020–2026, that has been prospectively validated by isolating and characterising the compounds it prioritised.** I searched specifically for this and found none. This is a genuine absence in the literature, not a search failure, though I cannot prove a negative.
- novelBGC's actual default weights, penalty magnitudes, and feature normalisation are unpublished — the bioRxiv PDF was Flate-compressed and unreadable by the fetch tool, and the project site gives only the conceptual form. The real formula could not be obtained.
- No head-to-head benchmark of competing novelty scores against each other.
- I did not locate any novelty-scoring scheme published in a high-tier peer-reviewed venue (Nature family, *Nucleic Acids Research*) during 2020–2026; everything with an explicit formula was a preprint. This may reflect that the task is regarded as not yet rigorously solvable.

---

## Q4. What large-scale BGC surveys found

### Takeaway

Across the four major surveys (1.2M BGCs / 209k genomes; ~170k genomes + 47k MAGs; 110k RefSeq genomes; ~1.8M metagenomic BGCs), the consistent conclusion is that **the overwhelming majority of biosynthetic diversity is uncharacterised — ~96.6% of GCFs have no MIBiG relative, and only ~3% of encoded natural products have been experimentally characterised** — with a rarefaction estimate of >90,000 bacterial GCFs against MIBiG's 3,059 entries. The realistic base rate is that **"novel at GCF level" is the default condition of nearly every BGC in a new bacterial genome**, which is exactly why it carries so little prioritisation signal.

### Cited Findings

**BiG-SLiCE survey (GigaScience 2021)**

- **1,225,071 BGCs** predicted from **209,206 genomes and MAGs**; **802,287 (65%) non-fragmented** BGCs used to build GCF models — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- At T = 900: **29,955 GCFs**, of which **96.63% (~28,948) uncharacterised** (no MIBiG relative); 1,040 from MAG datasets only — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- 566,072 BGCs (46.2%) classed as "related to MIBiG BGCs" — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Authors argue the number of unrelated pathways is "**likely to be even bigger**," since the analysis only covers what antiSMASH detects — i.e. the uncharacterised figures are conservative — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)

**Gavriilidou et al. (Nature Microbiology 2022)**

- Gavriilidou A, Kautsar SA, Zaburannyi N, Krug D, Müller R, Medema MH, Ziemert N, "Compendium of specialized metabolite biosynthetic diversity encoded in bacterial genomes," *Nature Microbiology* **7: 726–735 (2022)**; author correction *Nat Microbiol* 7: 1324 (Aug 2022). Data on Zenodo DOI 10.5281/zenodo.6365726 — [Source](https://www.nature.com/articles/s41564-022-01110-2); [correction](https://www.nature.com/articles/s41564-022-01168-y)
- Scope: **~170,000 bacterial genomes and ~47,000 MAGs**, using a modified BiG-SLiCE plus a new algorithm, **clust-o-matic** — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- **Only ~3% of the natural products potentially encoded in bacterial genomes have been experimentally characterised** — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- Rarefaction analysis estimated **>90,000 GCFs present in bacterial genomes, most not yet sequenced** — [Source](https://academic.oup.com/jimb/article/50/1/kuad024/7257554) *(figure retrieved via Beck et al. 2023 citing Gavriilidou — see Gaps)*
- Biosynthetic diversity varies much less **within a genus** than across broader groupings, making genus a useful taxonomic level for comparison — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- ***Streptomyces* encodes by far the largest biosynthetic diversity**, with *Amycolatopsis*, *Kutzneria* and *Micromonospora* also encoding substantial chemical diversity — [Source](https://www.nature.com/articles/s41564-022-01110-2)
- Rarefaction identified both the highest-biosynthetic-potential known taxa and **multiple promising understudied producers** — [Source](https://www.nature.com/articles/s41564-022-01110-2)

**Beck et al. (JIMB 2023)**

- **110,246 RefSeq genomes**, **583,922 BGCs** (antiSMASH v5, RGI v5), GTDB taxonomy with GTDB-Tk v2; BGCs + MIBiG v3.1 clustered with BiG-SLiCE then regrouped at **L2-norm distance 0.4** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- *Streptomyces* had **5,358 predicted antibacterial GCFs without a MIBiG match** and 1,954 antieukaryotic GCFs; *Mycobacterium* 641 antibacterial; *Nocardia* 356 antitumour/antifungal — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Predicted antibacterial GCFs were only **1.5% of *Streptococcus* GCFs and 1.0% of *Bradyrhizobium* GCFs** — most BGCs in most taxa are not predicted to be antibacterial — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Authors' limitations: many genomes are incomplete drafts so BGCs can be fragmented or miscounted; some genera represented by only one or two genomes; the numbers are "estimates of biosynthetic capacity, not exact counts" — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)

**BGC Atlas**

- v1 (*Nucleic Acids Research* 2025, 53: D618–D624): **~1.8 million BGCs from >35,000 MGnify metagenome datasets**; RiPPs the most common compound class; most GCFs show strong environmental specificity — [Source](https://academic.oup.com/nar/article-pdf/53/D1/D618/60197927/gkae953.pdf)
- v2 (**bioRxiv preprint 2026, not peer reviewed**): 1,854,079 BGCs across 31,316 metagenome assemblies organised into 18,566 GCFs, with taxonomic and environmental context — [Source](https://www.biorxiv.org/content/10.64898/2026.09.14.751540v2.full)
- The public BGC Atlas site currently lists **16.1 million BGCs in 629,872 families** — a figure that does not reconcile with the v2 preprint's numbers and should be checked before citation — [Source](https://bgc-atlas.cs.uni-tuebingen.de/)

**Observed base rates in individual new datasets**

- A 2026 peatland meta-omics study found **only ~2.9% of its BGCs grouped into existing BGC Atlas families; 7,917 (97.1%) did not group with any BGC-Atlas family** — [Source](https://www.nature.com/articles/s41467-026-78121-8)
- In a three-genome marine isolate study: of **115 non-redundant BGCs**, the conservative (70% similarity) network gave **100 singletons**; only **5 BGCs had ≥50% gene similarity to MIBiG clusters**, and only 5 could be annotated with a known function. At a 30% cutoff, 14 BGCs grouped with MIBiG clusters and most still remained singletons — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- Typical BGC density benchmark cited in that study: **~3.14 BGCs per genome** (18,043 BGCs across 5,743 genomes), versus 5–13 per genome in their marine isolates — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)

### Inferences

- **The realistic base rate for "novel at GCF level" in a new bacterial genome is somewhere between ~50% and >95%, depending almost entirely on the clustering threshold and the reference corpus chosen** — 96.6% against MIBiG at T=900 (BiG-SLiCE), 97.1% against BGC Atlas (peatland), ~87% singletons at a 70% BiG-SCAPE cutoff (marine isolates), but 53.8% when "related to MIBiG" is defined leniently. That 2× spread across studies, driven by methodological choice rather than biology, is itself the key finding: **the novelty rate is a property of the threshold, not of the genome.** Any claim of the form "N% of this genome's BGCs are novel" is therefore nearly meaningless without the exact reference corpus and cutoff attached.
- Because the base rate is so close to 1, novelty-at-GCF-level has **almost no information content as a ranking signal across the user's hundreds of genomes**. If 95% of loci are "novel," novelty does not discriminate. The useful signal must come from *relative* position (percentile within taxon and class), from *corroborating* axes (completeness, GCF population, environmental distribution, resistance markers), and from *drug-relevance* rather than novelty per se.
- MIBiG's 3,059 entries against a >90,000 GCF estimate gives ~3.4% coverage, independently consistent with Gavriilidou's ~3% characterised figure. These two numbers are likely not independent measurements of the same quantity, but their agreement makes "~3%" a reasonably robust order-of-magnitude anchor.
- The 35% fragmentation discard rate in the BiG-SLiCE survey is a strong prior for what the user should expect on draft genomes, and reinforces that completeness filtering is not optional.
- BGC Atlas's environmental-specificity finding offers a genuinely orthogonal and underused signal: **GCF environmental distribution**. A GCF seen only in coral-associated metagenomes is a different prospect from one seen across soil, gut and marine — and this is independent of distance-to-MIBiG.

### Gaps

- The **>90,000 GCF rarefaction estimate and the "~3%" figure were retrieved via secondary citation** (Beck et al. 2023 and search summaries), because nature.com redirected to an auth endpoint and the bioRxiv preprint returned HTTP 429 on two attempts. These numbers are widely repeated and consistently attributed, but the **derivation of the >90,000 figure (extrapolation model, confidence interval, sensitivity to clustering threshold) was not verified against the primary text.** Flag as widely-repeated-but-unverified-here; the rarefaction extrapolation in particular is likely to be sensitive to the clust-o-matic cutoff, and no confidence interval was found.
- The clust-o-matic distance threshold used by Gavriilidou et al. was not retrieved from the primary source.
- Whether bacterial BGC diversity is **saturating** with additional genome sequencing was not directly answerable from retrieved sources — the "most not yet sequenced" phrasing implies strongly non-saturating, but I did not see the rarefaction curve or its asymptote.
- The BGC Atlas website total (16.1M BGCs / 629,872 families) versus v2 preprint (1.85M / 18,566) could not be reconciled.

---

## Q5. Underexplored taxa — marine, coral-associated, symbiont bacteria

### Takeaway

**The claim that marine/coral/symbiont bacteria are enriched for novel BGCs relative to soil Actinobacteria is widely asserted and, as far as I can find, not demonstrated by any method- and sampling-matched comparison.** What the literature does support is narrower and weaker: individual marine-host-associated genomes yield high singleton rates (~87% in one study) and above-average BGC counts per genome, and the one large survey that ranked taxa *per genome* found *Streptomyces* ranks only 36th — but that survey's leaders were rare actinomycetes and soil/plant-associated Proteobacteria, not marine symbionts.

### Cited Findings

**The per-genome ranking that undercuts Streptomyces (peer-reviewed, large-scale)**

- Per genome, *Streptomyces* ranked only **36th for novel antibacterial BGCs and 46th for novel antieukaryotic BGCs**. Rare actinomycetes — ***Polymorphospora*, *Desertactinospora*, *Herbidospora*** — ranked higher — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Per genome, *Streptomyces* averages ~3 known antibiotic and ~2 known antieukaryotic BGCs; ***Pseudomonas E* averages ~4 novel antibiotic BGCs per genome and *Bradyrhizobium* ~5** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Authors recommend prioritising **rare actinomycetes and non-actinomycetes** (*Polymorphospora*, *Desertactinospora*, *Herbidospora*, *Pseudomonas E*, *Burkholderia*, *Bradyrhizobium*, *Bacillus A*) as having "lower risk of rediscovering known compounds," and suggest developing isolation methods favouring these over *Streptomyces* — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Note these are **terrestrial/plant-associated and rare-actinomycete taxa, not marine symbionts** — the study does not identify marine or coral-associated taxa as top-ranked — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)

**Coral-associated bacteria**

- A survey of **74 cultured coral-associated bacterial genomes found >400 BGCs**, linked by the authors to antioxidant, antimicrobial and cytotoxic metabolites, plus host-colonisation features not previously described for coral–bacterium symbioses. The authors frame these as **targets for screening coral probiotics**, not as validated novel chemistry — [Source](https://journals.asm.org/doi/pdf/10.1128/msystems.01249-20)

**Coralline-algae-associated marine bacteria (quantitative, 2025)**

- "Genomic potential of crustose coralline algae-associated bacteria for the biosynthesis of novel antimicrobials," *Microbial Genomics* 11(7): 001456, **published 25 July 2025** (DOI 10.1099/mgen.0.001456) — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- Three genomes from 14 isolates screened (*Pseudovibrio denitrificans* CCAH7, *Pseudoalteromonas elyakovii* CCAH11, *Rossellomorea marisflavi* CCAH4); 130 putative BGCs predicted, **115 non-redundant**; **no BGC shared between the three genomes** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- **100 singletons** at the conservative 70% BiG-SCAPE cutoff; only **5 BGCs with ≥50% gene similarity to MIBiG** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- Internal inconsistency in the paper itself: the Discussion says "97 singleton BGCs," conflicting with the Results' 100 — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- Tools: antiSMASH v7.0.0, DeepBGC v0.1.29, GECCO v0.9.10; BiG-SCAPE v1.1.9 with **MIBiG 2.1** (two major versions behind current) at 70% and 30% cutoffs — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- **The paper contains no comparison with soil Actinobacteria or other environments** — the only soil reference is the historical vancomycin example in the Introduction — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)

**Sponges and octocorals**

- "Novel Gene Clusters for Secondary Metabolite Synthesis in Mesophotic Sponge-Associated Bacteria," *Microbial Biotechnology* (2025): RiPP clusters grouped into **61 GCFs plus 247 singletons**; some matched known clusters (e.g. strobilurin A), others may encode cryptic compounds — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC11832590/)
- "Marine Sponge and Octocoral-Associated Bacteria Show Versatile Secondary Metabolite Biosynthesis Potential and Antimicrobial Activities against Human Pathogens," *Marine Drugs* 21(1):34 (2023): 70 marine isolates, BGCs grouped into GCFs with BiG-SCAPE at ≥70% similarity; includes a coral-associated *Halomonas* strain — [Source](https://dx.doi.org/10.3390/md21010034)
- "Comparative Metagenomic Analysis of Biosynthetic Diversity across Sponge Microbiomes Highlights Metabolic Novelty, Conservation, and Diversification," *mSystems* (2022) — identified as directly relevant but **could not be retrieved (HTTP 403)** — [Source](https://journals.asm.org/doi/full/10.1128/msystems.00357-22)

**The confounder**

- Genome sampling is strongly biased by clinical and industrial interest, not biosynthetic richness: *Staphylococcus* 7,228 genomes vs *Streptomyces* 1,186 in a 110k-genome RefSeq survey — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- Within *Streptomyces*, 16S identity does not correlate with BGC content — so taxon membership is itself a poor predictor — [Source](https://www.researchgate.net/publication/335939765_Taxonomic_and_Metabolic_Incongruence_in_the_Ancient_Genus_Streptomyces)

### Inferences

- **The coral/marine enrichment claim is circular as usually deployed.** Novelty is operationalised as distance from MIBiG; MIBiG is built overwhelmingly from *Streptomyces* and other well-studied terrestrial taxa; therefore any understudied lineage *must* score as more novel. The observation "coral symbionts have more novel BGCs" is, under this methodology, a restatement of "coral symbionts are underrepresented in MIBiG." It is not independent evidence about chemistry. **This is the single most important caveat for the user's framing**, since coral symbionts are among their data sources.
- To break the circularity you would need either (a) MS/bioactivity data (which the user does not have), or (b) a distance measured against a reference corpus that is *not* curation-biased — i.e. BiG-FAM or BGC Atlas, which contain the uncharacterised mass. A coral locus that is far from MIBiG *and* far from 1.8M metagenomic BGCs in BGC Atlas is a much stronger candidate than one far from MIBiG alone, and this comparison is available to the user without any wet-lab data.
- The one large-scale per-genome ranking available (Beck et al.) **does not support marine symbionts specifically** — its winners were rare actinomycetes and soil/rhizosphere Proteobacteria. The user should not assume coral-derived loci will outrank their other data sources on any defensible metric; if anything the published per-genome evidence points elsewhere. If the user has non-marine isolates in their collection, those should compete on equal terms.
- The marine studies' high BGC-per-genome counts (5–13 vs ~3.14 baseline) are from a 3-genome sample and are confounded by genome size and assembly quality; this is suggestive at best and should not be cited as an enrichment result.
- The *Microbial Genomics* 2025 study using **MIBiG 2.1** when 4.0 was available illustrates a systematic inflation mechanism in this literature: novelty rates reported against older MIBiG releases are mechanically higher. The user should record the exact MIBiG version with every score, and should expect their own novelty rates to *fall* on each MIBiG update — which is a useful honesty signal to surface.

### Gaps

- **I found no study that compares novel-BGC rates between marine/coral/symbiont bacteria and soil Actinobacteria using matched methods, matched reference database version, matched clustering threshold, and sampling-bias correction.** This appears to be a genuine gap in the literature, and it means the enrichment claim — very commonly asserted in introductions and grant framing — is substantially **unevidenced**.
- The *mSystems* 2022 sponge-microbiome comparative metagenomics paper, which is the most likely candidate to contain such a comparison, could not be retrieved (403).
- No quantitative figure found for what fraction of coral-symbiont BGCs are novel at GCF level in a large, well-powered sample. Existing numbers come from 3–74 genome studies.

---

## Q6. The dereplication framing — what can honestly be claimed from sequence alone

### Takeaway

With no MS and no bioactivity data, the strongest defensible statement about a locus is a **negative, reference-relative, version-stamped one**: "this locus encodes a predicted BGC of class X whose domain content places it at distance D from the nearest characterised family in MIBiG 4.0, and it is therefore *not matched* to any currently characterised cluster." Everything beyond that — that the product is new, that it is bioactive, that it is drug-relevant, that it is even produced — is unsupported by sequence. The specific overstatements the literature has been criticised for are: treating absence of a reference match as presence of novel chemistry, treating "silent/cryptic" as a property of the cluster rather than of the detection conditions, and prioritising by phylogeny or single-axis distance in ways shown to discard the best producers.

### Cited Findings

**What sequence alone cannot establish**

- Oyedele & Walker's central result — gene content "may not be that predictive of its product structure" (|ρ| 0.19–0.47) — is the direct empirical basis for refusing to infer chemistry from distance — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)
- The BiG-SLiCE authors nowhere translate distance ranges into chemical difference, and warn "care should be taken not to accept the numbers at face value" — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777)
- Bioactivity predictors reach only ~80% (antibacterial) and 57% (antifungal) accuracy, and **accuracy decreases for more novel BGCs** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)
- "Characterized" GCF status is an imperfect proxy: MIBiG does not cover all known natural products, so some "uncharacterized" GCFs probably encode already-known compounds — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC10548851/)

**Exemplary honest framing from a published study (a template the user can copy)**

- The *Microbial Genomics* 2025 marine study hedges every novelty claim: it "hypothesizes" rather than concludes that antimicrobial activity results from undescribed BGCs; states singletons "**could be prediction artefacts**"; notes that BGC prediction "is based on similarity to other known BGCs" and that the identified BGCs have "little representation" in the reference database; and describes singletons as "**promising candidates**" and "targets," **not as confirmed novel antimicrobials** — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)
- That study also records a genotype–phenotype failure: *R. marisflavi* did not inhibit *E. coli* despite carrying the relevant genes — a concrete demonstration that gene presence ≠ product ≠ activity — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12452183/)

**Documented criticisms of prioritisation practice**

- **Single-axis prioritisation over-ranks rediscovery-prone BGCs.** antiSMASH similarity, BiG-FAM GCF distance, and self-resistance-enzyme filters such as ARTS "each surface a different facet of evidence, yet their isolated use systematically over-ranks rediscovery-prone BGCs and overlooks genuinely orphan clusters" — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)
- **Reference databases inflate novelty.** The same preprint concedes MIBiG and BiG-FAM "will tend to overestimate novelty for some clusters" — [Source](https://www.biorxiv.org/content/10.64898/2026.06.15.732227v1.full.pdf)
- **Phylogeny-based strain prioritisation can backfire.** Case study on *Streptomyces lunaelactis* (*Biomolecules* 10(7):1027, 2020): **only 18 of the 37 BGCs of the type strain were detected by mining that strain alone**, and prioritising by genome mining and phylogeny "would have prevented the exploitation of the best naturally engineered producers" of specific bagremycin forms — [Source](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7408125/)
- **Cutoffs are not validated novelty predictors.** A composite-score preprint states plainly that its ≤30% similarity cutoff "is not a validated predictor of chemical novelty" — [Source](https://www.researchsquare.com/article/rs-10556669/v1)
- **Detection is bounded by known chemistry.** Most antiSMASH rules derive from MIBiG-type knowledge, so detected BGCs are related, "albeit distantly," to at least one MIBiG BGC — [Source](https://academic.oup.com/gigascience/article/10/1/giaa154/6092777); and small BGCs "harboring only a few genes, are frequently overlooked as they usually do not pass hard-coded thresholds," with tryptorubin (1.2 kb) as the worked example — [Source](https://www.beilstein-journals.org/bjoc/articles/18/178)
- **"Silent" is a detection-limit artefact, not a cluster property.** Silent BGCs are defined as a subset of cryptic BGCs "in which low or absent expression results in the production of a very small amount of the corresponding natural product that cannot be detected" — i.e. the label depends entirely on assay conditions and detection limits — [Source](https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2026.1944089/full)
- **Activation claims are overstated.** A 2026 review notes that adding chemical elicitors "in some cases... results in the discovery of new structural analogues rather than genuine activation of a silent BGC" — [Source](https://www.sciencedirect.com/science/article/abs/pii/S0734975026000765)
- **Database errors propagate into claims.** Oyedele & Walker found MIBiG misannotation (BGC0002426), truncated entries (BGC0002608), and antiSMASH splitting one real cluster into two (BGC0002078/9); they note errors and omissions in MIBiG and NPAtlas affect benchmark results — [Source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12701797/)

### Inferences

**The strongest defensible statement from sequence alone.** I would phrase it, for a single locus, as:

> "antiSMASH predicts a BGC of class *X* at this locus. Its biosynthetic-domain composition places it at BiG-SLiCE 2.0 distance *D* from the nearest gene cluster family centroid derived from MIBiG 4.0 (release date stamped), which is the *p*th percentile of distances among loci of the same class from the same genus in this dataset. The nearest characterised family is *F*, encoding *compound C*. **No characterised cluster in MIBiG 4.0 matches this locus.** The BGC is [complete / contig-edge-truncated], at *n*% estimated completeness."

Everything in that statement is checkable. What it deliberately does *not* say: that the product is novel; that the product differs from *C*; that any product is made; that it has activity.

- **The permissible inference is about the reference database, not about the molecule.** "Not matched to anything characterised" is a statement about MIBiG. "Novel chemistry" is a statement about the world. The measured ρ ≈ −0.19 is the quantitative reason these cannot be substituted for one another, and it is the one number that should govern the tone of the entire UI.
- The honest reframing for the user's product: the pipeline is a **dereplication / triage tool, not a novelty detector**. Its genuine value is the *negative* — confidently removing loci that *do* match characterised clusters, which is the direction in which the metrics are most trustworthy (a close match in domain space is much more reliable evidence of relatedness than a distant one is of unrelatedness). A score that is honest about being a **"not-already-known" filter** rather than a **"likely-novel" ranker** is both more defensible and more useful at the user's scale of hundreds of genomes.
- A directional asymmetry worth building in: **false "known" calls are rarer and cheaper than false "novel" calls.** Fragmentation, truncation, missing tailoring-domain HMMs, and underrepresented taxa all push distance *up*. There is no comparable mechanism pushing it systematically *down* except lenient thresholds lumping feature-poor BGCs. So the score's errors are biased toward over-calling novelty, and the UI should state this.
- Three honesty mechanisms that cost little and are well-supported by the sources: (1) **version-stamp everything** (MIBiG release, antiSMASH version, BiG-SLiCE version) and warn that novelty rates fall on each MIBiG update; (2) **show the distance to the 2nd/3rd-nearest centroid** so the user can see whether the assignment was decisive, given BiG-SLiCE's 0.09 silhouette; (3) **gate on completeness** and never let a contig-edge locus reach the top of a ranking.
- The *S. lunaelactis* result (18 of 37 BGCs recovered from the type strain alone) is a warning specifically relevant to a hundreds-of-genomes survey: **per-strain mining substantially undercounts**, so absence of a BGC in the user's data is weak evidence of absence in the lineage, and a locus's apparent uniqueness within the collection may be a sampling artefact.
- Given no MS, the most valuable additions to the score are not better distance metrics but **orthogonal evidence axes**: self-resistance genes (ARTS-style) as a drug-relevance proxy, GCF population and environmental breadth from BGC Atlas, BGC completeness, and taxonomic percentile. Each is weak alone; their conjunction is far more defensible than any single refined distance.

### Gaps

- **I found no dedicated sceptical review or opinion piece attacking genome-mining novelty claims head-on.** Two targeted searches returned only promotional reviews with criticism embedded as caveats, plus the *S. lunaelactis* case study and the novelBGC preprint's framing. The sceptical literature in this field appears to exist mainly as caveats inside tool papers rather than as standalone critique — which is itself a meaningful finding about the field's self-assessment, and means the user will not find an authority to cite for scepticism; they will have to assemble it from caveats, as above.
- No published study quantifies the **rate at which sequence-predicted novel BGCs turn out to encode known compounds** once isolated. This is the single number that would calibrate an honest novelty score, and it does not appear to exist.
- No published guidance found on confidence intervals or uncertainty quantification for BGC novelty claims.
- I could not retrieve the Scherlach & Hertweck 2021 *Nature Communications* review ("Mining and unearthing hidden biosynthetic potential"), identified as a likely source of balanced critical framing — [Source](https://www.nature.com/articles/s41467-021-24133-5.pdf)

---

## Cross-cutting summary for the engineer

Condensed design implications, each traceable to findings above:

1. **Do not rank on BiG-SLiCE distance as a continuous score.** ρ = −0.19 against product Tanimoto (~4% of variance). Use 2–3 coarse bins at most.
2. **Add KnownClusterBlast similarity as a second axis** — ρ = 0.47, the best measured, and antiSMASH already computes it. BiG-SCAPE at cutoff 0.5 (ρ = 0.40) is the next best if affordable.
3. **Normalise within BGC class and within genus.** Feature richness differs systematically by class; genus is the validated comparison unit (Gavriilidou).
4. **Use two references, not one.** Far-from-MIBiG is near-universal (~96.6%) and uninformative. Far-from-MIBiG *and* far-from-BiG-FAM/BGC-Atlas is the informative quadrant.
5. **Gate hard on completeness and contig-edge status.** Truncation manufactures false novelty; the BiG-SLiCE survey discarded 35% of BGCs as fragmented.
6. **Keep novelty and drug-relevance as separate scores** and never multiply them: bioactivity-prediction accuracy degrades on exactly the novel BGCs novelty scoring promotes.
7. **Version-stamp everything** and warn that novelty scores fall with each MIBiG release.
8. **Expose assignment stability** (2nd/3rd nearest centroid distance) — BiG-SLiCE silhouette is 0.09.
9. **Frame the output as dereplication** ("not matched to anything characterised") rather than novelty prediction. The metric is reliable in the "close match" direction and unreliable in the "distant" direction.
10. **Treat the coral-symbiont novelty expectation as circular** until corroborated against a non-curation-biased corpus. No matched-methods comparison showing marine/symbiont enrichment over soil Actinobacteria was found.
11. **The 0.4 threshold is an inherited citation convention**, traceable to Gavriilidou et al. 2022 and propagated by Beck et al. 2023 and BGC Atlas — not a chemistry-calibrated value. Do not present it as meaningful in chemical terms.
