# Resistance-gene / target-directed prioritisation of bacterial BGCs (ARTS 2.0 and relatives)

Scope note: researched 2026-11-26. Primary sources are the ARTS 2.0 paper (NAR 2020), ARTS-DB (NAR 2022), the ARTS GitHub/Docker distribution, the ARTS web help pages, the ARTS pipeline source code, FunARTS (NAR 2023), and the target-directed genome mining (TDGM) review literature. Where a number is not in a source I have marked it as a gap rather than estimating it.

---

## Q1. What is ARTS, what version is current, and is there an ARTS 3?

### Takeaway
ARTS 2.0 (Mungan et al., *Nucleic Acids Research*, 2020) is still the last peer-reviewed release; the only thing resembling "ARTS 3" is an unpublished Python 3 beta Docker image tagged `3.0.b2` that has not been updated in roughly three years. The lineage has instead branched sideways into ARTS-DB (precomputed results) and FunARTS (fungi), not forward into a v3 paper.

### Cited Findings
- ARTS 2.0: Mungan, Alanjary, Blin, Weber, Medema, Ziemert, "ARTS 2.0: feature updates and expansion of the Antibiotic Resistant Target Seeker for comparative genome mining", *Nucleic Acids Research* 2020, doi:10.1093/nar/gkaa374 — [PubMed 32427317](https://pubmed.ncbi.nlm.nih.gov/32427317/); [full text PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- The original ARTS was published in 2017; ARTS 2.0 added "automated target directed genome mining in all bacterial taxa as well as metagenomic data" and comparison of similar BGCs across genomes — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- ARTS-DB: Mungan, Blin, Ziemert, "ARTS-DB: a database for antibiotic resistant targets", *NAR* database issue 2022, doi:10.1093/nar/gkab940 — [PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)
- FunARTS (fungal sibling): *NAR* Web Server issue, published 19 May 2023, 51(W1):W191–W197, doi:10.1093/nar/gkad386 — [PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- The Docker distribution is labelled "Antibiotic Resistant Target Seeker (ARTS) – Python3 Beta Version"; the only published tag is `3.0.b2` (`docker pull ziemertlab/arts-beta:3.0.b2`), image size ~6.5 GB, last updated approximately three years ago — [Docker Hub ziemertlab/arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta)
- The Docker page itself never uses the name "ARTS 3"; its citation section still cites ARTS 2.0 — [Docker Hub ziemertlab/arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta)
- The older `ziemertlab/arts` image is explicitly marked outdated (last updated 2017, instructions pointing at Bitbucket) — [Docker Hub ziemertlab/arts](https://hub.docker.com/r/ziemertlab/arts)
- The current ARTS-DB site describes itself as "an online repository of precomputed results of Antibiotic Resistant Target Seeker (ARTS) and the Fungal bioActive compound Resistant Target Seeker (FunARTS)", with bacterial data from antiSMASH-DB v4 (>35,000 genomes) and fungal data from NCBI GenBank Release 267 (>6,400 genomes) — [arts-db.cs.uni-tuebingen.de](https://arts-db.cs.uni-tuebingen.de/)
- antiSMASH 8.0 (*NAR* 2025, 53(W1):W32) raised detectable cluster types from 81 to 101 and added a terpene module, MITE-based comparison and new NRPS/PKS domains; it mentions ARTS only as a separate tool in the surrounding ecosystem and introduced **no** built-in resistance-gene annotation module — [antiSMASH 8.0, NAR 2025](https://academic.oup.com/nar/article/53/W1/W32/8119805); [PMC12230676](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12230676/)

### Inferences
- Searching "ARTS 3" on the open web is actively misleading: the top hits are the unrelated Atmospheric Radiative Transfer Simulator (ARTS 2.6/3) and the USAF Advanced Radar Threat System ARTS-V3. Any pipeline documentation should pin the Ziemert-lab tool by its Docker tag or DOI, not by the string "ARTS 3".
- The tool is effectively in maintenance: a Python-3 port exists but was never written up, and the lab's visible effort between 2022 and 2026 went into ARTS-DB and FunARTS. For a pipeline builder this means stability (the interface will not churn) but also that nothing in ARTS has been retuned for antiSMASH 7/8 output.
- Because antiSMASH 8 ships no resistance-gene module, resistance evidence genuinely has to come from a bolt-on tool; it is not something antiSMASH 8 already gives you under another name.

### Gaps
- I could not retrieve the preprint "Self-Resistance as a Functional Beacon" ([preprints.org 202607.1552](https://www.preprints.org/manuscript/202607.1552), 403 Forbidden), which search snippets indicate is a 2026 non-peer-reviewed review of exactly this area. Worth a manual look.
- No changelog exists for what `3.0.b2` changed relative to 2.0 beyond the Python 3 port.

---

## Q2. What biological signal does ARTS actually detect? The four criteria and how each is computed

### Takeaway
ARTS detects **evolutionary anomalies in housekeeping genes**, not chemistry: a core/essential gene that is duplicated relative to its phylum's baseline, and/or sits inside an antiSMASH BGC, and/or has a gene tree incongruent with the species tree, and/or matches a known-resistance HMM. These are combined as a count of satisfied criteria (D/B/P/R), not a weighted score.

### Cited Findings
- Core/housekeeping genes are identified with **TIGRFAM** models against a phylum-level reference set — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- **Duplication (D):** each core-gene model carries a duplication threshold derived from its frequency in the reference set — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560). In the fungal sibling the mechanism is spelled out as: compute median and standard deviation of ortholog counts per core gene across the reference set, compare the query genome's count against those; the exact cutoff multiplier is not published — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- **BGC proximity (B):** core and known-resistance genes are tested for location inside antiSMASH-predicted BGCs — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560). In source code this is a pure coordinate overlap on the same scaffold: `if gene[2]==bgc[2] and not ((int(gene[4]) < int(bgc[3])) or (int(bgc[4]) < int(gene[3])))` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- **Phylogeny / HGT (P):** horizontal transfer is inferred by comparing per-gene trees with the species tree. The implementation chain is visible in the dependency list and outputs: MAFFT/MUSCLE alignment → TrimAl → RAxML (`raxmlHPC-SSE3`) / FastTree per core gene, ASTRAL for the species (MLST) tree, and **Ranger-DTL** (`ranger-dtl-U`) for duplication–transfer–loss reconciliation, writing `dtlresults.json` — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS); [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- **Known resistance models (R):** screened via an HMM file, exposed on the CLI as `-khmms/--knownhmms` with the shipped file named `knownresistance.hmm`; the ARTS 2.0 paper does **not** state how these models were built or which database they derive from — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS); [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- A fifth, optional signal: a **Domains of Unknown Function (DUF)** Pfam search, shipped as `dufmodels.hmm`, intended to "highlight unknown reactions in BGCs" — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS); [ARTS help](https://arts.ziemertlab.com/help)
- On the web server, **BGC proximity and duplication always run**; phylogeny, resistance models, the Pfam DUF search and run-saving are individually toggleable — [ARTS help](https://arts.ziemertlab.com/help)
- Default HMMER threshold is the model-specific **trusted cutoff (TC)**; GA/NC or a global bitscore can be substituted via `-t` — [ARTS help](https://arts.ziemertlab.com/help); [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- **There is no scoring formula or criterion weighting.** The paper reports criteria as counts ("Criteria hits (>2, >3)") and prioritisation relies on combining hit counts plus user inspection — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560). FunARTS likewise reports no ranking formula and instead advises prioritising by BGC proximity first, then checking whether the in-BGC core gene is also duplicated — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- For **metagenome** reference sets, duplication and phylogeny are omitted and core genes come from the Database of Essential Genes (DEG); ~85% of ARTS core genes had a DEG match — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)

### Inferences
- The ranking a user sees is essentially `count(criteria satisfied) ∈ {0..4}`, so the "score" has four meaningful levels and enormous ties. Any downstream pipeline will have to impose its own tie-breaking (e.g. by model bitscore, by how extreme the duplication is relative to the reference SD, or by which criteria fired) rather than relying on an ARTS-supplied rank.
- Criteria are not independent of each other in practice: duplication is a precondition for an informative gene tree, and a horizontally acquired copy is also a duplicate. Treating "3 of 4 criteria" as three independent pieces of evidence overstates the support.
- B (BGC proximity) is the only criterion that depends on antiSMASH at all, and only through cluster coordinates. D, P and R are computed on the whole genome and are blind to what the BGC encodes.

### Gaps
- The provenance of `knownresistance.hmm` (whether it derives from Resfams, CARD, ARO, or hand-curated models) is not stated in any source I could retrieve. This matters if you want to avoid double-counting evidence with an independent CARD/AMRFinderPlus scan.
- The exact duplication cutoff (how many SDs above reference median) is unpublished for both ARTS and FunARTS.

---

## Q3. Inputs — genome FASTA, GenBank, or antiSMASH output? CLI or web only?

### Takeaway
There is a genuine, GPLv3, locally installable command-line pipeline (`artspipeline1.py`), plus Docker and conda routes; the **CLI accepts a GenBank file or an existing antiSMASH JSON result**, while FASTA input is a web-server convenience that is simply routed through antiSMASH first. Running on precomputed antiSMASH output is explicitly supported.

### Cited Findings
- CLI invocation is `python artspipeline1.py [options] input refdir`, where `input` is documented as "GenBank file to start the query" and `refdir` is the precomputed reference directory — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- The README's worked examples include running on **existing antiSMASH results supplied as a `.json` file**, and multi-genome runs as a comma-separated list of GenBank paths with no spaces — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS); [Docker Hub arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta)
- FASTA is **not** listed as a CLI input — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- On the web server, by contrast: you may upload a file without antiSMASH annotation (a minimal antiSMASH search then runs automatically), supply a **job ID from the public antiSMASH server**, upload a finished antiSMASH file, or enter an **NCBI accession**. FASTA files "are parsed through antiSMASH"; nucleotide data is required because the phylogeny step uses codon alignments; multi-record FASTA is "processed as separate scaffolds" — [ARTS help](https://arts.ziemertlab.com/help)
- New-job GenBank files need gene/CDS records; submissions to an existing job need antiSMASH "cluster" annotations — [ARTS help](https://arts.ziemertlab.com/help)
- Web uploads are capped at 100 MB total, multiple inputs allowed — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- `-ras/--runantismash` makes ARTS run antiSMASH itself; `-asp/--antismashpath` points at the executable. The manual install instructions specify **antiSMASH 6.0.1 or later**; the Docker page refers to "antiSMASH 6 result .json files" — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS); [Docker Hub arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta)
- Full CLI flag set: `-hmms/--hmmdblist`, `-khmms/--knownhmms`, `-duf/--dufhmms`, `-cchmms/--custcorehmms`, `-chmms/--customhmms`, `-rhmm/--rnahmmdb`, `-t/--thresh`, `-td/--tempdir`, `-rd/--resultdir`, `-ast/--astral`, `-cpu/--multicpu`, `-opt/--options` (`phyl,kres,duf,expert`; default `phyl,kres,duf`), `-org/--orgname`, `-pbt/--prebuilttrees`, `-ras/--runantismash`, `-asp/--antismashpath`, `-bcp/--bigscapepath`, `-rbsc/--runbigscape` — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- Docker quick start: download `docker_run_arts.py` from `https://arts.ziemertlab.com/static/docker_run/docker_run_arts.py`, then `python docker_run_arts.py [input] [resultdir] [-optional_arguments]`; `-refdir` defaults to `~/actinobacteria/` — [Docker Hub arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta)
- Licence is GPLv3; support at arts-support@ziemertlab.com; repos are `github.com/ZiemertLab/ARTS` (pipeline) and `github.com/ZiemertLab/ARTSwebapp` (server) — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- `-pbt/--prebuilttrees` lets you supply a directory of prebuilt trees — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)

### Inferences
- For a hundreds-of-genomes pipeline that already runs antiSMASH 8, the natural integration is: feed ARTS the **antiSMASH region GenBank files or the antiSMASH JSON**, and never let ARTS invoke its own antiSMASH. That avoids a second, older (v6-era) antiSMASH run and keeps region coordinates identical between the two tools — which is what makes the join possible at all.
- Risk flag: ARTS was written against antiSMASH 6 JSON. antiSMASH 8 JSON schema has moved on. If the JSON path breaks, the safe fallback is to pass the **full-genome GenBank** and let ARTS run its bundled antiSMASH — at the cost of coordinate drift between ARTS's internal regions and your antiSMASH 8 regions. This should be tested early; it is the single biggest integration risk.
- `-pbt` (prebuilt trees) is the main lever for making hundreds of genomes tractable, since the phylogeny step is the expensive one.

### Gaps
- No source confirms whether `3.0.b2` accepts antiSMASH 7 or 8 JSON. Untested.

---

## Q4. Outputs — formats, keying, and machine-readability

### Takeaway
ARTS writes **paired JSON and TSV tables** to `<resultdir>/tables/` — `coretable`, `duptable`, `bgctable`, `knownhits` (plus `dufhits.json`, JSON only) — so another program can parse it without using ARTS as a library. The critical caveat for joining: hits are **not keyed by locus tag**. They are keyed by a sequence ID parsed out of a pipe-delimited FASTA header plus scaffold/start/end coordinates, and clusters are labelled with ARTS's own internal `cluster-<n>` string.

### Cited Findings
- Files written to `<tdir>/tables/`: `knownhits.json` + `knownhits.tsv`, `dufhits.json` (JSON only, no TSV), `duptable.json` + `duptable.tsv`, `bgctable.json` + `bgctable.tsv`, `coretable.json` + `coretable.tsv` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- Other outputs in the result dir: `arts-query.log`, `locus_to_region.pickle`, `coregenes/genematrix.txt` plus per-gene `coregenes/*.fna`, `trees/<gene>.tree`, `trees/RNA_16S_rRNA.tree`, `trees/SpeciesMLST.tree`, `dtlresults.json`, `astral.log`, `allmlst_cat.nwk`, `alltrees.zip`, `aligned_core_genes.zip`, `aslog.txt`, and an `antismash/` folder if antiSMASH was run. Multi-input runs add `combined.log`, `all_paths`, and `antismash_bigscape_result` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- Directory layout: `<tdir>/{coregenes, alignedcore, trimmedcore, raxml, trees, tables, antismash}`; in multi-input mode each organism gets `main_dir/<resultdir basename>_<n>` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- **Keying:** hit IDs are taken from the FASTA header as `seqid = x[0].split("|")[-1]` — i.e. the text after the last pipe. Coordinates come from `|source|` and `|loc|` fields in the same header, split on `_`. The core-gene key is the **HMM model name** — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- **Cluster IDs are internal**: clusters are labelled `"cluster-%s" % bgc[0]`, numbered by ARTS's own `parsegbk.convertgenes` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- The code does **not** use locus tags as identifiers; the only trace of them is a `locus_to_region.pickle` mapping file — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- antiSMASH region files are discovered by filename pattern `if (".region" in file or ".cluster" in file) and ".gbk" in file` — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- Per the web help, duplication rows carry: source organism, gene identifier (**if available**), description, start, end, strand, and scaffold number; core-table rows carry genome location metadata and the model bitscore; proximity rows link back to the cluster in the original antiSMASH view — [ARTS help](https://arts.ziemertlab.com/help)
- Web help also notes "sequence IDs are assigned arbitrarily", with the original record description only shown on hover — [ARTS help](https://arts.ziemertlab.com/help)
- Web output sections for a single result are Core genes, Resistance models, Duplication, BGC Proximity, Phylogeny, plus a summary of hit counts and functional statistics; multi-result pages add a BiG-SCAPE BGC table. In multi-result core tables values are **frequencies across inputs** (1.0 = all genomes); in resistance and duplication tables values are **counts of genomes** — [ARTS help](https://arts.ziemertlab.com/help)
- Possible bug worth guarding against: the duplicate table's JSON `data` drops the last row (`dupmat[:-1]`) — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- ARTS-DB result tables and individual ARTS results are downloadable, but the paper does not specify the format, and no API is documented (source on Bitbucket; stack is SQLAlchemy/Flask/SQLite with a jQuery/Bootstrap front end) — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)
- ARTS-DB exposes searchable fields including Genus, Description, **Dup Hits, Core Hits, BGC Hits, HGT Evidence (True/False), Model Name**, and per-organism duplication statistics (gene counts, reference-set averages and SDs); records cross-link to antiSMASH, ARTS results, the HMM model, BiG-FAM, MIBiG and DrugBank — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)

### Inferences
- **The join strategy must be coordinate-based, not ID-based.** Because ARTS keys on an arbitrary sequence ID plus `scaffold/start/end`, and labels clusters `cluster-N` internally, the only reliable way to attach an ARTS hit to an antiSMASH 8 region is interval overlap on `(contig_id, start, end)`. Build the join as: parse `bgctable.tsv` → take (scaffold, start, end) of the hit gene → interval-intersect against your antiSMASH 8 region table. Do not try to match `cluster-N` to `regionNNN`.
- Contig identity is the weak link. ARTS's scaffold numbering comes from its own parse of the input; if you feed it the same GenBank your antiSMASH run used, contig order should agree, but this should be asserted in code, not assumed.
- `locus_to_region.pickle` is the one artefact that could give a clean locus-tag join, but it is a Python pickle (version-fragile, and unsafe to unpickle from untrusted sources). Treating it as a documented interface would be unwise; coordinates are the stable contract.
- Output is genuinely machine-readable (TSV + JSON on disk, no library import needed), which is the main practical argument for running the CLI rather than scraping the web server.

### Gaps
- **Exact column headers of `coretable.tsv`, `duptable.tsv`, `bgctable.tsv`, `knownhits.tsv` are not documented anywhere I could find** — not in the README, the help page, or the paper. The only way to get them is to run the tool once and inspect. This should be the first integration task.
- No documented JSON schema; no versioning guarantee on these files.

---

## Q5. Computational requirements, reference sets, and draft assemblies

### Takeaway
ARTS is heavy: a ~6.5 GB Docker image, a ~2.2 GB reference archive, and a dependency chain including RAxML, ASTRAL, Ranger-DTL and optionally antiSMASH and BiG-SCAPE. No absolute per-genome runtime is published anywhere. It tolerates draft assemblies (it reasons in scaffolds), but contig breaks degrade the BGC-proximity criterion specifically.

### Cited Findings
- Docker image ~6.5 GB, containing only the Actinobacteria reference set; other reference sets come from `all_references.zip` (~2.2 GB) downloaded separately from `https://arts.ziemertlab.com/static/zip_refsets/all_references.zip` — [Docker Hub arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta); [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- Dependencies for manual install: antiSMASH ≥6.0.1, Python ≥3.8, `python3-dev`, `liblzma-dev`, `default-jdk`, **hmmer2 and hmmer3**, `diamond-aligner`, `fasttree`, `prodigal`, `ncbi-blast+`, `muscle`, `mafft`, plus binaries TrimAl, `raxmlHPC-SSE3`, `ranger-dtl-U`, `glimmer3`, `glimmerhmm`. Conda route via `environment.yml`. BiG-SCAPE optional (needs Pfam in the bigscape.py folder) — [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- Reference sets: genomes from NCBI RefSeq, deduplicated with MASH at a 95% similarity cutoff, preferring complete genomes and adding contig-level assemblies where needed; **~330 genomes per set, 4,936 genomes total** — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Taxonomic structure: phylum-specific sets, with **four separate proteobacterial sets (Alpha, Beta, Gamma, Delta-Epsilon)**; **22 phyla are grouped into three "Group" sets**, e.g. Group 2 (214 organisms) is mainly Thermotogae and Chloroflexi; a separate metagenome set uses DEG essential genes — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Web help confirms "all phyla are available, and some are grouped (Group 1, 2, and 3)", with a downloadable organism list per set — [ARTS help](https://arts.ziemertlab.com/help)
- Performance claims are relative only: updating antiSMASH and ASTRAL "halved the average pipeline runtime", and the server runs "3–8 times faster" than the previous version; hosted on the de.NBI cloud with 7× the compute. **No absolute runtime is given** — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Multi-record FASTA is "processed as separate scaffolds", and duplication rows report a scaffold number — i.e. the data model is scaffold-aware — [ARTS help](https://arts.ziemertlab.com/help)
- Phylogeny can be switched off if the query is not in a reference phylum, which "saves load time" — [ARTS help](https://arts.ziemertlab.com/help)
- ARTS-DB's RefSeq intake kept genomes that were complete **or had fewer than 100 contigs**, deduplicated with MASH at 99.6% — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)
- ARTS-DB also ingested ~43,000 MAGs from the Genomes from Earth's Microbiomes (GEM) catalogue, selected because their GTDB taxonomy fits the ARTS reference sets; the authors note **accuracy may be lower for bacteria assigned to a candidate phylum** — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)

### Inferences
- The "<100 contigs" filter ARTS-DB itself applied to RefSeq is the best available proxy for an assembly-quality threshold. Fragmented draft assemblies are not rejected, but two criteria degrade in specific ways: (a) BGC proximity is a same-scaffold coordinate overlap, so a core gene separated from its BGC by a contig break is invisible — a false negative; (b) duplication counts can be inflated by assembly artefacts where a repeated region is represented twice, producing false positives. Both failure modes push in opposite directions, which makes draft-assembly results noisy rather than merely conservative.
- For hundreds of genomes, the phylogeny step (per-gene RAxML + ASTRAL + Ranger-DTL) dominates cost. Two mitigations are explicitly supported: `-pbt` prebuilt trees, and dropping `phyl` from `-opt` entirely (leaving `kres,duf` plus the always-on D and B). Running D+B+R only is a defensible first pass; the HGT criterion is the most expensive and, on current evidence, the least independently validated.
- The reference-set design (~330 genomes per phylum) means duplication thresholds are only as good as the phylum's sampling. A phylum lumped into "Group 1/2/3" has a reference set assembled from heterogeneous organisms, so the per-gene median/SD of copy number is wide, and the duplication test loses power.

### Gaps
- **No absolute runtime per genome is published** — not in the paper, README, or Docker page. Must be measured locally.
- No RAM requirement is stated. RAxML on hundreds of core genes is the likely constraint.

---

## Q6. Taxonomic scope — does it work on coral-associated and other unusual bacteria?

### Takeaway
ARTS nominally covers all bacterial taxa, but the quality gradient is steep: Actinobacteria is the default and best-served set (it is the only one bundled in Docker, and the tool's heritage), the four Proteobacteria sets are well-resolved, and everything else falls into coarse "Group" sets of mixed phyla. For coral-associated bacteria the practical answer depends entirely on which phylum the isolate belongs to, not on its habitat.

### Cited Findings
- Only the Actinobacteria reference set ships in the Docker image and the GitHub repo; all other sets require the separate ~2.2 GB download — [Docker Hub arts-beta](https://hub.docker.com/r/ziemertlab/arts-beta); [ARTS GitHub README](https://github.com/ZiemertLab/ARTS)
- Four proteobacterial sets (Alpha, Beta, Gamma, Delta-Epsilon) are resolved separately, while **22 phyla are collapsed into three Group sets** — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Earlier ARTS versions "focused on actinobacteria"; ARTS 2.0's headline change was extension to all bacterial taxa — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- ARTS-DB authors caution that accuracy "may be lower for bacteria assigned to a candidate phylum" — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)
- The help page advises disabling phylogeny "if the query is not in a reference phylum" — an explicit acknowledgement that the HGT criterion is undefined off-reference — [ARTS help](https://arts.ziemertlab.com/help)
- Nucleotide sequence is required for the codon alignments used in phylogeny — so protein-only inputs cannot use criterion P — [ARTS help](https://arts.ziemertlab.com/help)
- Directly relevant marine-bacteria evidence from an independent group: applying a resistance-gene scan to **1,390 MarRef marine bacterial genomes** (13 of 1,403 failed antiSMASH), the authors noted that **most resistance-gene database entries come from terrestrial organisms, which may limit detection in marine strains**, and that nearly half of marine BGCs had no identifiable resistance gene, possibly reflecting unknown self-protection mechanisms — [Dong & Ming, *IJMS* 24(15):12446, 4 Aug 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)

### Inferences
- Coral symbionts span Alphaproteobacteria (*Ruegeria*, *Endozoicomonas* is Gamma), Gammaproteobacteria, Bacteroidota, Firmicutes and Actinomycetota. The first three groups of those are covered by either a dedicated Proteobacteria set or, for Bacteroidota, likely a Group set. So the practical rule is: **check the GTDB phylum first, then look up whether that phylum has a dedicated ARTS reference set or sits in Group 1/2/3.** Coral-associated Actinomycetota and Proteobacteria will behave reasonably; anything in a Group set should be treated as low-confidence.
- What degrades, concretely, for an off-reference organism, in order of severity: (1) the **duplication threshold** becomes meaningless because the reference median/SD was computed over an unrelated mixture — this is the worst failure because D is an always-on criterion that cannot be disabled; (2) the **species tree** used for HGT reconciliation is built from reference organisms that are not sisters of the query, so gene/species-tree incongruence stops being evidence of transfer; (3) **core gene calling** via TIGRFAM is relatively taxon-robust and degrades least; (4) **BGC proximity** and **known-resistance models** are taxon-independent.
- Therefore for an unusual organism, the criteria that survive are exactly B and R — which is also the subset that a plain "resistance gene inside a BGC" scan gives you. The distinctive ARTS value-add (D and P) is precisely what erodes off-reference. This is an important and under-advertised point.

### Gaps
- I found no published assessment of ARTS performance on coral-associated or host-associated marine bacteria specifically, nor any benchmark comparing ARTS output quality across reference sets. The claim that Group-set organisms perform worse is an inference from the reference-set design plus the authors' own candidate-phylum caveat, not a measured result.

---

## Q7. How independent is the ARTS signal from biosynthetic domain content (BiG-SLiCE/BiG-FAM GCF distance)?

### Takeaway
Largely but not perfectly independent. BiG-SLiCE measures *what the cluster's enzymes are*; ARTS measures *what the surrounding genome has done to its own housekeeping genes*. Three of ARTS's four criteria are computed from genes and evolutionary histories that are not inputs to a BGC feature vector at all. The residual dependence is that both tools read the same antiSMASH region boundaries, and that known-resistance HMMs can hit genes that are also biosynthetic.

### Cited Findings
- ARTS criteria D and P are computed over the **whole genome's core-gene complement and its phylogenetic history** (TIGRFAM core genes, reference-set copy-number baselines, gene-tree vs species-tree reconciliation), not over BGC enzyme content — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560); [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- The TDGM concept is explicitly described in the review literature as **"chemistry independent"**, because the hook is the target protein rather than a structural feature of the molecule — [Genome mining methods to discover bioactive natural products, PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- The novelBGC authors frame it the same way: "single-axis prioritisation tools, antiSMASH similarity, BiG-FAM GCF distance, and self-resistance-enzyme (SRE) filters such as ARTS, each surface a different facet of evidence", and argue that relying on any one of them over-ranks clusters prone to rediscovery — [novelBGC project page](https://project.iith.ac.in/sharmaglab/novelbgc/about); [preprint listing](https://sciety.org/articles/activity/10.64898/2026.06.15.732227)
- The dependence that *does* exist: ARTS's B criterion is a coordinate overlap against antiSMASH-predicted BGCs, so it inherits antiSMASH's region boundary calls — [artspipeline1.py](https://raw.githubusercontent.com/ZiemertLab/ARTS/master/artspipeline1.py)
- A documented confound where the two signals genuinely entangle: ARTS "cannot automatically sort hits into biosynthesis versus resistance roles", with **fatty acid synthases** given as the example of a gene family that is both — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560). FunARTS makes the same point and addresses it by filtering regulatory, transport and biosynthetic COG functions out of the default core set — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- Illustrating the independence from a different angle: the thiotetronic acid discovery hook was a duplicated **FabB/F fatty acid synthase** (`tlmE`) — a primary-metabolism gene, i.e. exactly the kind of gene that contributes nothing to a biosynthetic-domain fingerprint — [Tang et al., *ACS Chem Biol* 2015](https://pubmed.ncbi.nlm.nih.gov/26458099/); [PMC4758359](https://pmc.ncbi.nlm.nih.gov/articles/PMC4758359)

### Inferences
- Concretely, for the user's pipeline: a BiG-SLiCE feature vector is built from biosynthetic Pfam/domain presence-absence within the region. A duplicated *gyrB*, *fabB*, *rpoB*, *ileS* or proteasome subunit sitting inside that region is either not in the biosynthetic domain set at all, or is a single additional domain among hundreds — so it moves GCF distance essentially not at all, while being the entire ARTS signal. Two clusters with identical BiG-SLiCE vectors and identical GCF assignment can differ completely in ARTS status. **That is the operational definition of independent evidence, and it holds.**
- The converse is also true and is the more valuable direction: ARTS can flag a cluster that BiG-SLiCE places *close* to a known GCF. That combination — low GCF distance but a strong resistance signal — is not "uninteresting"; it means a known family whose target is now hypothesised. And ARTS gives no signal at all for a cluster that is distant from every GCF but whose product has no protein target.
- Caveat on double-counting: if you also run a CARD/AMRFinderPlus scan, you are partly re-running ARTS's R criterion. Keep R and an external AMR scan in the same evidence bucket, and treat D+P as the genuinely orthogonal axis.
- The two signals answer different questions and should not be collapsed into one score. BiG-SLiCE answers "is this chemically novel?"; ARTS answers "is this plausibly bioactive against a specific protein target?". A cluster can be high on one and zero on the other. The pipeline should carry them as two columns, not a sum.

### Gaps
- I found no published quantitative study measuring the statistical correlation between ARTS criteria hits and BiG-SLiCE/BiG-FAM GCF distance across a genome set. The independence argument above is mechanistic, not measured. This would be a genuinely novel and cheap analysis for the user to run on their own hundreds of genomes, and would be publishable in its own right.

---

## Q8. Validation, precision, false positives, and hits per genome

### Takeaway
This is the weakest part of the evidence base. **No false-positive rate has ever been published for ARTS**, by its authors or anyone else. The positive-control evidence is 5 genomes; the one large prospective experiment produced compounds from 12 of 105 self-resistance-prioritised clusters with no control arm. There is **no retrospective study showing ARTS-prioritised clusters outperform random clusters.** Anyone claiming ARTS "works" at a stated precision is going beyond the literature.

### Cited Findings
- ARTS 2.0 positive controls: of 11 antibiotics with known resistance mechanisms, only **five had usable genomes**; all five produced at least two ARTS hits in normal mode. The *accA* case required exploration mode, and **kalimantacin produced no hits at all** — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Background rate across ~5,000 genomes: **on average only one gene model had hits for three or more criteria**, and about **2–5% of core genes were flagged per criterion** — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- **No false-positive rate is stated** in the ARTS 2.0 paper — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- ARTS-DB reports no per-genome hit counts, no criteria distributions, and no validation or known-compound recovery statistics; its only worked example is a duplicated pyruvate kinase in *S. coelicolor*, presented as an illustration rather than a validation — [ARTS-DB, PMC8728217](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8728217/)
- Independent evidence of false positives: in the SYN-view paper, an initial ARTS search on the novobiocin producer *S. niveus* (hook: duplicated *gyrB*) "produced a large number of false positives" — **no number given** — [SYN-view, PMC7795190](https://pmc.ncbi.nlm.nih.gov/articles/PMC7795190)
- SYN-view's own benchmark is tiny: 10 strains, qualitative Yes/No identifiability, 9 Yes and 1 No (*A. mediterranei* rpoB); two of the "Yes" results required expanding from 10 to 50 comparison genomes — [SYN-view, PMC7795190](https://pmc.ncbi.nlm.nih.gov/articles/PMC7795190)
- SYN-view documents a structural blind spot: differences were easy to see when resistance involved **gene duplication**, but not when resistance came from a **point mutation in the single-copy gene** (*rpoB* in *A. mediterranei*) — [SYN-view, PMC7795190](https://pmc.ncbi.nlm.nih.gov/articles/PMC7795190)
- SYN-view also caught a sensitivity failure: a short 23S rRNA methyltransferase that ARTS's HMMs missed but blastp found — [SYN-view, PMC7795190](https://pmc.ncbi.nlm.nih.gov/articles/PMC7795190)
- The largest prospective test: 105 BGCs (10–100 kb) containing potential self-resistance genes were cloned from 11 *Streptomyces* strains with a **95% cloning success rate**; heterologous expression in *S. lividans* TK24 yielded **23 natural products from 12 BGCs** — [bioRxiv 2023.10.26.564101](https://www.biorxiv.org/content/10.1101/2023.10.26.564101.full.pdf) (preprint; I found no peer-reviewed version)
- FunARTS's analogous validation: of 13 known fungal BGCs with resistant targets, FunARTS returned at least one hit for 9 and **no hits for 4** (methionine aminopeptidase, HMG-CoA reductase, F1-ATPase β-subunit, FKS1), attributed to those targets being absent from the BUSCO essential-gene set. The authors state plainly that "high numbers of false positive hits are still possible" and that users must review hits with metadata and expert knowledge — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- FunARTS positive-control genomes gave **3 to 13 criteria hits (D and B) per genome** in default mode, against totals of 25–74 BGCs per genome — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- Exploration/expert mode "may include more false positives because it screens an unfiltered set of core genes", and ARTS 2.0 notes it "can produce many hits due to undefined cluster boundaries" — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560); [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- Scale of the candidate problem in the original TDGM work: the *Salinispora* search returned **912 orthologous groups**, requiring further prioritisation — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)

### Inferences
- The one usable quantitative anchor for expectations is ARTS 2.0's own background statistic: **~1 gene model per genome hits ≥3 criteria.** For hundreds of genomes, that is the right order of magnitude to plan for — a few hundred top-tier candidates across the whole collection, which is a tractable shortlist. Dropping to ≥2 criteria will inflate this substantially (2–5% of core genes flagged per criterion means hundreds of single-criterion hits per genome).
- The 12/105 figure from the biofoundry preprint is **not** a precision estimate for ARTS. It conflates three independent failure modes — the prioritisation being wrong, the cluster being silent in the heterologous host, and the compound being undetectable — and it has no randomly-selected control arm. Without that control arm, it cannot tell you whether resistance-gene prioritisation beat picking clusters at random. It is also a preprint. Quote it as "the largest prospective attempt", not as evidence of enrichment.
- For a pipeline with no MS and no bioactivity assays, this matters a lot: the user cannot close the loop experimentally, so ARTS output will remain a *hypothesis-ranking* signal that is never validated locally. That argues for using it as a tie-breaker and annotation layer rather than as a primary filter that discards clusters.
- The *rpoB* point-mutation blind spot is structurally important. Target-based resistance by mutation of the single native copy — which is a very common real-world mechanism — is invisible to the duplication criterion by construction. ARTS detects *duplication-based* self-resistance, which is a subset of self-resistance, which is itself a subset of bioactivity.

### Gaps
- **No published false-positive rate, precision, recall, or ROC analysis for ARTS exists**, from any group, as of this search. This is the single largest evidence gap in the area.
- **No retrospective study compares discovery rates from ARTS-prioritised clusters against randomly selected clusters.** I searched for one specifically and found none.
- The SYN-view "large number of false positives" claim is unquantified, so it cannot be used as a bound.

---

## Q9. Do CARD / ResFinder / AMRFinderPlus give a poor-man's ARTS, and how much worse is it?

### Takeaway
A plain resistance-gene scan inside a BGC reproduces only ARTS's R and B criteria and misses D and P entirely — and in practice it is dominated by efflux pumps, which carry almost no target information. The independent published attempt at this found resistance genes in ~52% of marine BGCs, with 59% of hits being efflux pumps: a hit rate so high it is not a prioritisation signal at all.

### Cited Findings
- A combined resistance-gene database (RGDB) built from **CARD v3.2.2, MIBiG v2.0, NCBI AMR (2022-04-07) and UniProt/Swiss-Prot**, with entries classed into five mechanisms (efflux pump, product inactivation, target alteration, target replacement, target protection); table counts are 126 MIBiG, 4,573 CARD, 629 NCBIAMR HMM, 2,598 UniProt entries (the text separately cites 7,297 sequence entries, so the counts are internally inconsistent); CARD/MIBiG/UniProt searched by BLAST, NCBIAMR by hmmscan, hit threshold E < 1e-30 — [Dong & Ming, *IJMS* 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)
- Applied to 1,390 marine bacterial genomes: antiSMASH found **7,432 BGCs**; **7,079 putative resistance genes in 3,878 BGCs (~52% of all BGCs)**; **efflux pumps were 4,183 hits (~59%)**; only **118 resistance-carrying BGCs (~3%) had more than one non-pump resistance type**; 553 of the resistance-carrying BGCs were terpene BGCs — [Dong & Ming, *IJMS* 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)
- That paper reports **no precision, recall or false-positive rates**; its only structural check was comparing four terpenoid resistance proteins to references (RMSD 0.1–2 Å), which shows structural similarity, not function; product predictions are explicitly hypotheses — [Dong & Ming, *IJMS* 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)
- Stated limitations of the pure-database approach: it only covers **known** resistance genes so novel mechanisms are missed; most entries derive from terrestrial organisms; nearly half of marine BGCs had no identifiable resistance gene; and **only target-related mechanisms support target and activity prediction** — [Dong & Ming, *IJMS* 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)
- CARD's own thresholds are a known source of error: CARD supplies a trained BLASTP bitscore cutoff per resistance gene type, and an analysis of CARD's decision model found cases where it likely makes false predictions — [Yao & Yiu, *BMC Genomics* 2019](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6936150/)
- A 2025 preprint on the CARD Resistance Gene Identifier notes cutoffs set too low produce more spurious false-positive "Strict" annotations, while cutoffs set too high produce false negatives — [bioRxiv 2025.12.11.693720](https://www.biorxiv.org/content/10.64898/2025.12.11.693720.full.pdf) (preprint)
- The review literature lists three self-protection strategies — detoxification, transport (efflux), and target duplication/modification — of which TDGM hooks only the third — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)

### Inferences
- The ~52% BGC hit rate is the decisive number. A signal present in half of all clusters cannot rank them. ARTS's value over a plain CARD/AMRFinderPlus scan is **not** better resistance-gene detection; it is the **duplication-against-a-phylum-baseline test**, which converts a ubiquitous annotation into a rare one (~1 gene model per genome at ≥3 criteria vs ~52% of BGCs). That is a ~50-fold difference in selectivity.
- A poor-man's version is nonetheless worth building *if* it is restricted hard: drop efflux pumps and product-inactivation entirely, keep only target-alteration / target-replacement / target-protection classes, and require the hit gene to also be an essential/housekeeping gene. That approximates ARTS's R∩B with the core-gene filter, and it is cheap. What it still cannot give you is the copy-number comparison against a taxon baseline — that requires the reference sets, and there is no shortcut to them.
- CARD and AMRFinderPlus were built for **clinical acquired-resistance surveillance**, where the question is "does this isolate carry a known mobile resistance determinant?". Self-resistance in a producer is a different biological object: typically a chromosomal paralog of an essential gene, often with no clinical history and therefore no CARD entry. Using a clinical AMR database to find producer self-resistance is an off-label use, and the terrestrial/clinical bias noted for marine strains is the predictable consequence.
- For the user's coral-symbiont and other non-model genomes, this bias compounds: clinical AMR databases are built around Enterobacteriaceae, staphylococci and a handful of other pathogens. Expect both false negatives (novel marine self-resistance) and uninformative hits (generic efflux).

### Gaps
- No head-to-head benchmark of ARTS versus a CARD/AMRFinderPlus-in-BGC scan exists in the literature. The ~50-fold selectivity comparison above is assembled from two separate papers using different genome sets, so it is indicative rather than a controlled comparison.
- I found no source describing how Resfams specifically performs inside BGCs; that sub-question remains open.

---

## Q10. Documented successes of target-directed genome mining

### Takeaway
The validating examples are real but few — on the order of a handful of well-documented cases, most predating ARTS and found by manual target-directed searches rather than by running ARTS. Notably, several required activating a silent cluster afterwards, so the hook identified the cluster but did not deliver the compound.

### Cited Findings
- **Thiotetronic acids / thiolactomycin** (Tang et al., *ACS Chem Biol* 2015) — the founding example. Strategy: search for extra copies of the housekeeping gene encoding the drug target. Target: fatty acid synthase (FabB/F). Hook: a *fabF*-type gene, *tlmE*, searched across 86 *Salinispora* genomes. Two orphan PKS-NRPS hybrid clusters were linked to thiotetronic acid FAS inhibitors, confirmed by PCR-independent cloning and heterologous expression; a second cluster (*ttm*) carrying two *tlmE* copies gave new analogues — [PubMed 26458099](https://pubmed.ncbi.nlm.nih.gov/26458099/); [PMC4758359](https://pmc.ncbi.nlm.nih.gov/articles/PMC4758359); [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- Nomenclature caution: the 2015 paper calls the resistance element a *fabF*-type gene while later papers call the homolog FabB/F, reflecting genuine difficulty assigning the exact paralog — [PMC4758359](https://pmc.ncbi.nlm.nih.gov/articles/PMC4758359)
- **Pyxidicyclines A and B** (Müller group). Target: topoisomerase / DNA gyrase. Hook: *CysO* leading to candidate *pcyT*, searched across 93 myxobacterial strains. The cluster was silent and required promoter exchange; compounds showed nanomolar cytotoxicity — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- **Fellutamide B** (2016, Wang and Oakley groups). Target: proteasome. Hook: *inpE* in *Aspergillus nidulans*. Silent cluster, required serial promoter replacement. Importantly, the resistance gene was **constitutively expressed and not co-regulated with the cluster** — so the hook's expression does not track production — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- **Aspterric acid** (Tang group). Target: dihydroxyacid dehydratase (branched-chain amino acid biosynthesis). Hook: *astD*. Structural work explained the resistance and supported a transgenic herbicide system in *Arabidopsis* — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- Additional compounds cited as self-resistance-guided discoveries: **clipibicyclene, pekiskomycin, thiotetroamide** — [bioRxiv 2023.10.26.564101](https://www.biorxiv.org/content/10.1101/2023.10.26.564101.full.pdf) (preprint)
- The review describes the approach's distinctive merit as being **"chemistry independent"** — the hook is the target, not a structural motif — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- A 2025 *Methods in Enzymology* chapter, "Targeted genome mining for natural product discovery", covers the adjacent (but distinct) biosynthetic-enzyme-hook approach for FK-family clusters (rapamycin, FK520/506) — [PubMed 40651827](https://pubmed.ncbi.nlm.nih.gov/40651827/)

### Inferences
- Three of the four best-documented cases (thiotetronic acids, pyxidicyclines, fellutamide B) are from 2015–2016 and were done by hand, before ARTS existed or was widely used. **I found no published compound discovery where ARTS itself was the discovery instrument** — the closest is the 2023 biofoundry preprint, which used ARTS-type prioritisation at scale but is unpublished and uncontrolled.
- Two of four required silent-cluster activation, and in the fellutamide case the resistance gene was not co-regulated with the cluster. For a pipeline with no wet-lab arm, this reinforces that a resistance hit predicts *potential*, not *production*. It says nothing about whether the strain makes the compound under any condition you could culture.
- The success cases cluster heavily on *enzyme inhibitors of conserved essential proteins* (FAS, gyrase, proteasome, DHAD). That is exactly the compound space the method is designed for, and it is a narrower space than "bioactive and drug-relevant".

### Gaps
- Publication years for pyxidicyclines and aspterric acid were not given in the retrieved text.
- I could not retrieve the second half of the 2021 NPR review (217 kB page, first 100 kB read), which likely contains more cases and the critical discussion.

---

## Q11. Honest limitations — what this approach structurally cannot find

### Takeaway
Target-directed mining detects one specific self-protection strategy (target duplication/modification) for one specific class of compound (inhibitors of conserved essential proteins). Everything outside that — siderophores, signalling molecules, compounds with non-protein targets, compounds whose producer self-protects by efflux or detoxification, and compounds whose resistance is a point mutation in a single-copy gene — is invisible by construction, not by accident.

### Cited Findings
- Producers use three self-protection strategies: **detoxification, transport (efflux), and target duplication/modification**; TDGM hooks only the third — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- Resistance by **point mutation in the single native copy** is not detectable by the duplication criterion, demonstrated by the *rpoB* case in *A. mediterranei* — [SYN-view, PMC7795190](https://pmc.ncbi.nlm.nih.gov/articles/PMC7795190)
- ARTS **cannot automatically sort hits into biosynthesis versus resistance roles**; fatty acid synthases are given as the example of a family that is both — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Specific documented misses: ARTS missed a **CoA reductase resistance gene because the relevant models were absent**; some core genes fall into unclassified, unknown-function or energy-metabolism categories not covered by DEG; and **kalimantacin produced no hits** among the positive controls — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- FunARTS missed 4 of 13 known resistant-target BGCs because the targets (methionine aminopeptidase, HMG-CoA reductase, F1-ATPase β-subunit, FKS1) were **not in the BUSCO essential-gene set** — i.e. the method is bounded by the core-gene set definition — [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- **Defining true cluster boundaries remains unresolved**, and exploration mode produces many hits because of undefined boundaries — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560)
- Users must review hits and metadata themselves; this is stated as a requirement, not a nicety — [ARTS 2.0, PMC7319560](https://pmc.ncbi.nlm.nih.gov/articles/PMC7319560); [FunARTS, PMC10320164](https://pmc.ncbi.nlm.nih.gov/articles/PMC10320164/)
- Nearly half of marine BGCs carried **no identifiable resistance gene at all**, which the authors suggest may reflect unknown self-protection mechanisms — [Dong & Ming, *IJMS* 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10419868/)
- Resistance-gene expression need not track cluster expression (fellutamide B's *inpE* was constitutive and not co-regulated) — [PMC8597713](https://pmc.ncbi.nlm.nih.gov/articles/PMC8597713/)
- novelBGC's authors argue that self-resistance-enzyme filters used alone **over-rank clusters prone to rediscovery and miss truly orphan clusters** — [novelBGC project page](https://project.iith.ac.in/sharmaglab/novelbgc/about)

### Inferences
- Structurally missed compound classes, reasoned from the mechanism (the sources state the mechanism; the class list is my inference):
  - **Siderophores** — the "target" is extracellular ferric iron, there is no inhibited protein and no self-resistance requirement. The producer needs an uptake receptor, not a resistant paralog. Invisible.
  - **Signalling molecules / quorum-sensing compounds (γ-butyrolactones, AHLs)** — act on the producer's own receptors by design; no self-protection needed. Invisible.
  - **Osmolytes and protectants (ectoine and similar)** — no target. Note the marine study found 553 resistance-carrying **terpene** BGCs, which is better read as a false-positive signature than as a discovery, given terpene clusters' ubiquity.
  - **Membrane-active compounds (daptomycin-like lipopeptides, polymyxins, many antifungals)** — the target is the lipid bilayer or a lipid such as lipid II, not a protein. No protein paralog can be duplicated. Invisible or, at best, visible only through an efflux pump that carries no target information.
  - **Pigments, antioxidants, and metal chelators** — no protein target. Invisible.
  - **Compounds whose target is in a competitor but absent from the producer** — no self-resistance pressure exists at all. Invisible.
  - **Cytotoxins acting on eukaryote-specific targets** (e.g. tubulin, eukaryotic proteasome) produced by bacteria — the bacterium has no homolog to protect, so no duplication. This is a significant blind spot for anticancer-oriented discovery, and notably relevant to marine/symbiont natural products.
- This last point deserves emphasis for a coral-symbiont project: a large fraction of interesting marine natural products are eukaryote-targeted cytotoxins, and for these the self-resistance logic does not apply. ARTS's silence on such a cluster is uninformative, not negative evidence.
- The honest framing: **ARTS has high specificity for one narrow hypothesis and near-zero sensitivity outside it.** A positive ARTS hit is meaningful information. A negative is almost none. Any scoring scheme that penalises clusters for lacking ARTS hits is misusing the tool — the signal should be additive-only.
- The cluster-boundary problem interacts badly with antiSMASH 8's expanded rule set (81→101 cluster types), since wider or differently-drawn regions change which core genes fall "inside" a BGC. The B criterion is therefore sensitive to the antiSMASH version used, which is an argument for holding the antiSMASH version fixed across a comparison set.

### Gaps
- The per-class blind-spot list above is reasoned from the stated mechanism rather than taken from a source that enumerates it. I found no paper that systematically audits which natural product classes TDGM cannot reach.
- No source quantifies what fraction of known bioactive BGCs in MIBiG carry a duplicated-target self-resistance gene, which would be the natural upper bound on the method's recall. This would be a straightforward analysis against MIBiG 4.0 and would directly answer "what ceiling am I buying into?".

---

## Practical integration summary for an antiSMASH 8 + BiG-SLiCE 2.0 + MIBiG 4.0 pipeline

(Synthesis of the above; individual claims are sourced in the sections they come from.)

- **Run mode:** local CLI (`ziemertlab/arts-beta:3.0.b2` Docker, or conda from `github.com/ZiemertLab/ARTS`), GPLv3. Feed it precomputed antiSMASH output rather than letting it rerun antiSMASH. Test the antiSMASH-8-JSON path first; if it fails, fall back to per-region GenBank and accept coordinate re-derivation.
- **Join key:** `(scaffold/contig, start, end)` interval overlap against antiSMASH 8 regions. Do **not** join on `cluster-N` or on locus tags.
- **Parse:** `<resultdir>/tables/{coretable,duptable,bgctable,knownhits}.{tsv,json}`. Column headers are undocumented — inspect one run and pin them. Guard against the `dupmat[:-1]` truncation in `duptable.json` by preferring the TSV.
- **Cost control:** drop `phyl` from `-opt` for a first pass over hundreds of genomes, or supply `-pbt` prebuilt trees. D and B always run; R is cheap.
- **Reference set:** select per genome by GTDB phylum. Actinomycetota and the four Proteobacteria sets are well-supported; Group 1/2/3 organisms should be flagged low-confidence and their duplication calls discounted.
- **Expected volume:** plan for roughly one ≥3-criteria hit per genome; ≥2-criteria hits will be far more numerous.
- **Scoring:** carry ARTS as an additive, orthogonal column alongside BiG-SLiCE GCF distance. Never subtract for absence. The two most interesting quadrants are (high GCF distance + ARTS hit) = novel and plausibly targeted, and (low GCF distance + ARTS hit) = known family with a newly hypothesised target.
- **Caveat to document in the pipeline:** no published precision figure exists for ARTS, and no study shows ARTS-prioritised clusters outperform random selection. With no MS and no bioactivity assays, this signal cannot be validated locally and should be presented to users as a hypothesis, labelled as such.
