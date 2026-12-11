# Research log — AGA drug repurposing

Newest entries at the bottom. Every decision, result and dead end goes here.

---

## 2026-12-07 — Phase 1 start: environment

- No R or system Python on the machine. Installed **R 4.6.2** per-user (no admin) from the CRAN
  installer (Authenticode signature checked: Martyn Plummer, R's Windows maintainer).
  `winget --scope user` failed: no per-user installer in the winget manifest (dead end).
- R packages in a project-local **renv** library, **Bioconductor 3.24**: limma 4.0.0, affy 1.92.0,
  hgu133acdf 2.18.0, hgu133a.db 3.13.0, GEOquery 2.82.0. All pinned in `renv.lock`.
- Python 3.12.13 in `.venv` (made with uv), packages pinned in `requirements.txt`.
- Machine quirks (not part of the science): this shell sets `SSLKEYLOGFILE`, which crashes
  Python's OpenSSL on Windows (`OPENSSL_Uplink ... no OPENSSL_Applink`) → unset it before running Python.
  uv needs `--system-certs` here.

## 2026-12-07 — GSE36169 confirmed

- GEO title "Prostaglandin D2 Inhibits Hair Growth and Is Elevated in Bald Scalp of Men with
  Androgenetic Alopecia", PubMed **22440736** = Garza et al. 2012, Sci Transl Med. ✔ Same study.
- Platform **GPL96** (Affymetrix HG-U133A, ~22k probes). Raw CEL files available.
- **10 arrays = 5 men × {haired, bald}** scalp biopsies ("scalp epidermis and dermis").
  Pairing from GEO `subject: 1..5` field: GSM882149/50 (S1), 51/52 (S2), 53/54 (S3), 55/56 (S4), 57/58 (S5);
  odd = haired, even = bald.

## 2026-12-07 — Search for more human AGA expression datasets

GEO searched (E-utilities, `gds`, human, series) for: androgenetic alopecia, balding scalp,
alopecia dermal papilla, hair loss scalp. ~80 hits; most were off-topic (the word "androgenetic"
also means uniparental embryos; plus scarring alopecias, lupus, etc.). Relevant candidates:

| GEO | n | Platform | Material | Design | Decision |
|---|---|---|---|---|---|
| GSE36169 | 10 | Affy HG-U133A | scalp biopsy | 5 men, bald vs haired, **paired** | **primary** |
| GSE90594 | 28 | Agilent G3 v2 (GPL17077) | vertex scalp biopsy | 14 AGA men vs 14 healthy men, **unpaired** | **use** |
| GSE78722 | 18 | Agilent G3 v2 (GPL17077) | plucked hair roots (~30 hairs/site) | 6 AGA men × frontal, vertex, occiput, **paired** | **use** |
| GSE66663 | 6 | Illumina HT-12 | immortalized dermal papilla (DP) cells | 1 balding vs 1 non-balding cell line, 3 technical reps | exclude |
| GSE184501 / GSE184866 | 6 / 6 | RNA-seq | same DP cell lines, 2D / 3D culture | 1 vs 1 line, technical reps | exclude |
| GSE93766 | 18 | RNA-seq | same DP cell lines + keratinocytes, DHT time course | 1 vs 1 line | exclude |
| GSE21569 | 6 (human) | Affy U133 Plus 2 | sorted cells, **haired scalp only** | no bald samples | exclude |
| GSE84839, GSE212301 | 6, 20 | lncRNA array / RNA-seq | AGA | lncRNA focus; not checked in depth | not used (could revisit) |

Why exclude the DP datasets: every one of them comes from the *same single pair* of hTERT-immortalized
cell lines (balding vs non-balding, one donor). "Replicates" are technical, so any difference could be
a quirk of those two lines, not of balding. Biologically DP cells matter a lot in AGA (they are the
androgen-sensing "control centre" of the follicle), so they are a candidate for a later, separate check.

Why these two extra datasets: both are human scalp from men with AGA, on one platform, independent
of the Garza cohort. They differ in design, which is worth knowing when reading results:
- GSE90594 compares *different men* (balding vs not balding), so person-to-person variation adds noise.
- GSE78722 compares sites in the *same men* (affected frontal/vertex vs unaffected occiput), like GSE36169,
  but uses plucked hair roots (mostly follicle cells), not full-thickness skin.

## 2026-12-07 — Analysis plan (fixed before looking at any DE results)

- **GSE36169**: RMA (affy) → drop control probes → keep probes expressed above the 25th percentile of all
  values in ≥5 arrays → limma `~ subject + status` (paired), `eBayes(trend=TRUE, robust=TRUE)`.
  Probes → genes by Entrez ID (hgu133a.db); probes mapping to >1 gene dropped; one probe per gene
  (highest mean expression; chosen without looking at p-values). BH FDR recomputed at gene level.
- **GSE90594 / GSE78722** (Agilent single-colour): `read.maimages(green.only)` → normexp background
  (offset 16) → quantile normalisation → drop controls → keep probes "well above background" in
  ≥ smallest-group-size arrays → average duplicate probes → limma.
  GSE90594: `~ status` (unpaired). GSE78722: `~ subject + region`, main contrast
  (frontal + vertex)/2 − occiput.
- **Consensus**: genes matched by Entrez ID. Equal-weight Stouffer combination of signed z-scores
  (from each dataset's moderated-t p-value), BH FDR. A gene enters the top-150 lists only if
  consensus FDR < 0.05 **and** its direction agrees in every dataset where it was measured.
  Ranked by |consensus z|. Lists restricted to LINCS L1000 "BING" genes (the only genes CLUE uses).
- Equal weights on purpose: GSE90594 has the most samples but the noisiest (unpaired) design;
  weighting by n would let it dominate.

### Sanity-check expectations (written before seeing results)

Bald vs haired direction:
- **PTGDS ↑** — headline finding of Garza 2012 *in this very dataset*, so this tests the pipeline, not biology.
- **Hair keratins / keratin-associated proteins ↓** (e.g. KRT31, KRT33B, KRT35, KRT81, KRT83, KRT85, KRTAPs) —
  bald scalp has miniaturized follicles that make much less hair shaft.
- **Wnt**: hair-growth Wnt signalling ↓ (e.g. LEF1, WNT10B down); Wnt inhibitor **DKK1 ↑**
  (androgen-induced in balding DP cells). Signals may be weak in bulk tissue.
- **AR**: ↑ reported in balding DP cells, but DP is a tiny fraction of a biopsy → expect weak or no signal.
- GSE90594 authors reported mast-cell/immune genes ↑ and Wnt/β-catenin genes ↓ in AGA.

## 2026-12-07 — Phase 1 results

### Per-dataset differential expression (`results/de/`)

| Dataset | Genes tested | FDR<0.05 up / down | FDR<0.25 up / down | Note |
|---|---|---|---|---|
| GSE36169 (paired) | 10,480 | 136 / 189 | 635 / 537 | pairing matters: 469 probes at FDR<0.05 paired vs 97 if analysed unpaired |
| GSE90594 (unpaired) | 17,130 | 374 / 337 | 1,796 / 1,652 | |
| GSE78722 (paired, frontal+vertex vs occiput) | 15,077 | 4 / 0 | 327 / 117 | vertex vs occiput alone: 0 genes at FDR<0.10 |

### Do the datasets agree? (checked before building the consensus)

- GSE36169 vs GSE90594: Spearman correlation of t-statistics 0.38 over 9,617 shared genes;
  96 % of GSE36169's FDR<0.05 genes change in the same direction in GSE90594 (83 % the other way round).
  **Independent replication of the bald-scalp signature.**
- GSE78722 vs either biopsy dataset: correlation −0.02 / 0.07; sign agreement 37 % / 48 % (coin flip = 50 %).
  **No agreement.**

### DEVIATION from the pre-registered plan: GSE78722 left out of the consensus

The plan said to combine all three datasets. GSE78722 shows no balding signal (4 genes at FDR<0.05;
balding status explains *less* expression variance than chance, 3.9 % vs 5.9 % expected) and does not
correlate with either biopsy dataset. Likely reason: it measures plucked hair roots, i.e. the follicles that
are still there, while biopsies capture the *loss* of follicles and the tissue around them. Combining it with
equal weight would add noise. Decision made on whole-dataset agreement, not on individual genes.
GSE78722 stays in `signature.csv` as its own rows. Sensitivity check: building the lists from all three
datasets keeps only 62/150 up and 45/150 down genes, so **the lists depend on which datasets go in**.

### Two other changes made after seeing data (post hoc, flagged)

- **Hemoglobin genes removed from the CLUE lists** (kept in `signature.csv`). HBB and HBA2 were the top "up" genes in
  GSE36169 (~8–9× up, FDR<1e-4) but flat in GSE90594 (logFC 0.1, FDR 0.92): blood content of those particular
  biopsies, not scalp biology. A drug acting on cultured cells cannot reverse it.
- Consensus uses genes measured in both datasets only (the plan said "matched by Entrez ID"; this makes the intersection explicit).

### Consensus signature (GSE36169 + GSE90594)

- 9,617 shared genes; 1,140 at consensus FDR<0.05 with the same direction in both; 1,051 of those are LINCS
  "BING" genes (the ~10k genes CLUE can score). Lists: 150 up, 150 down (`results/top150_up.txt`, `top150_down.txt`).
- **Weak spots:** only 30 of the 150 up genes and 50 of the 150 down genes are individually significant
  (FDR<0.05) in *both* datasets; the rest rely on the combined evidence. Each gene's status is in
  `results/top150_details.csv` (`weak_flag`). Effects are modest: median |logFC| 0.46–0.54 in GSE36169,
  0.36–0.39 in GSE90594 (≈1.3–1.45-fold).
- **Biggest caveat for phase 3:** the strongest balding genes (hair keratins KRT81/33A/33B/85/86, KRTAPs,
  TCHH, FGF18, GPRC5D; consensus z ≈ −5.5 to −6.6) are **not** in LINCS's BING gene space, so CLUE cannot use
  them. More broadly, much of the bulk-tissue signature is a change in *tissue make-up* (fewer hair-making
  cells; relatively more dermis/collagen and immune cells), not a gene-regulation state inside one cell type.
  A drug tested on a cancer cell line in LINCS cannot reverse a change in tissue make-up. Expect noisy CMap
  results; this is the main thing to discuss before phase 3.
- What the lists contain: **up** — collagen/extracellular matrix and fibroblast genes (COL1A1, COL1A2,
  COL3A1, DCN, LOX, DPT), mast-cell genes (KIT, CTSG), PTGDS, CORIN, ALDH1A1. **Down** — hair-follicle
  genes that are in BING (KRT31, KRT32, S100A3, LGR5 [follicle stem cells], LHX2, HOXC13), DSC2, FLRT3, CHST2.
  Consistent with published AGA biology (perifollicular fibrosis, mast cells, follicle miniaturization).

### Sanity checks (`results/sanity_*.csv`, `results/figures/pca_*.png`)

- **PCA, GSE36169: samples split by person, not by balding status.** PC1 (50 % of variance) is 92 % explained
  by person and 3 % by status. Over all genes, person explains 69 % of variance (44 % expected by chance),
  status 16 % (11 % by chance). After removing each man's average profile, PC1 is 93 % status, with bald and haired
  cleanly separated. → The paired design is essential.
  **Subject 1 is an outlier**: both of his samples sit far from everyone else (PC1 is essentially "S1 vs rest").
  The paired model absorbs this, but with n=5 one man still has a lot of influence. Possible follow-up:
  leave-one-man-out check.
- PCA, GSE90594: status explains 30 % of PC1; 9.9 % of all variance (3.7 % by chance).
- PCA, GSE78722: person dominates (81 % of PC1); status explains nothing.
- Known genes vs the expectations written down beforehand:

| Gene | Expected | GSE36169 | GSE90594 | Verdict |
|---|---|---|---|---|
| PTGDS | ↑ | +1.65 (FDR 6e-4) | +0.97 (FDR 0.006) | ✔ and **replicated in an independent cohort** |
| KRT31/33B/35/81/83/85 | ↓ | −2.7 to −3.7 (FDR ≤4e-4) | −1.2 to −1.4 (FDR 0.11–0.42) | ✔ in GSE36169; same direction, not significant in GSE90594 |
| KRTAPs | ↓ | 5/5 down, all FDR<0.05 | 71/78 down, 1 FDR<0.05 | ✔ direction |
| LEF1 | ↓ | −1.22 (FDR 0.001) | −0.37 (FDR 0.46) | ✔ GSE36169; weak in GSE90594 |
| WNT10B | ↓ | 0.00 (n.s.) | −0.11 (n.s.) | ✘ no change |
| DKK1 | ↑ | not tested (below expression filter) | +0.01 (n.s.) | ✘ no signal |
| AR | ↑ weak | +0.21 (n.s.) | +0.17 (n.s.) | as predicted: weak, not significant |

  GSE78722 matched none of them (all n.s.). The Wnt signal is thin: LEF1 only. That is not surprising in bulk
  tissue, where the dermal papilla (where androgen → DKK1 happens) is a tiny share of cells.

### Reproducibility

`bash scripts/run_all.sh` reruns everything from raw data; a full rerun gave byte-identical result files.

### Phase 1 status: done.

## 2026-12-07 — Robustness: leave-one-man-out on GSE36169 (requested before phase 2)

Method: the whole GSE36169 analysis (RMA, expression filter with ≥4 arrays, paired limma) was rerun 5 times, each
time without one man's two arrays (`scripts/06_loo_GSE36169.R`). Each rerun was combined with the unchanged
GSE90594 exactly as in `04_signature.py`, and new top-150 lists were built (`scripts/07_loo_signature.py`).
The GSE36169 code was moved into `scripts/R/gse36169_de.R` so 02 and 06 share it; 02's outputs are byte-identical after the move.

| Man left out | GSE36169 genes FDR<0.05 | Up list Jaccard vs original | Down list Jaccard | Lost genes that are still significant (up / down) |
|---|---|---|---|---|
| S1 | 423 | 0.685 | 0.657 | 28/28, 31/31 |
| S2 | 204 | 0.754 | 0.807 | 20/21, 16/16 |
| S3 | 165 | 0.744 | 0.807 | 20/22, 15/16 |
| S4 | 144 | 0.829 | 0.875 | 12/14, 10/10 |
| S5 | 197 | 0.807 | 0.714 | 15/16, 24/25 |

(Full data: 325 genes at FDR<0.05.)

- Lists are moderately stable: **103/150 up and 110/150 down genes survive all 5 reruns**; 17 up and 18 down
  survive ≤2. Unstable genes sit mostly at the bottom of the lists (rank >120); exceptions RUNX3 (rank 47) and ADCY7 (rank 61).
- **Subject 1**: removing him changes the lists most, but *raises* the number of significant GSE36169 genes
  (325 → 423), so his bald-vs-haired difference is noisier than the others', not the source of the signal.
  All 59 list genes that drop out without S1 are still significant; they only slip below rank 150.
  Dropped up genes include immune genes (HLA-C, HLA-DQA1, CD14, IFITM2/3, IL10RB); dropped down genes include
  **LEF1** (the only Wnt gene that passed the phase-1 sanity check; kept in only 2/5 reruns → treat it as weak),
  KRT5, KRT17, IVL, MYCN. Details: `results/loo/dropped_without_S1.csv`, per-gene `results/loo/list_stability.csv`.
- Decision: keep the original lists. Suggest Track A in phase 3 also runs the query with the 103/110 always-kept genes as a check.

## 2026-12-07 — Phase 2: GWAS data

Background for non-biologists: a GWAS scans the genome for DNA variants (SNPs) that are more common in
balding men. A hit marks a region ("locus"), not a gene; the gene responsible is usually guessed as the
nearest gene, or as a gene whose expression that SNP changes (an "eQTL").

- Source: GWAS Catalog REST API v2 (the legacy API is retired). Studies taken: every study under
  EFO_0007825 "balding measurement" and MONDO_0005339 "androgenetic alopecia", plus Hagenaars 2017 (GCST006661, PMID 28196072),
  which the Catalog files under the broad trait "alopecia" (that trait also contains alopecia areata, an autoimmune
  disease, so it was not taken whole). Dropped: CNV, structural-variant and gene-based-test studies (not SNP hits).
- Main contributors at p<5e-8: Yap 2018 (GCST007020, 205k men, 620 hits), GCST007038 (PMID 30595370, UKB balding type 1, 336),
  Hagenaars 2017 (323), Heilmann-Heimbach 2017 (GCST007815, 63), Pirastu 2017 (GCST005116, 58), GCST003983 (43), and a few small older studies.
  Total 1,462 genome-wide significant associations, 1,217 unique SNPs.
  The newer UKB hair-pattern studies (GCST9004361x, GCST9007894x) have 0–3 associations listed in the Catalog
  (summary statistics only), so in practice the loci come from 2017–2019 studies.
- Gene annotation: GENCODE release 46 (GRCh38), basic set; Ensembl→Entrez via GENCODE's EntrezGene table.
- eQTLs: GTEx v10 significant single-tissue eQTLs (GTEx portal API), per SNP; skin tissues used:
  Skin_Sun_Exposed_Lower_leg, Skin_Not_Sun_Exposed_Suprapubic. GTEx has no scalp tissue.

### Phase 2 analysis plan (fixed before looking at any overlap)

- SNPs: p<5e-8, with an rsID and a GRCh38 position in the Catalog. Loci = SNPs merged when <500 kb apart (descriptive).
- Nearest gene: for every SNP, the protein-coding gene whose gene body is closest (0 if the SNP is inside it; ties keep all).
- Skin eQTL gene: any gene with a significant GTEx v10 eQTL for that SNP in either skin tissue.
  Caveat: the reported lead SNP being an eQTL is weaker evidence than formal colocalization.
- Gene sets: N = nearest genes, E = skin eQTL genes, N∪E.
- Background: genes measured in both expression datasets (the 9,617 consensus genes) that map to a GENCODE gene.
  This already restricts to genes expressed in scalp, so "GWAS genes tend to be skin genes" cannot drive the result.
- Signature sets: (1) consensus signature: FDR<0.05 and same direction (1,140 genes); (2) robust genes: FDR<0.05 in
  GSE36169 and in GSE90594 separately, same direction; (3) the two CLUE lists combined (300 genes).
- **Primary test: set (1) vs N**, one-sided Fisher's exact test. The other 8 combinations are secondary; BH across all 9.
- Gene-length control: long genes are more often "nearest" to a random SNP. Permutation test (10,000 draws) of random
  background sets matched to the signature set on gene-length deciles; empirical p = share of draws with overlap ≥ observed.

## 2026-12-07 — Phase 2 results: GWAS genes vs balding signature

### SNPs → loci → genes (`scripts/09_gwas_genes.py`, `results/gwas/`)

- 1,211 genome-wide significant SNPs (6 association rows skipped: no rsID/position or multi-SNP records) in
  **381 loci** (SNPs merged when <500 kb apart). Median SNP-to-nearest-gene distance 13.7 kb; 42 % of SNPs lie inside a gene.
- Nearest protein-coding genes: **523**. Our nearest gene is among the Catalog's own mapped genes for 63 % of SNPs
  (the Catalog also counts non-coding genes and lists both neighbours for SNPs between genes).
- GTEx v10: 1,170/1,211 SNPs are in GTEx; **316 are significant eQTLs in skin**, pointing to **346 genes**.
  122 genes are both nearest gene and skin-eQTL gene. Total GWAS genes: **747**.
- Positive control: **AR** (androgen receptor) is the top GWAS gene (best p ≈ 1e-320, 14 SNPs), with EDA2R at the same X-chromosome locus. ✔

### Enrichment (`scripts/10_gwas_enrichment.py`, `results/gwas/enrichment.csv`)

Background: 9,508 protein-coding genes measured in both expression datasets. (Clarification of the plan: background
restricted to *protein-coding* genes because the nearest-gene set is protein-coding by construction.)
Gene length check: GWAS nearest genes are long (median 90 kb vs 33 kb background); signature sets are not (34–35 kb).
So the length-matched permutation matters for the GWAS side, and it gives the same answer as Fisher.

| Signature set | GWAS set | Overlap | Expected | Fold | Fisher p | Length-matched perm. p | BH FDR (Fisher) |
|---|---|---|---|---|---|---|---|
| **consensus (1,132)** | **nearest (321)** | **65** | **38.2** | **1.70** | **9e-6** | **<1e-4** (0/10,000) | **1e-4** ← primary |
| consensus | skin eQTL (193) | 25 | 23.0 | 1.09 | 0.36 | 0.38 | 0.42 |
| consensus | either (427) | 75 | 50.8 | 1.48 | 3e-4 | 0.0012 | 0.0013 |
| robust (89) | nearest | 5 | 3.0 | 1.66 | 0.18 | 0.25 | 0.33 |
| robust | skin eQTL | 1 | 1.8 | 0.55 | 0.84 | 0.85 | 0.84 |
| robust | either | 5 | 4.0 | 1.25 | 0.37 | 0.45 | 0.42 |
| CLUE lists (300) | nearest | 21 | 10.1 | 2.07 | 0.0012 | 0.006 | 0.004 |
| CLUE lists | skin eQTL | 8 | 6.1 | 1.31 | 0.27 | 0.28 | 0.40 |
| CLUE lists | either | 23 | 13.5 | 1.71 | 0.0085 | 0.019 | 0.019 |

- **Primary test positive**: signature genes are 1.7× more often nearest-to-a-baldness-SNP than other scalp-expressed
  genes, and this survives gene-length matching. The 65 overlapping genes come from 64 different loci, so a few
  gene-dense loci don't drive it.
- **Skin-eQTL genes show no enrichment.** Possible reasons: GTEx skin is leg/abdomen skin, not scalp, and has no hair
  follicles in the growth phase; and a lead SNP being an eQTL is weak evidence (no colocalization was done).
- **Robust genes (89)**: 5 overlaps vs 3 expected, not significant; the set is too small to tell either way.

### Overlap genes (`results/gwas/overlap_genes.csv`: 75 genes, 40 up / 35 down in balding)

Examples, grouped (direction in balding scalp):
- Hair-follicle structure/identity, down: KRT32, TCHH (hair-shaft proteins), LHX2 (follicle stem-cell regulator), EDN2, EHD3.
- **Wnt pathway** (the main hair-growth signal): CTNNB1 ↓, FZD7 ↓, TLE1 ↓, and the Wnt *inhibitor* DKK2 ↑ — all point the
  same way, toward less Wnt signalling. Also BMP2 ↓, TGFB2 ↓, JAG1 ↓ (Notch).
- Dermal/mesenchymal transcription factors, up: TWIST1, PRRX1.
- Pigmentation genes: IRF4 ↑, ASIP ↑ (baldness GWAS share some loci with hair-colour genes).
- **AR ↑**, weak: logFC +0.19, consensus FDR 0.03, but not significant in either dataset alone.
- Robust (both datasets) and GWAS: **EHD3, LHX2, EDN2, PREP, TWIST1**.

### How much this proves (caveats)

- The enrichment says the expression signature and the genetics **point at the same biology**. It does not show
  that these genes cause balding, or that changing their expression would reverse it. A shared confound is likely:
  bald scalp loses hair-follicle cells, so follicle genes drop in expression; and baldness GWAS hits sit near
  follicle-development genes. Both would then highlight follicle genes without one explaining the other.
- Nearest gene is a crude guess; for many loci the real target gene is a different one.
- The loci come from overlapping UK Biobank analyses (Hagenaars, Yap, Kichaev all use UKB), so they are not independent
  replications of each other; using genes (deduplicated) rather than association rows avoids double counting.

### Track B input

`results/robust_genes.csv`: 89 genes significant (FDR<0.05) in both datasets, same direction (31 up, 58 down in balding),
plus `results/gwas/gwas_genes.csv` (747 GWAS genes).

### Phase 2 status: done. `claude.md` updated with Track A / Track B.

## 2026-12-10 — Phase 3 start: tools available, and the plan (fixed before any drug results)

### Tools (dead ends first)
- **CLUE (clue.io) cannot be queried here**: its API answers `401 User Key must be specified` without an account key.
  Lists are ready for a manual CLUE run (`results/top150_up.txt`, `top150_down.txt`).
- **SigCom LINCS** (Ma'ayan lab, LINCS 2020 data): gene mapping works (300/300 genes) but the search backend
  returns `503 no available server`. Script 14 retries it and uses it if it answers.
- iLINCS: the API needs an uploaded signature file and its API spec is not reachable; not pursued.
- **Used for Track A: L1000CDS2** (Ma'ayan lab; LINCS L1000 chemical signatures, ~2015 release). Accepts up/down
  gene lists, reverse mode, returns the **top 50** reversing signatures with cell line, dose and time.
- Track B sources: **ChEMBL** REST (curated mechanisms of action, approval phase, topical flag), **Open Targets**
  GraphQL (API 26.9; `knownDrugs` was replaced by `drugAndClinicalCandidates`), **DGIdb** v5 GraphQL.

### Track B plan
- **Gene set** = robust genes (89) ∪ GWAS-overlap nearest genes (65) ∪ AR (forced positive control; AR is already
  in the 65: consensus logFC +0.19, FDR 0.03). Direction = sign in the consensus signature.
- **Structural genes cannot be "activated"** (down because follicle cells are lost, not drug targets):
  symbols matching KRT*, KRTAP*, TCHH*, S100A3, DSG*, DSC* (desmosome adhesion), LCE*, SPRR*, IVL, LOR, FLG*,
  CDSN, PADI3, HRNR, RPTN. In our set this removes KRT16, KRT32, TCHH, DSC2, DSG3 from the activate side.
  Signalling genes stay (Wnt pathway, LHX2, TWIST1, EDN2, BMPs...).
- **Evidence tier of a target**: Tier 1 = GWAS nearest gene + consensus expression change (the 65, incl. the 5 robust
  ones that are also GWAS genes). Tier 2 = expression only (robust in both datasets, no GWAS).
- **Direction rule** (drug action vs gene direction): gene up in balding needs INHIBITOR, ANTAGONIST, BLOCKER,
  NEGATIVE ALLOSTERIC MODULATOR, INVERSE AGONIST, DEGRADER, ANTISENSE/RNAi INHIBITOR, HYDROLYTIC/PROTEOLYTIC ENZYME
  (degrades the target); gene down needs AGONIST, PARTIAL AGONIST, ACTIVATOR, POSITIVE ALLOSTERIC MODULATOR,
  OPENER, STABILISER, EXOGENOUS PROTEIN/GENE (replacement). DGIdb types mapped the same way. Anything else
  (MODULATOR, BINDING AGENT, no type) = direction unclear → not ranked.
- **Approved** = ChEMBL max_phase 4, not withdrawn; salts merged to the parent molecule.
- **Link quality**: "curated" = ChEMBL mechanism of action (Open Targets is built from ChEMBL, so it is a cross-check,
  not independent); otherwise "DGIdb only".
- **Ranking** of approved, direction-matched drugs, in order: (1) best tier among matched targets,
  (2) appears in Track A too (both-tracks), (3) curated link, (4) strongest expression evidence of the matched
  target (|consensus z|), (5) number of sources. Ties on (1)–(4) share a rank.
- **Positive control gate**: bicalutamide and clascoterone must rank in the top 10 % of the Track B ranking.
  If not, stop and debug before any shortlist.

### Track A plan
- L1000CDS2, reverse mode, gene-set method, the two top-150 lists. Per drug: number of the top-50 signatures,
  cell lines, doses, times, best score. Approved status via PubChem CID → ChEMBL (UniChem), name as fallback.
- Sensitivity: rerun with only the genes that survived all 5 leave-one-man-out reruns (103 up / 110 down).
- Gene coverage: how many signature genes are in the L1000 "BING" space CLUE scores.

### Shortlist rules
- Top 10 by the Track B ranking. **Drugs whose only matched target is AR are positive controls**: reported with
  their ranks, not given shortlist slots (they test the pipeline; anti-androgens are already the known mechanism).
- **At most 2 drugs per target gene**, so one target (e.g. a kinase hit by many cancer drugs) cannot fill the list.
- Per drug: target gene(s), tier, direction check, both-tracks flag, approved use (ATC class), PubMed hits for
  hair (`"drug"[tiab] AND (alopecia[mh] OR alopecia[tiab] OR hair[tiab] OR scalp[tiab])`) and skin, top
  PubMed "Best Match" paper for the hair query (automatic pick, not curated), and topical use:
  "yes" = an approved topical product exists (ChEMBL); "plausible" = small molecule ≤500 Da (skin-penetration rule of thumb);
  "unlikely" = >500 Da or a protein/antibody.

## 2026-12-10 — Track B results (`scripts/11–13`, `results/trackB/`)

- Gene set: 149 genes (89 robust + 65 GWAS-overlap, 5 in both; AR already among the 65). Tier 1: 65, tier 2: 84.
  Want inhibit: 64 genes, activate: 85. Blocked from "activate" as structural: KRT32, TCHH, DSC2, KRT16, DSG3.
- Data pulled (2026-12-10): Open Targets + ChEMBL for all 149 genes; DGIdb found 125/149 genes (1,551 interactions);
  721 ChEMBL molecules. 831 DGIdb interactions could not be tied to a single ChEMBL molecule (mostly unnamed screening
  compounds); only 2 of those were approved drugs with a stated action.
- 740 drug-gene pairs; 159 involve approved drugs → 42 direction-matched, 16 mismatched, 101 direction unclear
  (almost all DGIdb screening hits without an action type, e.g. ~90 drugs listed against AR).
- **35 approved, direction-matched drugs ranked** (tier 1: 16, tier 2: 19).
- **Positive-control gate: PASSED.** Bicalutamide and clascoterone rank 3 of 35 (top 8.6 %), tied with the other
  AR antagonists (apalutamide, darolutamide, enzalutamide, flutamide, nilutamide, abiraterone). All 15 approved AR
  *agonists* (testosterone esters, nandrolone, oxandrolone, danazol, ...) are correctly rejected as direction mismatches.
  Caveat: this mostly checks the plumbing (lookup, approval filter, direction logic). AR was forced in and is a
  tier-1 gene, so its antagonists were always going to rank high; it is not independent validation. They pass by a
  small margin (8.6 % vs the 10 % bar) because two drugs rank above them.
- Clarification of the plan: the gate uses the Track-B-only ranking; the both-tracks tie-breaker is applied in the shortlist step (15).
- **Problems seen in the ranking (rules kept as fixed in advance, problems flagged, not fixed post hoc):**
  - #1 **ocriplasmin** and #17 **collagenase** are protein-cutting enzymes that degrade collagen/laminin. They rank via
    collagen genes (COL1A1, COL1A2, COL3A1, COL6A1; tier 2) and LAMC1 (laminin, a tier-1 GWAS gene). These are structural
    genes too: up because bald scalp is more scar-like, and digesting them is not a drug reversing a gene programme. The
    structural-gene rule only covered the "activate" side. Candidate rule change for the user to decide.
  - Mechanisms annotated to a protein *group* (`group_target_only`): ocriplasmin, collagenase (collagen group),
    rivastigmine/tacrine (cholinesterase group; these do genuinely inhibit BCHE).
  - Single uncurated links: caffeine → ITPR1 (Drug Repurposing Hub, Guide to Pharmacology); alpelisib, copanlisib,
    infigratinib → PIK3R1 (infigratinib is an FGFR inhibitor; its PIK3R1 link looks wrong).
  - Tier 2 is dominated by 14 cancer kinase inhibitors that hit KIT (KIT is up in balding; mast-cell gene). These are
    serious systemic drugs; KIT inhibition is also known to whiten hair.

## 2026-12-10 — Correction: Track B ranking was incomplete on the first run (fixed)

Script 12 fetched parent molecules *before* the DGIdb name lookup, so salt forms found by name lacked their parent.
Effect: cabozantinib (KIT inhibitor) was missing from the first ranking. Fixed (parents fetched after the name lookup
too); two consecutive reruns now give identical files. Corrected numbers: **36 ranked drugs** (tier 1: 16, tier 2: 20);
bicalutamide and clascoterone **rank 3 of 36 (top 8.3 %), gate PASSED**. The shortlist did not change (cabozantinib
joins the 15 tied KIT inhibitors at rank 20, below the 2-per-target cap).

## 2026-12-10 — Track A results (`scripts/14_trackA_lincs.py`, `results/trackA/`)

- Engines (checked 2026-12-10): CLUE `401 User Key must be specified`; SigCom LINCS `503 no available server`
  (all day). **L1000CDS2 used**: older LINCS release (~2015), returns only the top 50 signatures. A CLUE run with an
  account would search far more signatures; treat Track A as a first look.
- **Gene coverage (CLUE's scored "BING" space)**: consensus signature 1,052/1,140 (92 %); robust genes 80/89 (90 %);
  CLUE lists 300/300 (100 %, by construction). Only ~10 % of each set are the 978 directly measured L1000 genes; the rest are inferred.
- Top 50 reversing signatures = 35 compounds (33 mapped to ChEMBL); **only 3 approved: vorinostat (6 of 50 signatures;
  cells ASC ×3, PC3 ×2, SKB ×1), panobinostat (ASC), menadione (LOVO colon cancer)**.
- **Dominant class: HDAC inhibitors** (vorinostat, panobinostat, trichostatin A, apicidin, abexinostat, HC-toxin).
  They act on chromatin, broadly changing which genes are switched on. Their hits come mainly from **ASC** (primary
  adipose-derived stem cells: mesenchymal, the closest LINCS cells to dermal papilla cells) and SKB (normal muscle cells).
  Overall the 50 signatures come from ASC 14, A375 9 (melanoma, skin), PC3 4, VCAP 3, MCF7 3, SKB 3, others 1–2.
  Precedent: topical **valproic acid** (an HDAC inhibitor) increased hair counts in men with AGA in a small randomized
  feasibility study (Jo et al., J Dermatol 2014, PMID 24533507).
- Sensitivity: 23/35 compounds reappear when only the leave-one-man-out-stable genes are used, including all 3 approved ones.
- **Both tracks: no overlap.** None of the 36 Track B drugs is in L1000CDS2's top 50.

## 2026-12-10 — Shortlist (`scripts/15_shortlist.py`, `results/shortlist.csv`, `results/shortlist_context.csv`)

Correction made while building it: the first PubMed "hair" query also matched inner-ear "hair cells" (tacrine, HDAC
inhibitors) and the top "Best Match" was often off-topic. Fixed: hair[mh] + specific hair terms, `NOT "hair cell(s)"`;
the key paper is the highest Best Match among the top 20 hits whose **title** has a hair term (skin term if no hair hits).
Still an automatic pick.

| # | Drug | Target (wanted action) | Tier | Curated link | PubMed hair hits | Topical |
|---|---|---|---|---|---|---|
| 1 | ocriplasmin | collagens + LAMC1 (degrade) | 1 | yes (group target) | 0 | unlikely (protein) |
| 2 | venetoclax | BCL2 (inhibit) | 1 | yes | 3 | unlikely (868 Da) |
| 3 | caffeine | ITPR1 (inhibit) | 1 | no (DGIdb) | 128 | yes |
| 4 | alpelisib | PIK3R1 (inhibit) | 1 | no (DGIdb) | 8 | plausible |
| 5 | copanlisib | PIK3R1 (inhibit) | 1 | no (DGIdb) | 0 | plausible |
| 6 | collagenase (C. histolyticum) | collagens (degrade) | 2 | yes (group target) | 0 | unlikely (enzyme) |
| 7 | rivastigmine | BCHE (inhibit) | 2 | yes (group target) | 2 | yes |
| 8 | tacrine | BCHE (inhibit) | 2 | yes (group target) | 0 | plausible |
| 9 | avapritinib | KIT (inhibit) | 2 | yes | 3 | plausible |
| 10 | dasatinib | KIT (inhibit) | 2 | yes | 18 | plausible |

Positive controls (not given slots): bicalutamide (47 hair hits), clascoterone (12; key paper "Clascoterone as a novel
treatment for androgenetic alopecia", PMID 32421862; approved topical product exists).

### Reading notes (abstracts read 2026-12-10)
- **Venetoclax: direct evidence AGAINST.** In mice, venetoclax kills suprabasal bulge stem cells and disrupts hair
  regrowth (Geueke et al., EMBO Rep 2021, PMID 34342114). BCL2 is a stem-cell survival gene; bald scalp keeps its
  bulge stem cells (Garza 2011), so BCL2 being "up" reflects which cells remain. Inhibiting it would likely harm hair.
  A clear case where "inhibit what is up in balding" is the wrong rule.
- **Rivastigmine**: case report of new hair growth (hypertrichosis) on both forearms one month after starting *oral*
  rivastigmine (PMID 27073702; n = 1); the authors note cholinesterase inhibitors can induce hair growth. A rivastigmine
  skin patch is approved. Weak but on-topic support.
- **Dasatinib**: hair evidence is for a different mechanism: with quercetin it clears senescent cells from cultured
  human dermal papilla cells and restores their ability to make new follicles (Pappalardo et al., Aging Cell 2025,
  PMID 39614601). Not about KIT.
- **Caffeine**: 128 hair papers (topical caffeine is an established cosmetic hair-loss ingredient); the ITPR1 link
  that put it in tier 1 is uncurated. Its hair literature does not rely on ITPR1.
- **Ocriplasmin, collagenase**: rule artifacts (see Track B notes). **Alpelisib, copanlisib**: uncurated PIK3R1 links,
  systemic cancer drugs. **Tacrine**: discontinued in the US (liver toxicity). **KIT inhibitors**: systemic cancer
  drugs; KIT blockade is known to whiten hair.

### Phase 3 status: done. Phase 4 not started (waiting for go-ahead).

## 2026-12-10 — Phase 3 cleanup: structural rule extended, venetoclax dropped, shortlist regenerated

Decisions (user's call, after the phase-3 summary):
- **Structural genes are blocked in both directions** (`scripts/11_trackB_genes.py`). They change with the tissue's
  make-up, not as drug targets: keratins fall because follicle cells are lost; collagens/laminins rise with
  perifollicular fibrosis. The regex now also covers collagens (`COL<n>A<n>`) and laminins (`LAMA/B/C<n>`).
  Newly blocked (inhibit side): COL1A1, COL1A2, COL3A1, COL6A1, LAMC1. Still blocked (activate side): KRT32, KRT16,
  TCHH, DSC2, DSG3. Effect: **ocriplasmin and collagenase (C. histolyticum) leave Track B**. They were the only
  approved drugs on those genes. Other ECM genes (DCN, TNC) were not in the requested scope and are unchanged.
- **Venetoclax dropped from the shortlist** (`EXCLUDED` in `scripts/15_shortlist.py`): BCL2 inhibition kills
  hair-follicle bulge stem cells and impairs regrowth in mice (Geueke et al., EMBO Rep 2021, **PMID 34342114**). BCL2
  up in bald scalp likely marks surviving stem cells. It stays in `results/trackB/ranking.csv` (rank 1, data-driven
  output) and is listed in `results/shortlist_context.csv` as "excluded: published evidence against".

Results after rerunning 11 → 15:
- Track B: 34 ranked approved direction-matched drugs (was 36; tier 1: 15, tier 2: 19).
- **Positive control still passes:** bicalutamide and clascoterone at rank 2 of 34 (top 5.9%; was 3 of 36).
- Track A unchanged (cached L1000CDS2 results; SigCom still 503 at 15:26). No drug in both tracks.
- **The shortlist now has 7 drugs, not 10.** Without AR-only drugs (positive controls) and venetoclax, the ranking keeps
  24 drugs on just 4 target genes: KIT (15 drugs), BCHE (4), PIK3R1 (3), ITPR1 (1). The pre-set cap of 2 drugs per
  target allows 2 + 2 + 2 + 1 = 7. The cap was not relaxed; that is the user's decision.

| # | Drug | Target | Tier | Curated link | PubMed hair hits | Topical |
|---|---|---|---|---|---|---|
| 1 | caffeine | ITPR1 (inhibit) | 1 | no (DGIdb) | 128 | yes |
| 2 | alpelisib | PIK3R1 (inhibit) | 1 | no (DGIdb) | 8 | plausible |
| 3 | copanlisib | PIK3R1 (inhibit) | 1 | no (DGIdb) | 0 | plausible |
| 4 | rivastigmine | BCHE (inhibit) | 2 | yes (group target) | 2 | yes |
| 5 | tacrine | BCHE (inhibit) | 2 | yes (group target) | 0 | plausible |
| 6 | avapritinib | KIT (inhibit) | 2 | yes | 3 | plausible |
| 7 | dasatinib | KIT (inhibit) | 2 | yes | 18 | plausible |

Honest read: every tier-1 slot now rests on an uncurated DGIdb link (caffeine–ITPR1, PI3K inhibitors–PIK3R1). The
curated part of Track B, besides AR, is BCHE and KIT inhibitors, both expression-only. This shortlist is weak.

Pending: the user will supply a CLUE export; Track A will then be rerun on it.

## 2026-12-10 — Phase 3b: human scalp single-cell datasets with AGA (search only, `scripts/16_sc_dataset_search.py`)

### How the search was done
- **GEO** (E-utilities): 84 human series match alopecia/hair-follicle/scalp + single-cell terms. Only 2 mention AGA
  (GSE198913, GSE287304); both are cultured dermal sheath cup / DP / upper-sheath cells from pattern-hair-loss patients
  undergoing cell therapy, with **no non-AGA comparison**. Not usable.
- **CELLxGENE** (curation API, 2,306 public datasets): 4 human datasets with scalp tissue; **none has an alopecia
  label** (BCC/normal skin, a face/scalp Visium slide, normal skin).
- **PubMed** (42 papers for alopecia + single-cell; 13 with AGA in the title) plus Europe PMC text-mined accessions.
  Accessions from the AGA papers were checked in GEO:
  - GSE212450 (Ober-Reynolds 2023) is healthy scalp + alopecia areata, **no AGA**. It is reused by An et al. 2025/2026
    and Zheng 2024, so those "AGA single-cell" papers have no human AGA cells.
  - GSE227784, GSE269455, GSE295410 are mouse.
- **Literature/web search** (subagent; every number below re-checked against full text, SRA or GEO by script, except
  where marked).
- Dead ends:
  - GSA-Human (NGDC) and CNGB pages are JavaScript-only, so the access type of HRA/CNP accessions **could not be
    confirmed by script**.
  - Europe PMC full text failed (HTTP 500) for the two reference atlases, so their cell counts are not re-checked.

### Human AGA single-cell datasets found (`results/sc_datasets/datasets.csv`)
| Study | Data | Access | Donors / design | Cells | DP | ORS | Mast |
|---|---|---|---|---|---|---|---|
| Li G 2026 Nat Commun (PMID 41748637) | 10x 3' v3.1, anagen follicles; HRA005629 | GSA-Human, not confirmed | 4 AGA men, balding + non-balding (**paired**), + 4 healthy men | 76,368 | **yes** | yes | not reported |
| Luo R 2026 Adv Sci (PMID 42584938) | DNBelab C4 / MGISEQ (Methods + SRA; Results text says 10x), FUE follicular units; PRJNA1252963 | **open, raw FASTQ only** (6 runs, ~212 GB) | 3 AGA men, frontal vs occipital (**paired**) | not found | **no** (authors: lost with FUE) | yes | not reported |
| Fu H 2025 J Inflamm Res (PMID 40463861) | snRNA-seq, follicles; HRA007210 + HRA009430 | GSA-Human, not confirmed | 3 AGA men (Norwood 5), frontal vs occipital (**paired**) | total not found (7,515 immune) | not reported | yes | not reported |
| Wei X 2026 bioRxiv (preprint) | scRNA + scATAC; CNP0006019 (as cited by a reanalysis) | CNGB, not confirmed | conflicting counts in the reanalysis | not found | reported (unverified) | ? | reported (unverified) |

- References without AGA (for cell-type annotation):
  - Ober-Reynolds 2023 (GSE212447: 3 healthy biopsies + 3 surgical discards + 4 alopecia areata scRNA samples; open
    per-sample matrices).
  - Takahashi 2020 (GSE129611; details from a secondary source only).
- Side find: Fu 2025 also has **bulk RNA-seq of 9 AGA men** (3 each Norwood 3/4/5, frontal vs occipital). It could be
  a third bulk dataset for phase 1 (GSE78722 was null), if access is granted.
- Not found anywhere: female pattern hair loss single-cell data, processed count matrices for any AGA dataset, AGA in
  CELLxGENE.
- Excluded:
  - Mouse-only studies (Wang 2025 FASEB J; An 2025 IJMS; GSE295410).
  - Spatial-only studies (Charoensuksira 2024/2025 GeoMx; GSE282856, GSE240637).
  - Chen 2025 Cell Biosci (lichen planopilaris/scleroderma; AGA only in immunostaining).
  - Clinical trial NCT07603544: recruiting, no data.

**Verdict:** one dataset is usable today without asking anyone: Luo 2026 (raw reads, n = 3 pairs, no dermal papilla).
The best dataset, Li 2026 (DP present, paired + healthy controls), depends on GSA-Human access. All cohorts are small,
male and Chinese.

## 2026-12-10 — Phase 3b plan: cell-type-specific signatures (PROPOSED, NOT RUN; needs go-ahead)

Cell types: dermal papilla (DP), dermal sheath/fibroblasts, outer root sheath (ORS), mast cells. Unit of analysis =
**donor × region × cell type pseudobulk** (cells from one person are not independent replicates).

1. **Data** (script 17):
   - Luo 2026 FASTQ from SRA.
   - Li 2026 and Fu 2025 only if GSA-Human access is granted. The access request is the user's to make; alternatively,
     ask the Luo authors for count matrices.
   - Reference: Ober-Reynolds GSE212447, healthy samples only.
2. **Counting**:
   - Check the read structure of the Luo FASTQ first to settle 10x vs DNBelab C4, then use the matching tool
     (STARsolo with the right whitelist, or DNBC4tools).
   - Reference: GRCh38 + GENCODE v46 (same as phase 2).
   - Needs Linux (WSL2 or a cloud VM) and ~32 GB RAM for the STAR index. It does not run in this Windows shell.
3. **QC** (Python/scanpy):
   - Per-sample filters fixed in advance: 200–6,000 genes, <20% mitochondrial (Li 2026's thresholds).
   - Doublets: scDblFinder. Ambient RNA: SoupX (optional).
   - Report cells per donor × region.
4. **Cell types**:
   - Integrate by donor (Harmony).
   - Label transfer from the healthy Ober-Reynolds reference (CellTypist), confirmed by markers fixed in advance:
     - DP: CORIN, SOX2, HHIP, WIF1
     - Dermal sheath: ACTA2 + COL1A1 in follicle-adjacent fibroblasts
     - Dermal fibroblasts: PDGFRA, DCN, LUM without DP/sheath markers
     - ORS: KRT5, KRT14, KRT15 (bulge), KRT75 (companion layer)
     - Mast cells: TPSAB1, CPA3, MS4A2, KIT
5. **Composition first**:
   - Cell-type proportions per donor, balding vs non-balding (paired test on log-ratio proportions).
   - This separates "fewer follicle cells" from "same cells, different expression". It is the data-driven version of
     the structural-gene rule, and could replace the regex.
6. **Pseudobulk DE** (R, edgeR/limma-voom):
   - Sum raw counts per donor × region × cell type. Keep a cell type only if every donor has ≥ 20 cells in both regions.
   - Paired design `~ donor + region`; filterByExpr; TMM; report logFC + FDR.
   - Expect only large effects to reach FDR < 0.05 with 3–4 pairs; flag everything as low-n.
   - Compare each cell-type signature with the phase-1 bulk consensus (rank correlation, sign agreement).
7. **Track A**:
   - Per cell type, top 150 up/down (BING genes; same rules as phase 1) → L1000CDS2 (CLUE if a key or export
     exists).
   - Report hits per cell type and which LINCS cell line drives each. DP/sheath signatures are expected to match
     fibroblast/ASC-like lines best.
8. **Track B**:
   - A target's wanted direction comes from the cell type where its *per-cell* expression changes.
   - Genes whose bulk change is explained by composition are blocked.
   - New evidence column: "target expressed in the affected cell type" (e.g. KIT in mast cells, BCHE, ITPR1, PIK3R1:
     where are they?).
   - Positive control: AR should be up in balding DP/sheath. **It cannot be tested on Luo (no DP)**, so the gate needs
     Li 2026.
9. **Outputs**:
   - `results/sc/` with composition.csv, `pseudobulk_<celltype>.csv`, and top150 lists per cell type.
   - Cell-type-annotated Track A/B results; the bulk shortlist stays as is for comparison.

Risks:
- n = 3 pairs (Luo); no DP in the only open data.
- Mast cells and interfollicular fibroblasts will be scarce in follicle-only samples (FUE/microdissection): mast-cell
  results may be impossible.
- ~212 GB download and Linux compute needed.
- Male, single-population cohorts.

## 2026-12-10 — Decisions after phase 3b (user)
- **Shortlist stays at 7** (`results/shortlist.csv`); the 2-per-target cap is not changed.
- **Luo 2026 (PRJNA1252963) dropped from all plans**:
  - No dermal papilla cells (the authors say follicular-unit extraction lost them), and DP is the cell type the AR
    positive control and most AGA biology depend on.
  - Only 3 pairs, too few for pseudobulk DE.
  - ~212 GB of raw reads needing Linux re-processing: high cost for little power.
- Fallback run instead: **deconvolve the two bulk datasets with a healthy scalp single-cell reference.**

## 2026-12-10 — Deconvolution plan (fixed before any results; scripts 17–20, outputs in `results/deconv/`)
**Reference** (17 download, 18 build; Python/scanpy):
- Data: GSE212447 (Ober-Reynolds 2023), **healthy samples only**: C_PB1–3 punch biopsies + C_SD1–3 surgical
  discards. Alopecia areata samples are excluded.
- QC: 200–6,000 genes, <20% mitochondrial reads, genes in ≥3 cells, scrublet doublets removed per sample.
- Clustering: normalize to 1e4 + log1p; 2,000 HVGs (seurat_v3, batch = sample); 30 PCs; Harmony by sample; Leiden.
  Subclustering of fibroblasts, keratinocytes and immune cells.
- Labels from fixed marker sets, using Ober-Reynolds' own vocabulary (their GitHub `cluster_labels.R`):
  - Kc_basal (KRT5, KRT14, COL17A1), Kc_spinous (KRT1, KRT10)
  - HF_ORS (SOX9, KRT75, LHX2, KRT6B, KRT17, LGR5; follicle keratinocytes incl. ORS/bulge/infundibulum/isthmus)
  - HF_matrix_IRS (KRT35, KRT85, KRT71, TCHH, MSX2), Glands (AQP5, KRT7, KRT19, SCGB2A2, DCD, MUCL1)
  - D_Fib (PDGFRA, DCN, LUM, APOD), D_Sheath (COL11A1, EDNRA, ACTA2 with fibroblast genes),
    D_Papilla (HHIP, PTCH1, CORIN, SOX2, WIF1)
  - Vasc_endo (PECAM1, VWF, CDH5), Lymph_endo (LYVE1, PROX1, CCL21), Muscle_pericyte (ACTA2, MYH11, TAGLN, RGS5)
  - Melanocytes (PMEL, MLANA, DCT, TYRP1), T_NK (CD3D, CD3E, NKG7, GNLY), Myeloid (CD68, CD14, LYZ, CD1C, CD207)
  - Mast (TPSAB1, CPA3, MS4A2, KIT), Plasma_B (JCHAIN, MZB1, MS4A1)
- A type with <30 cells or present in <3 donors is merged into its parent compartment.

**Fractions** (19; R):
- Primary method: **Bisque** (reference-based; corrects gene-wise bias between scRNA and bulk; its estimates are
  meant for comparing samples, not as absolute proportions).
- Sensitivity method: **dtangle** (log scale, `data_type = "microarray-gene"`).
- Markers: top 50 per type (scanpy Wilcoxon vs rest, adj p < 0.05, log2FC > 1), restricted to genes measured in
  the bulk dataset.
- Bulk = gene-level matrices from phase 1 (one probe per gene, highest mean). Each dataset is deconvolved separately.
- A type counts as **resolvable** only if:
  1. in silico: leave-one-donor-out pseudobulk mixtures give Pearson r ≥ 0.8 between true and estimated fractions,
     for both methods; and
  2. on the real bulk: Bisque–dtangle Spearman r ≥ 0.5, in both datasets.
  - "Weak": (1) passes and (2) passes in one dataset only. Otherwise "not resolvable", and no claims are made.

**(a) Composition** (Bisque fractions):
- GSE36169: paired bald − haired difference, mean with 95% t-CI (df = 4).
- GSE90594: AGA − healthy, Welch 95% CI.
- BH across types within each dataset.
- Stability check: rerun with each reference donor left out (6 runs) and report the range.
- **n = 5 pairs is underpowered by definition: flagged, never called significant on that dataset alone.**

**(b) Cell-type-specific DE** with **TCA** (CRAN; chosen over bMIND because it needs no scRNA prior on the array
scale and handles covariates):
- GSE90594 only (n = 28), C1 = AGA status.
- W = Bisque fractions: DP / D_Fib / HF_ORS / Mast kept separate if resolvable, all other types merged into broad
  groups, k ≤ 6.
- Per-type marginal p-values, BH within each type.
- **GSE36169 is not estimable** (2k cell-type means/effects + 4 subject terms > 10 samples): stated, not run.

**(c) Targets KIT, BCHE, PIK3R1, ITPR1** (AR and PTGDS shown as context, not classified). For each target:
1. Which reference cell types express it, and each type's share of the bulk signal
   (mean CPM × mean haired/healthy fraction).
2. Bulk logFC before vs after adjusting for fractions:
   - GSE36169 paired limma `~ subject + status + fraction of the top-share type`;
   - GSE90594 limma `~ status + fractions of the resolvable types`.
3. TCA effect (GSE90594) in the top-share cell type.

Classification rule, checked in this order:
- **"composition"**: the top-share type's fraction moves in the gene's direction (CI excludes 0 in ≥1 dataset, same
  sign in both), and the adjusted logFC keeps < 50% of the effect in both datasets.
- **"within-cell"**: the adjusted logFC keeps ≥ 50% with adjusted p < 0.05 in ≥1 dataset, same sign in both.
- Else **"unresolved"**.

## 2026-12-10 — Deconvolution results (scripts 17–21, `results/deconv/`)

### Deviations from the fixed plan (all made before or independent of the balding-vs-haired comparison unless stated)
1. **Labelling rule revised once, before any deconvolution.**
   - Problem: the first rule (argmax of z-scored set scores) forces every label onto some cluster. It gave
     1,985 "dermal papilla" cells whose DP score was ≈0. It also left immune, smooth-muscle and doublet subclusters
     inside other compartments; scrublet called only 21 doublets.
   - New rule:
     - a specialised type needs an absolute score ≥ 0.3;
     - mixed subclusters are excluded (another compartment scores ≥ 0.3 and ≥ half the best);
     - mitochondria-dominated subclusters are excluded;
     - "Glands" becomes a level-1 compartment;
     - "Sebaceous" is added as a specialised keratinocyte type.
   - Known leftovers, kept as the rule says:
     - a sebaceous subcluster (MGST1, CYP4F8, ACSBG1; 857 cells) scores 0.298 and stays in Kc_basal;
     - Langerhans/T-cell subclusters (405 cells) stay in Kc_spinous;
     - sweat-gland myoepithelial cells were excluded as "mixed".
2. **Group-level resolvability added.** No requested type passed, so TCA used broad groups (as planned). Their
   resolvability was computed with the same criteria on summed fractions.
3. **GSE90594 adjustment in (c).** The planned covariate set (resolvable fine types) was empty. The rule therefore
   uses the top-share type's fraction, as for GSE36169; all broad groups is a secondary adjustment.
4. **Post-hoc marker check** (script 21, rule written in its header before running). Reason: the rule in (c)
   adjusts for fractions that are not resolvable. Limitation found afterwards: half of the mast top-10 "markers" are
   generic (FTH1, SRGN, LGALS3, GLUL, RPL36AL), which dilutes the mast proxy. Not re-tuned.
5. **Order of viewing.** The composition tests were printed in the same run as the resolvability check, so I saw
   them before resolvability was judged. The criteria were applied unchanged.
6. **Software.** harmonypy pinned to 0.0.10 (2.1 needs a C++ build that fails here). BisqueRNA installed from GitHub
   (no longer on CRAN). scikit-image and scikit-misc added for scrublet and HVG selection.

### Reference (GSE212447 healthy, 6 donors)
- Cells: 47,398 → 34,434 after QC → 34,413 after scrublet → **31,322** after excluding 1,712 mixed and 1,379
  low-quality cells.
- 13 types (cells): Kc_basal 6,540, Kc_spinous 5,087, D_Fib 4,271, Muscle_pericyte 3,208, T_NK 3,017,
  Myeloid 2,744, Vasc_endo 2,701, Mast 1,295, HF_ORS 952, Melanocytes 578, D_Sheath 433, Lymph_endo 393,
  Eccrine 103.
- **No dermal papilla population.** Of 5,199 fibroblast-compartment cells, 145 express ≥ 2 of
  HHIP/PTCH1/CORIN/SOX2/WIF1 (14 express ≥ 3). No subcluster scores above 0.045 even at Leiden resolution 3
  (exploration). DP cannot be deconvolved with this reference.
- No hair matrix/IRS type: the shaft and matrix keratins are not detected, so it is absent from the reference.

### Resolvability (`resolvability.csv`, `resolvability_groups.csv`)
- **Fine types: none "resolvable"; Melanocytes and Myeloid "weak".**
  - Bisque in silico is good for most types (r 0.82–0.97). The exceptions are **Mast (0.58)**, T_NK (0.69) and
    Eccrine (0.74).
  - dtangle is weaker (r 0.52–0.78 for HF_ORS, D_Sheath, Eccrine, Kc_basal, Kc_spinous, D_Fib).
  - The two methods often disagree on the real bulk, especially in GSE36169 (Spearman across only 10 samples).
- **Groups:**
  - **Fibroblast = resolvable** (in silico 0.87/0.84; agreement 0.58/0.88).
  - Epithelial, Immune, Melanocytes = weak.
  - Vascular = not resolvable.

### (a) Composition change (Bisque; percentage points, 95% CI)
| Unit | Resolvable? | GSE36169 bald − haired (5 pairs) | GSE90594 AGA − healthy (14 v 14) |
|---|---|---|---|
| **Fibroblast group** (13.6% haired) | **yes** | **+5.8 (4.5 to 7.2), p 0.0003** | **+5.2 (2.7 to 7.7), p 0.0002** |
| Epithelial group (43%) | weak | −9.0 (−16.6 to −1.4), p 0.03 | −9.1 (−14.1 to −4.2), p 0.001 |
| Melanocytes (1.0%) | weak | +1.9 (0.1 to 3.6), p 0.04 | +1.9 (0.7 to 3.1), p 0.003 |
| Immune group | weak | +1.8 (−9.2 to 12.8) | +2.9 (−0.9 to 6.6) |
| Vascular group | no | −0.5 (−7.8 to 6.7) | −0.9 (−3.6 to 1.8) |
| HF_ORS (fine) | no | −7.3 (−12.5 to −2.0) | −4.3 (−7.4 to −1.1) |
| Mast (fine) | no | −1.3 (−10.0 to 7.4) | +0.2 (−3.6 to 4.0) |

- Stability: leaving out each reference donor keeps the sign for every group. Among fine types, the sign flips only
  for T_NK, Eccrine, Mast and Vasc_endo.
- Reading:
  - More fibroblasts and fewer follicle/epithelial cells in balding scalp, the same in two independent datasets.
    This fits follicle miniaturisation and perifollicular fibrosis.
  - Melanocytes roughly double from a ~1% base. That is plausible for sun-exposed bald scalp, but the estimate is
    only "weak".
  - Mast-cell numbers cannot be estimated reliably.
  - GSE36169 alone (5 pairs) is underpowered.

### (b) Cell-type-specific DE (TCA, GSE90594 only)
- Units: Epithelial, Fibroblast, Vascular, Immune, Melanocytes; 17,130 genes.
- **No gene reaches FDR < 0.05 in any resolvable or weak unit** (1 gene in Vascular, which is not resolvable).
- Calibration on 5 label permutations: 5.0–6.1% of p < 0.05, 0 FDR hits. The method behaves, but n = 28 cannot
  detect cell-type-specific changes.
- Dermal papilla is absent from the reference; D_Fib, HF_ORS and Mast are not resolvable as separate types, so none
  of the requested cell types gets CTS-DE. GSE36169 is not estimable.

### (c) Shortlist targets: composition or within-cell? (`targets_composition.csv`, `targets_marker_proxy.csv`)
| Gene (drugs) | Main expressing cells (share of bulk signal) | Pre-set rule | Post-hoc marker check | Verdict |
|---|---|---|---|---|
| KIT (avapritinib, dasatinib) | Mast 83–86%, melanocytes 10–13% | within-cell, **unreliable** (mast fraction not resolvable) | mast top-10 median 0.22/0.17 vs KIT 0.82/0.54 (not composition by the rule); canonical mast genes TPSAB1/CPA3/MS4A2/HDC +0.53–0.67 in GSE90594 (FDR ≤ 0.02), +0.11–0.43 n.s. in GSE36169; melanocyte markers +0.45/+0.23 | **unresolved**: likely partly more mast cells/melanocytes, partly more KIT per cell |
| BCHE (rivastigmine, tacrine) | D_Fib 61–62% | within-cell (retained 0.30 in GSE36169, n.s.; 0.98 in GSE90594, p 0.002) | fibroblast markers rise 94%/69% as much as BCHE | **conflicting, leaning composition** (fibroblast expansion) |
| PIK3R1 (alpelisib, copanlisib) | broad: T/NK 34–36%, D_Fib 20–21% | within-cell (GSE90594 p 0.003; GSE36169 n.s.) | T/NK and fibroblast markers rise as much | **unresolved; small effect (logFC 0.2) consistent with composition** |
| ITPR1 (caffeine) | vascular endothelium 28%, smooth muscle 26% | within-cell (retained 0.8–1.0; GSE90594 p 0.007) | vascular/muscle markers do not move | **within-cell, weak** (small effect; vascular fractions not resolvable) |
| AR (context) | D_Fib 34%, Kc_basal 29% (no DP in the reference) | unresolved | fibroblast markers rise more than AR | small AR rise tracks fibroblast expansion; the DP–AR question is untestable here |
| PTGDS (context) | D_Fib 96% | within-cell (retained 0.75/0.93; adj p 0.03/0.0008) | fibroblast markers +0.39–0.65 vs PTGDS +0.97–1.65 | **within-cell beyond composition** (the Garza 2012 PGD2 finding holds per cell) |

- TCA effects for the targets in their group: all n.s. (p 0.26–0.82).

### Status
Phase 3b fallback done. Every claim above rests on n = 5 pairs + 14 v 14 and one healthy reference. Phase 4 not
started.

## 2026-12-10 — Track A update: plan (fixed before any local-WTCS result; scripts 22–25)
User decisions: CLUE is skipped (its free access is for non-profit academics only; the user is not eligible). The
local CMap-style computation becomes the primary Track A result; the web methods become secondary.

**Agent-run web results (provenance).** A separate agent ran iLINCS and L2S2 (SigCom LINCS was down: HTTP 503 and
time-outs) on 2026-12-11 UTC with the same `top150_up/down.txt` lists, and left its outputs in `data/raw/trackA/`
(README, iLINCS and L2S2 compound tables, their comparison, gene coverage). I did not rerun those queries. The files
are read as data only; md5 sums go to `results/trackA/web_methods_provenance.csv`. Caveats copied from that README:
iLINCS scored only the 29 landmark genes of the 300 (10 up, 19 down); L2S2 scored 293/300 genes (7 old symbols
missing) and returns only the top 1,000 reverser signatures; the agent also tried the local download but its
bandwidth was too low. All methods use LINCS L1000 data, so agreement between them is not independent evidence.

**Local data.** GEO GSE92742 Level 5 (473,647 signatures) + GSE70138 Level 5 (118,050), 12,328 genes, checked
against GEO's SHA512SUMS and the matrix shape (script 22). The system drive had 13 GB free, so the ~29 GB of
unpacked `.gctx` files live on drive D:, reached via a junction at `data/raw/LINCS/level5` (still under the
gitignored `data/`).

**Scoring (script 23), CMap 2017 conventions:**
- Gene space: BING genes (10,174). Query: the 150 up + 150 down genes (all in BING).
- Score: weighted KS ES (weight |z|) → WTCS (zero if the up and down ES have the same sign) → NCS (divided by the
  mean positive / |mean negative| WTCS of the same dataset × cell line) → compound score.
- Compound score: max-quantile (33rd vs 67th percentile) within a cell line, then across cell lines.
- Only compound signatures (`trt_cp`): 205,034 + 107,404 = 312,438.
- FDR: 200 random queries (150/150 random BING genes), scored and summarised the same way. p = the share of null
  compound scores ≤ observed, pooled within strata of number of cell lines. BH.
- **Local hit = reversal q < 0.05.**
- Self-test: the vectorised ES equals a brute-force running-sum ES; the sign convention was checked on synthetic
  mimic/reverse rows.
- Reading uses h5py on contiguous blocks; the matrix orientation is checked against cmapPy's `parse` on the first
  signatures.

**Cell-cycle / proliferation check.** Overlap of the query with MSigDB Hallmark sets (Enrichr "MSigDB_Hallmark_2020"):
- E2F targets: 0 up / 0 down.
- G2-M checkpoint: 0 up / 1 down (EFNA5).
- Mitotic spindle: 0 up / 3 down (NCK2, PALLD, TIAM1).
So the lists carry almost no cell-cycle genes, and removing them (planned "cc_removed" query) changes 4 of 300
genes. Any proliferation artefact would have to come from correlation with the proliferation axis, not from
cell-cycle genes in the query. Pre-specified checks:
1. Proliferation score per signature = mean z of the Hallmark E2F + G2-M genes. Report the Spearman correlation
   with WTCS, and the proliferation score of the top reversers vs all signatures.
2. Proliferation-adjusted analysis: WTCS residual after a linear fit on the proliferation score within dataset ×
   cell line, applied identically to the null.
3. cc_removed query, as asked.

Also run: the stable-genes query (5/5 leave-one-man-out, as in script 14), and signatures with TAS ≥ 0.2 only.

**Cross-method (script 24).**
- Compounds are matched by LINCS pert_id (local, L1000CDS2) or by normalised name (iLINCS, L2S2).
- "2+ methods" = top 100 of at least two of: local, iLINCS, L2S2, L1000CDS2 (its 35 compounds).
- **both_tracks changes definition:** it was "in the L1000CDS2 top 50"; it is now "Track B drug with local reversal
  q < 0.05". Script 15 now runs after 22–24.

**KIT/ABL class.**
- Membership: ChEMBL-curated inhibitory mechanism on any target containing KIT (P10721) or ABL1 (P00519): 50
  molecules, 17 approved. Matched to LINCS by InChIKey skeleton or name.
- Test: one-sided Mann–Whitney, class vs all other compounds, for the main, cc_removed, proliferation-adjusted and
  TAS analyses.
- Membership is fixed by ChEMBL before scoring. The ABL1 side includes umbralisib (ChEMBL annotation) and
  asciminib.

**Literature (script 25).** PubMed counts for every approved class member (hair, alopecia, hair growth,
pigmentation, mast cells, AGA), plus the top 5 'Best Match' papers per query; background queries: mast cells in
AGA, KIT/SCF and hair, TKIs and hair.

## 2026-12-10 — Track A update: results (scripts 22–25, `results/trackA/`)

### Fixes and deviations
- **Bug caught by a guard, no results affected.** GSE92742 and GSE70138 store the 12,328 genes in different orders.
  The first full run stopped on the gene-order assert. Columns are now mapped by Entrez ID in each file.
- **Deviation: compound = LINCS pert_iname, not pert_id.** The first table listed some drugs twice under different
  BRD ids (sunitinib, sorafenib, tozasertib, BI-2536). 21,299 pert_ids become 20,547 compounds. The FDR result is
  the same before and after (0 hits).
- **Added, descriptive only (no FDR):** each compound's best single-signature NCS and its rank. The web methods rank
  compounds this way, so it allows a like-for-like comparison. It favours compounds with many signatures
  (Spearman of n_signatures vs best-signature rank = −0.61).
- **KIT/ABL class members take the ChEMBL identity of their class match.** LINCS sorafenib's InChIKey resolves to a
  separate, unapproved ChEMBL record (CHEMBL164433).

### Data
- Both Level 5 files match GEO's SHA-512 sums and expected shapes (`data/raw/LINCS/level5/MANIFEST.tsv`):
  - GSE92742: 21.3 GB gz, 23.4 GB unpacked.
  - GSE70138: 5.4 GB gz, 5.8 GB unpacked.
- Download: 8 parallel connections, ~19 MB/s, 37 min.
- Scored: 312,438 compound signatures, 20,547 compounds, 83 cell lines.

### Primary result: local WTCS (`wtcs_summary.txt`, `wtcs_compounds.csv`)
- **0 of 20,547 compounds reach reversal q < 0.05.** Same in the cell-cycle-removed, stable-genes and
  proliferation-adjusted analyses.
- TAS ≥ 0.2 subset: 4 of 12,384 pass. None is an approved drug (ChEMBL: dolastatin-10 reached phase 2 at most;
  the other three have no approved ChEMBL record):
  - dolastatin-10 (cytotoxic tubulin binder);
  - ARG-A1-2;
  - BRD-M33077182;
  - BRD-K79251086.
- p-value tail (main analysis): p < 0.01 for 214 compounds (205 expected under the null); p < 0.001 for 48 (21
  expected). A slight excess in the extreme tail, nothing that survives FDR.
- The top of the ranking is mostly unnamed BRD compounds with 1–3 signatures:
  - 40 of the top 100 have their best signature in VCaP (a prostate cancer line);
  - 38 of the top 100 were measured in a single cell line (22% of all compounds).
- 55% of signatures have WTCS = 0 (the up-set and down-set ES have the same sign). As a result, the
  max-quantile summary gives 0 to many compounds with many signatures (imatinib, nilotinib, sunitinib, ...: all
  tied at rank 6,172).
- **Reading:** no LINCS compound reverses the 150/150 balding signature more than random 150/150 gene sets do.
  Track A provides no FDR-controlled candidate. The ranking is exploratory only.

### Proliferation / cell-cycle check
- The query carries almost no cell-cycle genes: 0 up and 4 down (EFNA5, NCK2, PALLD, TIAM1). Removing them leaves
  compound scores almost unchanged (Spearman 0.948; top-100 overlap 88).
- Correlation of WTCS with the signature's proliferation score:
  - Spearman ρ = 0.105 over all signatures;
  - random queries: median −0.011, 95% range −0.219 to 0.229; 17% of random queries are ≥ 0.105.
  - So the link to proliferation is not unusual for a query of this size.
- Top 100 reversers: the median proliferation score of their reversing signatures is −0.05 (all signatures: 0.00).
  Only 3 of 100 fall below the 5th percentile (−0.71).
- The proliferation-adjusted ranking is close to the main one (Spearman 0.854; top-100 overlap 53). It has more
  small p-values (p < 0.01: 771 vs 205 expected), but still 0 at q < 0.05.
- **Conclusion:** the local result is not driven by proliferation or cell-cycle genes. No further rerun was
  needed beyond the pre-specified cell-cycle-removed query.

### Web methods, folded in as secondary (`compounds_combined.csv`, `web_methods_provenance.csv`)
- Not matched to a LINCS name: 44 of iLINCS's top 100 (it uses other identifiers, e.g. BSPBIO_…, CHEMBL…) and 12
  of L2S2's top 100.
- 11 compounds are in the top 100 of 2+ methods:

  | Compound | Class | Local rank (q) |
  |---|---|---|
  | BRD-K34007913 | — | #12 (q 0.40) |
  | colchicine | antimitotic | #71 (q 0.40) |
  | MG-132 | proteasome inhibitor | #280 |
  | PHA-793887 | CDK inhibitor | #568 |
  | nocodazole | antimitotic | #2,973 |
  | vorinostat | HDAC inhibitor | #3,467 |
  | BI-2536 | PLK1 inhibitor | #4,552 |
  | ABT-751 | antimitotic | #6,172 |
  | tozasertib | Aurora kinase inhibitor | #6,172 |
  | doramapimod | p38 inhibitor | #6,172 |
  | DG-041 | EP3 antagonist | #6,172 |

- Their best signatures by our proliferation score:
  - antiproliferative: PHA-793887 −0.93, vorinostat −0.75, MG-132 −0.55;
  - near 0: the others.
- **Reading:** the cross-method overlap is a generic antimitotic/kinase/HDAC pattern. These methods share the
  LINCS data, so their agreement is not independent, and the local full-signature run does not support them.

### KIT/ABL class (`kit_abl_class.csv`)
- 50 ChEMBL class molecules, 30 of them in LINCS.
- Class vs all other compounds (one-sided Mann–Whitney):

  | Analysis | p | P(class < other) |
  |---|---|---|
  | main | 0.88 | 0.56 |
  | cell-cycle removed | 0.97 | |
  | proliferation-adjusted | 0.70 | |
  | TAS ≥ 0.2 | 0.71 | |
  | stable genes | 0.90 | |

  **No class signal.**
- Individual drugs:
  - **imatinib:** 266 signatures; summary score 0 (rank 6,172, tied). Its best signature (NCS −1.50, A549) ranks
    #231 by best signature, which matches iLINCS ranking one imatinib signature first (on 29 landmark genes).
    But only 6.8% of its signatures have NCS < −1, below the 8.8% base rate across all signatures
    (signature-weighted mean of `frac_sigs_ncs_below_-1`). That best signature is not antiproliferative
    (proliferation score +0.09).
  - **nilotinib:** summary 0 (#6,172); best signature #532.
  - **bosutinib:** #2,469; best signature #227.
  - **dasatinib:** #20,420 of 20,547, among the strongest *mimickers* (score +1.12).
  - **avapritinib:** not in LINCS (approved 2020, after the L1000 data).
- **Conclusion:** the KIT/ABL class seen in the web methods does not hold in the local run.

### Track B drugs in LINCS (`trackB_drugs_in_lincs.csv`)
- 28 of 34 Track B drugs are in LINCS. None reaches local q < 0.05, so **both_tracks = none**.
- The shortlist is unchanged: same 7 drugs in the same order. None of the 7 was both-tracks under the old
  L1000CDS2 rule either.
- Shortlist drugs in the local run:
  - caffeine #18,160, rivastigmine #17,840 and dasatinib #20,420: on the mimic side;
  - alpelisib #13,630;
  - tacrine #6,172.
- Track A has no working positive control. AR antagonists do not reverse the signature either: bicalutamide
  #13,300, enzalutamide #6,172 (tied), nilutamide #1,221. Most LINCS cell lines are cancer lines in which
  androgen signalling is not the main driver.

### Literature: KIT/ABL inhibitors (script 25; `kit_literature.csv`, `kit_literature_papers.csv`)
- PubMed counts, in the order hair / alopecia / hair growth / pigmentation / mast cells:

  | Drug | Hair | Alopecia | Hair growth | Pigmentation | Mast cells |
  |---|---|---|---|---|---|
  | imatinib | 52 | 27 | 5 | 151 | 341 |
  | sorafenib | 111 | 102 | 2 | 40 | 21 |
  | sunitinib | 32 | 22 | 1 | 40 | 24 |
  | nilotinib | 23 | 16 | 1 | 19 | 27 |
  | pazopanib | 23 | 10 | 1 | 49 | 5 |
  | dasatinib | 18 | 10 | 2 | 25 | 70 |
  | avapritinib | 3 | 3 | 0 | 4 | 126 |

  "drug AND androgenetic alopecia": 0 hits for all 17 approved class drugs.
- **Biology (brief):** KIT is the receptor that melanocytes (pigment cells) need. Loss of KIT causes piebaldism.
  Blocking it therefore changes skin and hair colour.
- Key papers (titles reviewed). **Pigment changes, in both directions:**
  - imatinib-induced hyperpigmentation (PMID 39282527);
  - imatinib-induced generalized vitiligo (35285938);
  - hair repigmentation with nilotinib (NEJM 2022, 35929831; also 40257297);
  - dasatinib hypopigmentation of skin and hair (37698254);
  - avapritinib hair colour changes (35430113);
  - pazopanib "zebra" hair depigmentation (40306548).
- **Hair-follicle adverse events:**
  - nilotinib keratosis pilaris (27194977) and lichen planopilaris, a scarring alopecia (33937983, 39420544);
  - inflammatory non-scarring alopecia with nilotinib (23552567);
  - "Pazopanib-induced alopecia, an underestimated toxicity?" (26029668);
  - a 2023 review of medications associated with alopecia that mentions imatinib (37268392).
- **Hair growth:** no report of a KIT/ABL inhibitor growing hair, and none in AGA. The nearest is a senolytic
  paper returned by the dasatinib query: depleting senescent cells restored hair-follicle inductive properties
  (Aging Cell 2025, 39614601). That is a senescence mechanism, not KIT.
- **Mast cells in AGA:** 13 PubMed papers in total. Among them:
  - "Dermal fibrosis in male pattern hair loss: a suggestive implication of mast cells" (2008, 18286292);
  - comparative histopathology of male-pattern baldness (1988, 3214816);
  - mast-cell infiltration distinguishes fibrosing alopecia in a pattern distribution from AGA (2026, 42902517);
  - a 2026 review on inflammation–fibrosis coupling in AGA (42877598).
- **Reading:** there is no evidence of benefit in AGA. The documented on-target effect in skin is depigmentation,
  which makes topical KIT inhibition on the scalp a plausible hair-greying risk. KIT's Track B rationale (KIT up
  in balding scalp) was already flagged as possibly a mast-cell composition effect (deconvolution entry above).

### Status
- Track A done with CLUE skipped: primary = local WTCS (no FDR hits), secondary = web methods.
- Shortlist unchanged.
- Phase 4 not started.

## 2026-12-10 — Project status and git history (user)
- **Status:** bulk-data phase closed with a null LINCS result (Track A: 0 compounds at FDR < 0.05). Waiting for
  human AGA single-cell data with dermal papilla cells. The only candidate found, Li 2026, is under GSA-Human
  controlled access. README gets a "Current status" section.
- **Phase 4 (validation) not started**, per the user.
- **Git history rewritten (user request):** the 14 commits authored and committed as "Unessc0" now show
  "Youness Enattah". The e-mail (GitHub noreply), dates, messages and file contents are unchanged. Commit hashes
  changed and the branch was force-pushed. No file in the repository refers to a commit hash.
