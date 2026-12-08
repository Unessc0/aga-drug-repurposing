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
