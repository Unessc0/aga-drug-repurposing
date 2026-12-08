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
