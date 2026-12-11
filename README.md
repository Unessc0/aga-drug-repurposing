# Drug repurposing for androgenetic alopecia from public data

An open, fully scripted search for approved drugs that could reverse the gene-expression pattern of
androgenetic alopecia (AGA, male pattern baldness). It uses public data only. Every step is a numbered script.
Every decision, dead end and deviation is dated in [`RESEARCH_LOG.md`](RESEARCH_LOG.md).

**Status: exploratory.** This work is not peer-reviewed and has no wet-lab validation. Sample sizes are small, and
results are reported with effect sizes, confidence intervals and their limitations.

## Pipeline and main results

### 1. Bulk balding signature
Scripts `01`–`07`; outputs `results/signature.csv`, `results/top150_*.txt`.
- **GSE36169** (Garza et al. 2012): balding vs haired scalp from the same 5 men, paired limma. 325 genes at
  FDR < 0.05.
- **GSE90594**: 14 AGA vs 14 healthy scalps. 711 genes at FDR < 0.05.
- **GSE78722** gave no signal (4 genes) and was excluded.
- Replication: 96% of GSE36169's significant genes change in the same direction in GSE90594 (83% the other way
  round); Spearman ρ = 0.38 across 9,617 shared genes.
- Leave-one-man-out on GSE36169: the top-150 lists are moderately stable (Jaccard 0.66–0.88).
- Expected biology is present: PTGDS (PGD2 synthase) up; hair keratins down.

### 2. GWAS cross-check
Scripts `08`–`10`; outputs in `results/gwas/`.
- 1,211 AGA-associated SNPs (GWAS Catalog) → 381 loci → 523 nearest genes.
- The consensus signature overlaps them **1.7× more than expected** (65 vs 38.2 genes; Fisher p = 9×10⁻⁶;
  gene-length-matched permutation p < 10⁻⁴).
- Genes linked only through skin eQTLs are not enriched.

### 3. Drug ranking
Scripts `11`–`15`; outputs in `results/trackA/`, `results/trackB/`, `results/shortlist.csv`.
- **Target-based** (Open Targets, ChEMBL, DGIdb):
  - Approved drugs whose action opposes the direction of their target gene: 34 drugs.
  - AR antagonists (bicalutamide, clascoterone) rank 2nd of 34. AR was added to the gene set on purpose, so this
    checks the pipeline; it does not validate it independently.
- **Signature reversal** (LINCS L1000 via L1000CDS2): HDAC inhibitors dominate the top hits.
- The 7-drug shortlist is weak and is labelled as such in the log.

### 3b. Single-cell context
Scripts `16`–`21`; outputs in `results/sc_datasets/`, `results/deconv/`.
- **Dataset search:** human AGA single-cell datasets are few and small. Only one has dermal papilla (DP) cells
  together with paired and healthy samples.
- **Deconvolution:** the two bulk datasets were deconvolved with a healthy-scalp scRNA-seq reference
  (GSE212447, Ober-Reynolds et al. 2023).
  - Balding scalp has **more fibroblasts**: +5.8 and +5.2 percentage points in the two datasets, 95% CIs above
    zero.
  - It has fewer follicle epithelial cells. This estimate is less reliable.
  - The reference contains **no dermal papilla cells**, so DP-specific changes cannot be estimated from bulk data.

### 4. Validation
Not started.

## Reproduce

- **Requirements:** R 4.6 with renv (`renv.lock`); Python 3.12 (`requirements.txt`).
- **Run:** `RSCRIPT=/path/to/Rscript PY=/path/to/python bash scripts/run_all.sh`
- Raw data is downloaded by the scripts into `data/raw/` (not tracked).
- API responses are cached there too, so reruns are deterministic. Delete the caches to re-query live databases.

## Repository map

| Path | Contents |
|---|---|
| `scripts/` | numbered pipeline steps (`run_all.sh` runs them in order) |
| `results/` | all outputs (tables and figures) |
| `RESEARCH_LOG.md` | dated log: plans fixed before results, results, deviations, dead ends |
| `claude.md` | working instructions for the AI coding assistant used to write the code (Claude Code) |

## Data sources

All data are public:
- **Expression:** GEO (GSE36169, GSE90594, GSE78722, GSE212447).
- **Genetics:** NHGRI-EBI GWAS Catalog; GENCODE; GTEx.
- **Drugs:** ChEMBL (CC BY-SA 3.0), Open Targets, DGIdb.
- **Signatures:** LINCS L1000 / L1000CDS2.
- **Literature:** PubMed.

Please cite the original datasets when reusing derived results.

## License

Code: [MIT](LICENSE). Tables in `results/` derived from third-party databases keep their sources' terms (for
example ChEMBL-derived tables: CC BY-SA 3.0).
