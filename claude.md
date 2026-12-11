# Hair loss drug repurposing — CLAUDE.md

## Goal
Find approved drugs that could reverse the gene-expression pattern of
androgenetic alopecia (pattern baldness), using only public data.
I'm a software developer, not a biologist: explain biology briefly when it matters.

## Pipeline (current phase in bold)
1. Build the balding signature: genes up/down in balding vs haired scalp — done
2. Cross-check against baldness GWAS genes (UK Biobank, Hagenaars 2017 and newer) — done
3. Find candidate drugs, two tracks (A: LINCS/CLUE, B: target-based) — done (cleanup 2026-12-10: structural genes
   blocked both ways, venetoclax excluded). Track A update 2026-12-10: CLUE skipped (user not eligible); primary
   Track A = local CMap WTCS on LINCS Level 5 (scripts 22–24); web methods (L1000CDS2, agent-run iLINCS/L2S2) secondary
3b. Single-cell scalp data: search done (`results/sc_datasets/datasets.csv`); Luo 2026 dropped. Fallback done:
   deconvolution of GSE36169 + GSE90594 with the GSE212447 healthy reference (scripts 17–21, `results/deconv/`)
   **Status 2026-12-10: bulk-data phase closed (null LINCS result); waiting for AGA single-cell data with dermal
   papilla cells (Li 2026, GSA-Human controlled access).**
4. Validate (minoxidil/finasteride-like hits should rank well), check PubMed/ClinicalTrials.gov — not started, needs go-ahead
5. Write up (GitHub + bioRxiv preprint)

Results and decisions so far: `RESEARCH_LOG.md`.

## Phase 1 tasks (done)
- Download GEO dataset GSE36169 (Garza et al. 2012, Sci Transl Med: balding vs
  haired scalp from the same men). First confirm the dataset really is that study,
  and record the platform, sample count and pairing.
- Search GEO for 1–3 more human AGA datasets (scalp tissue or dermal papilla
  cells, balding vs non-balding). List them with sample sizes before using them.
- Differential expression with a paired design. Use R/Bioconductor `limma` for
  microarrays (the standard); Python for everything else.
- Output `results/signature.csv`: gene symbol, logFC, p-value, FDR, dataset.
- Also output the top 150 up and top 150 down genes as two plain lists
  (this is the input format LINCS/CLUE expects).
- Sanity checks: a PCA plot (do samples split by balding status or by person?),
  and do known genes (PTGDS for PGD2, AR, Wnt pathway genes) move in the expected direction?
- Leave-one-man-out on GSE36169: Jaccard of each top-150 list vs the original,
  flag genes that drop out without Subject 1.

## Phase 2 tasks (done)
- Published AGA GWAS loci (Hagenaars 2017 and newer, GWAS Catalog). Map loci to genes:
  nearest gene + skin eQTL evidence (GTEx).
- Report which signature genes overlap, with an enrichment test vs background genes.

## Phase 3 tasks: two tracks (done)
Track A — signature reversal (LINCS/CLUE):
- Query CLUE with `results/top150_up.txt` / `results/top150_down.txt`.
- Report how many signature genes are in CLUE's scored gene space (the L1000 "BING" genes),
  for the full consensus signature and for the lists.

Track B — target-based lookup:
- Inputs: the robust genes (FDR<0.05 in both datasets, same direction: `results/robust_genes.csv`)
  plus the GWAS genes (`results/gwas/gwas_genes.csv`).
- Look up approved drugs that act on them in Open Targets, DGIdb and ChEMBL.
- Match the drug's action to the gene's direction: genes up in balding need inhibitors/antagonists,
  genes down in balding need activators/agonists. GWAS alone gives no direction; say so.
- Gene set = robust genes + the 65 GWAS-overlap genes + AR (forced positive control). Structural/keratin
  genes (KRT*, KRTAP*, TCHH, ...) are never targets for "activate".
- Positive control: AR antagonists (bicalutamide, clascoterone) must rank in the top 10% of Track B; else stop and debug.
- Rank by evidence: GWAS + expression > expression only; direction must match.
- Output `results/shortlist.csv`: top 10 approved drugs with target(s), tier, direction check, both-tracks flag,
  PubMed hair/skin hits + 1 key paper, topical use.
- CLUE is not used (free access is non-profit academic only; the user is not eligible). Track A primary = local
  WTCS (script 23); both-tracks flag = Track B drug with local reversal q < 0.05 (script 24).

## Environment notes
- R 4.6.2 is installed per-user and not on PATH:
  `C:\Users\cernu\AppData\Local\Programs\R\R-4.6.2\bin\Rscript.exe`. Python: `.venv`.
- This shell sets `SSLKEYLOGFILE`, which crashes Python's HTTPS on Windows: unset it before running Python.
  `uv pip` needs `--system-certs`.
- Full rerun: `RSCRIPT=<path above> bash scripts/run_all.sh`.
- C: is nearly full. LINCS Level 5 `.gctx` files (~29 GB) live on D:\aga-drug-repurposing-data\LINCS_level5,
  linked as `data/raw/LINCS/level5` (junction).
- Python file edits from the shell: use `-X utf8` (the Windows default encoding corrupts non-ASCII text).

## Rules
- Never invent or estimate results. If a download or step fails, say so.
- Every step is a script in `scripts/`, numbered and rerunnable from raw data.
  Raw data goes in `data/raw/` (gitignored), outputs in `results/`.
- Pin package versions (renv for R, requirements.txt for Python).
- Log every decision, result and dead end in `RESEARCH_LOG.md` with the date.
- Sample sizes are small: report effect sizes and FDR, and flag weak findings
  instead of overselling them.
- Use git and commit after each working step.
- Stop and summarize at the end of each phase. Don't start the next phase unasked.
