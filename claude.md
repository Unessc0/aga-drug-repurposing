# Hair loss drug repurposing — CLAUDE.md

## Goal
Find approved drugs that could reverse the gene-expression pattern of
androgenetic alopecia (pattern baldness), using only public data.
I'm a software developer, not a biologist: explain biology briefly when it matters.

## Pipeline (current phase in bold)
1. **Build the balding signature: genes up/down in balding vs haired scalp**
2. Cross-check against baldness GWAS genes (UK Biobank, Hagenaars 2017)
3. Query LINCS/CMap for drugs that reverse the signature
4. Validate (minoxidil/finasteride-like hits should rank well), check PubMed/ClinicalTrials.gov
5. Write up (GitHub + bioRxiv preprint)

## Phase 1 tasks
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

## Rules
- Never invent or estimate results. If a download or step fails, say so.
- Every step is a script in `scripts/`, numbered and rerunnable from raw data.
  Raw data goes in `data/raw/` (gitignored), outputs in `results/`.
- Pin package versions (renv for R, requirements.txt for Python).
- Log every decision, result and dead end in `RESEARCH_LOG.md` with the date.
- Sample sizes are small: report effect sizes and FDR, and flag weak findings
  instead of overselling them.
- Use git and commit after each working step.
- Stop and summarize at the end of the phase. Don't start phase 2 unasked.