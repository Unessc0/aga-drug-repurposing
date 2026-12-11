#!/usr/bin/env bash
# Rerun phase 1 end-to-end from raw data. Run from the project root:  bash scripts/run_all.sh
# Override interpreters with RSCRIPT=... PY=... if they are not on PATH.
set -euo pipefail
RSCRIPT=${RSCRIPT:-Rscript}
if [ -z "${PY:-}" ]; then
  if [ -x .venv/Scripts/python.exe ]; then PY=.venv/Scripts/python.exe; else PY=.venv/bin/python; fi
fi
unset SSLKEYLOGFILE   # if set, it crashes Python's OpenSSL on Windows

"$RSCRIPT" scripts/00_setup_r.R        # restore pinned R packages (renv.lock)
"$PY" scripts/01_download.py           # raw GEO + LINCS files -> data/raw/
"$RSCRIPT" scripts/02_de_GSE36169.R    # Affymetrix, paired limma
"$RSCRIPT" scripts/03_de_agilent.R     # Agilent datasets, limma
"$PY" scripts/04_signature.py          # consensus signature + CLUE lists
"$PY" scripts/05_sanity_checks.py      # PCA + known genes
"$RSCRIPT" scripts/06_loo_GSE36169.R   # leave-one-man-out reruns of GSE36169
"$PY" scripts/07_loo_signature.py      # list stability (Jaccard)
# phase 2
"$PY" scripts/08_gwas_download.py      # GWAS Catalog, GENCODE, GTEx eQTLs -> data/raw/ (cached)
"$PY" scripts/09_gwas_genes.py         # SNPs -> loci -> nearest / skin-eQTL genes
"$PY" scripts/10_gwas_enrichment.py    # overlap with signature + enrichment tests
# phase 3 (API results are cached in data/raw/; delete the caches to re-query live databases)
"$PY" scripts/11_trackB_genes.py       # Track B gene set
"$PY" scripts/12_trackB_download.py    # ChEMBL, Open Targets, DGIdb
"$PY" scripts/13_trackB_rank.py        # direction check, ranking, positive-control gate (exit 2 = gate failed)
"$PY" scripts/14_trackA_lincs.py       # LINCS reversal query (L1000CDS2), coverage, cell lines
# Track A primary (local CMap WTCS); 22 needs ~55 GB free under data/raw/LINCS/level5 (a junction/symlink to a
# larger drive is fine) and ~30 min at ~20 MB/s; 23 takes ~45 min
"$PY" scripts/22_lincs_level5_download.py  # GSE92742 + GSE70138 Level 5 gctx, SHA-512 checked
"$PY" scripts/23_trackA_wtcs.py            # WTCS -> NCS -> compound scores, random-query FDR, proliferation checks
"$PY" scripts/24_trackA_combine.py         # + L1000CDS2, agent-run iLINCS/L2S2; KIT/ABL class; both-tracks flag
"$PY" scripts/25_kit_literature.py         # PubMed: KIT/ABL inhibitors x hair, pigmentation, mast cells
"$PY" scripts/15_shortlist.py              # top 10 + PubMed + topical (runs after 24: uses its both-tracks flag)

# phase 3b: single-cell dataset search (search only; cached in data/raw/sc_search/)
"$PY" scripts/16_sc_dataset_search.py  # GEO, CELLxGENE, PubMed/Europe PMC, SRA run info, curated table

# phase 3b fallback: deconvolution of the bulk datasets with a healthy-scalp single-cell reference
"$PY" scripts/17_scref_download.py         # GSE212447 healthy samples (6 x 10x matrices)
"$PY" scripts/18_scref_build.py            # QC, Harmony, clustering, labels, markers, pseudobulks (cache in data/processed/scref)
"$RSCRIPT" scripts/19_deconv_fractions.R   # Bisque + dtangle fractions, resolvability, (a) composition change
"$RSCRIPT" scripts/20_deconv_ctsde.R       # (b) TCA cell-type-specific DE, (c) targets: composition vs within-cell
"$PY" scripts/21_deconv_markercheck_fig.py # post-hoc marker check for (c), figure
