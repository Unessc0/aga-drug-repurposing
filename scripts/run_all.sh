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
