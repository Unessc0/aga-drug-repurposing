# 00_setup_r.R — create the project-local R library (renv) and install pinned packages.
# Run once from the project root:  Rscript scripts/00_setup_r.R
# After the first run, renv.lock pins every version; others restore with renv::restore().

options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")

if (file.exists("renv.lock")) {
  renv::restore(prompt = FALSE)
} else {
  renv::init(bare = TRUE, bioconductor = TRUE, restart = FALSE)
  pkgs <- c(
    "bioc::limma",        # differential expression (moderated t-test)
    "bioc::affy",         # read Affymetrix CEL files, RMA normalisation
    "bioc::hgu133acdf",   # probe layout for GPL96 (HG-U133A)
    "bioc::hgu133a.db",   # probe -> gene symbol annotation for GPL96
    "bioc::AnnotationDbi",
    "bioc::GEOquery",     # read GEO series matrix files
    "data.table",
    "dtangle",            # deconvolution (sensitivity method), phase 3b fallback
    "TCA",                # cell-type-specific DE from bulk (tensor composition analysis)
    "cozygene/bisque"     # BisqueRNA (archived from CRAN): reference-based deconvolution
  )
  renv::install(pkgs, prompt = FALSE)
  renv::snapshot(type = "all", prompt = FALSE)
}
cat("R setup done\n")
