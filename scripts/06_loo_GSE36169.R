# 06_loo_GSE36169.R — leave-one-man-out: rerun the whole GSE36169 analysis 5 times,
# each time without one man's two arrays (RMA, filter and limma all redone on the 8 remaining arrays).
# Input : data/raw/GSE36169/
# Output: results/loo/GSE36169_drop_S<k>_limma.csv   (same format as results/de/GSE36169_limma.csv)
# Run from project root:  Rscript scripts/06_loo_GSE36169.R
source("renv/activate.R")
suppressPackageStartupMessages({
  library(affy); library(limma); library(hgu133a.db); library(AnnotationDbi); library(GEOquery)
})
source("scripts/R/gse36169_de.R")
dir.create("results/loo", recursive = TRUE, showWarnings = FALSE)

samples <- gse36169_samples()
for (s in sort(unique(samples$subject))) {
  keep <- samples[samples$subject != s, ]
  res <- suppressMessages(gse36169_de(keep, verbose = FALSE))
  tt <- res$tt
  write.csv(tt, sprintf("results/loo/GSE36169_drop_%s_limma.csv", s), row.names = FALSE)
  cat(sprintf("drop %s: %d genes tested; FDR<0.05: %d up, %d down\n", s, nrow(tt),
              sum(tt$adj.P.Val < 0.05 & tt$logFC > 0), sum(tt$adj.P.Val < 0.05 & tt$logFC < 0)))
}
cat("done\n")
