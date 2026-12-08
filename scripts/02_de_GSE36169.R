# 02_de_GSE36169.R — paired differential expression, bald vs haired scalp (Garza 2012).
# Input : data/raw/GSE36169/ (CEL files + series matrix, from 01_download.py)
# Output: results/de/GSE36169_limma.csv            gene-level DE table
#         data/processed/GSE36169_expr.csv          filtered probe-level expression (for PCA)
#         data/processed/GSE36169_samples.csv       sample sheet
# Run from project root:  Rscript scripts/02_de_GSE36169.R
# The analysis itself lives in scripts/R/gse36169_de.R (shared with the leave-one-out script 06).
source("renv/activate.R")
suppressPackageStartupMessages({
  library(affy); library(limma); library(hgu133a.db); library(AnnotationDbi); library(GEOquery)
})
source("scripts/R/gse36169_de.R")
dir.create("results/de", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

samples <- gse36169_samples()
res <- gse36169_de(samples)
tt <- res$tt
write.csv(tt, "results/de/GSE36169_limma.csv", row.names = FALSE)

cat("Genes tested:", nrow(tt), "\n")
for (f in c(0.05, 0.1, 0.25)) cat(sprintf("FDR < %.2f: %d up, %d down\n", f,
  sum(tt$adj.P.Val < f & tt$logFC > 0), sum(tt$adj.P.Val < f & tt$logFC < 0)))

# for comparison only (not used downstream): same data analysed as if unpaired
fit_u <- eBayes(lmFit(res$expr, model.matrix(~ res$status)), trend = TRUE, robust = TRUE)
tu <- topTable(fit_u, coef = 2, number = Inf)
cat("Unpaired model, probes at FDR < 0.05:", sum(tu$adj.P.Val < 0.05),
    "| paired model, probes at FDR < 0.05:",
    sum(topTable(res$fit, coef = "statusBald", number = Inf)$adj.P.Val < 0.05), "\n")

out <- data.frame(probe = rownames(res$expr), entrez = res$entrez, symbol = res$symbol, res$expr,
                  check.names = FALSE)
write.csv(out, "data/processed/GSE36169_expr.csv", row.names = FALSE)
write.csv(samples[, c("gsm", "title", "subject", "status")], "data/processed/GSE36169_samples.csv",
          row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/de/GSE36169_sessionInfo.txt")
cat("done\n")
