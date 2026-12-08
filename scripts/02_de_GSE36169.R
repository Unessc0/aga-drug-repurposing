# 02_de_GSE36169.R — paired differential expression, bald vs haired scalp (Garza 2012).
# Input : data/raw/GSE36169/ (CEL files + series matrix, from 01_download.py)
# Output: results/de/GSE36169_limma.csv            gene-level DE table
#         data/processed/GSE36169_expr.csv          filtered probe-level expression (for PCA)
#         data/processed/GSE36169_samples.csv       sample sheet
# Run from project root:  Rscript scripts/02_de_GSE36169.R
source("renv/activate.R")
suppressPackageStartupMessages({
  library(affy); library(limma); library(hgu133a.db); library(AnnotationDbi); library(GEOquery)
})
dir.create("results/de", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
raw <- "data/raw/GSE36169"

# ---- sample sheet from GEO metadata (not from file names) ----
gse <- getGEO(filename = file.path(raw, "GSE36169_series_matrix.txt.gz"), getGPL = FALSE,
              returnType = "ExpressionSet")
pd <- pData(gse)
samples <- data.frame(
  gsm     = pd$geo_accession,
  title   = pd$title,
  subject = paste0("S", pd$`subject:ch1`),
  status  = pd$`haired or bald:ch1`
)
stopifnot(nrow(samples) == 10, all(table(samples$subject) == 2),
          all(table(samples$subject, samples$status) == 1))  # each man: 1 bald + 1 haired

cels <- list.files(file.path(raw, "raw_files"), pattern = "\\.CEL\\.gz$", full.names = TRUE)
names(cels) <- sub("_.*", "", basename(cels))
stopifnot(setequal(names(cels), samples$gsm))
# cross-check: file names say the same status as the GEO metadata
stopifnot(all(mapply(grepl, samples$status, basename(cels[samples$gsm]))))

# ---- RMA: background correction + quantile normalisation + probe-set summary (log2) ----
ab <- ReadAffy(filenames = cels[samples$gsm], sampleNames = samples$gsm)
eset <- rma(ab)
expr <- exprs(eset)
cat("RMA matrix:", nrow(expr), "probesets x", ncol(expr), "arrays\n")

# ---- drop Affymetrix control probes, filter low expression ----
expr <- expr[!grepl("^AFFX", rownames(expr)), ]
thr <- quantile(expr, 0.25)
keep <- rowSums(expr > thr) >= 5          # 5 = size of the smaller group
expr <- expr[keep, ]
cat("After filter (>", round(thr, 2), "in >=5 arrays):", nrow(expr), "probesets\n")

# ---- annotation: probe -> Entrez / symbol; drop ambiguous probes ----
ent <- mapIds(hgu133a.db, rownames(expr), "ENTREZID", "PROBEID", multiVals = "list")
n_genes <- lengths(lapply(ent, function(v) unique(na.omit(v))))
cat("Probes with no gene:", sum(n_genes == 0), " mapping to >1 gene:", sum(n_genes > 1), "\n")
expr <- expr[n_genes == 1, ]
entrez <- vapply(ent[rownames(expr)], function(v) unique(na.omit(v))[1], "")
symbol <- mapIds(hgu133a.db, rownames(expr), "SYMBOL", "PROBEID", multiVals = "first")

# ---- limma, paired design: each man is his own control ----
subject <- factor(samples$subject)
status  <- factor(samples$status, levels = c("Haired", "Bald"))
design  <- model.matrix(~ subject + status)
fit <- eBayes(lmFit(expr, design), trend = TRUE, robust = TRUE)
tt  <- topTable(fit, coef = "statusBald", number = Inf, sort.by = "none")
tt$probe <- rownames(tt); tt$entrez <- entrez[tt$probe]; tt$symbol <- symbol[tt$probe]

# one probe per gene: highest average expression (independent of the test result)
tt <- tt[order(tt$entrez, -tt$AveExpr), ]
tt <- tt[!duplicated(tt$entrez), ]
tt$adj.P.Val <- p.adjust(tt$P.Value, "BH")   # FDR over genes, not probes
tt <- tt[order(tt$P.Value), c("entrez", "symbol", "probe", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
write.csv(tt, "results/de/GSE36169_limma.csv", row.names = FALSE)

cat("Genes tested:", nrow(tt), "\n")
for (f in c(0.05, 0.1, 0.25)) cat(sprintf("FDR < %.2f: %d up, %d down\n", f,
  sum(tt$adj.P.Val < f & tt$logFC > 0), sum(tt$adj.P.Val < f & tt$logFC < 0)))

# for comparison only (not used downstream): same data analysed as if unpaired
fit_u <- eBayes(lmFit(expr, model.matrix(~ status)), trend = TRUE, robust = TRUE)
tu <- topTable(fit_u, coef = "statusBald", number = Inf)
cat("Unpaired model, probes at FDR < 0.05:", sum(tu$adj.P.Val < 0.05),
    "| paired model, probes at FDR < 0.05:",
    sum(topTable(fit, coef = "statusBald", number = Inf)$adj.P.Val < 0.05), "\n")

out <- data.frame(probe = rownames(expr), entrez = entrez, symbol = symbol, expr, check.names = FALSE)
write.csv(out, "data/processed/GSE36169_expr.csv", row.names = FALSE)
write.csv(samples, "data/processed/GSE36169_samples.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "results/de/GSE36169_sessionInfo.txt")
cat("done\n")
