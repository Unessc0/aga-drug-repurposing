# gse36169_de.R — shared GSE36169 analysis, used by 02_de_GSE36169.R and 06_loo_GSE36169.R.
# Not run directly. Caller must have loaded: affy, limma, hgu133a.db, AnnotationDbi, GEOquery.

gse36169_samples <- function(raw = "data/raw/GSE36169") {
  # sample sheet from GEO metadata (not from file names)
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
  samples$cel <- unname(cels[samples$gsm])
  samples
}

# Full pipeline on the given samples (all 10, or a subset of whole pairs):
# RMA -> filter -> annotate -> paired limma -> one probe per gene -> BH.
gse36169_de <- function(samples, verbose = TRUE) {
  say <- function(...) if (verbose) cat(...)
  ab <- ReadAffy(filenames = samples$cel, sampleNames = samples$gsm)
  expr <- exprs(rma(ab, verbose = FALSE))
  say("RMA matrix:", nrow(expr), "probesets x", ncol(expr), "arrays\n")

  # drop Affymetrix control probes, filter low expression
  min_n <- min(table(samples$status))     # size of the smaller group (5 for the full data)
  expr <- expr[!grepl("^AFFX", rownames(expr)), ]
  thr <- quantile(expr, 0.25)
  expr <- expr[rowSums(expr > thr) >= min_n, ]
  say("After filter (>", round(thr, 2), "in >=", min_n, "arrays):", nrow(expr), "probesets\n")

  # annotation: probe -> Entrez / symbol; drop ambiguous probes
  ent <- mapIds(hgu133a.db, rownames(expr), "ENTREZID", "PROBEID", multiVals = "list")
  n_genes <- lengths(lapply(ent, function(v) unique(na.omit(v))))
  say("Probes with no gene:", sum(n_genes == 0), " mapping to >1 gene:", sum(n_genes > 1), "\n")
  expr <- expr[n_genes == 1, ]
  entrez <- vapply(ent[rownames(expr)], function(v) unique(na.omit(v))[1], "")
  symbol <- mapIds(hgu133a.db, rownames(expr), "SYMBOL", "PROBEID", multiVals = "first")

  # limma, paired design: each man is his own control
  subject <- factor(samples$subject)
  status  <- factor(samples$status, levels = c("Haired", "Bald"))
  fit <- eBayes(lmFit(expr, model.matrix(~ subject + status)), trend = TRUE, robust = TRUE)
  tt  <- topTable(fit, coef = "statusBald", number = Inf, sort.by = "none")
  tt$probe <- rownames(tt); tt$entrez <- entrez[tt$probe]; tt$symbol <- symbol[tt$probe]

  # one probe per gene: highest average expression (independent of the test result)
  tt <- tt[order(tt$entrez, -tt$AveExpr), ]
  tt <- tt[!duplicated(tt$entrez), ]
  tt$adj.P.Val <- p.adjust(tt$P.Value, "BH")   # FDR over genes, not probes
  tt <- tt[order(tt$P.Value), c("entrez", "symbol", "probe", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  list(tt = tt, expr = expr, entrez = entrez, symbol = symbol, fit = fit, status = status)
}
