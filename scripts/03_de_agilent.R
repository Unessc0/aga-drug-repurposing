# 03_de_agilent.R — differential expression for the two Agilent (GPL17077) datasets.
#   GSE90594: vertex scalp biopsies, 14 AGA men vs 14 healthy men (unpaired)
#   GSE78722: plucked hair roots, 6 AGA men x frontal / vertex / occiput (paired by man)
# Input : data/raw/<GSE>/ (FE txt files + series matrix), data/raw/GPL17077/GPL17077_platform.txt
# Output: results/de/<GSE>_limma.csv, data/processed/<GSE>_expr.csv, data/processed/<GSE>_samples.csv
# Run from project root:  Rscript scripts/03_de_agilent.R
source("renv/activate.R")
suppressPackageStartupMessages({ library(limma); library(GEOquery) })
dir.create("results/de", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# ---- platform annotation: probe -> Entrez ID / symbol ----
read_gpl <- function(path) {
  lines <- readLines(path)
  b <- grep("^!platform_table_begin", lines); e <- grep("^!platform_table_end", lines)
  tab <- read.delim(text = lines[(b + 1):(e - 1)], quote = "", colClasses = "character")
  tab <- tab[tab$CONTROL_TYPE == "FALSE", c("ID", "LOCUSLINK_ID", "GENE_SYMBOL")]
  tab$LOCUSLINK_ID <- trimws(tab$LOCUSLINK_ID)
  # keep probes with exactly one Entrez ID
  tab[tab$LOCUSLINK_ID != "" & !grepl("[^0-9]", tab$LOCUSLINK_ID), ]
}
gpl <- read_gpl("data/raw/GPL17077/GPL17077_platform.txt")
cat("GPL17077 probes with a single Entrez ID:", nrow(gpl), "\n")

# ---- shared preprocessing ----
load_agilent <- function(gse, samples, min_n) {
  files <- list.files(file.path("data/raw", gse, "raw_files"), pattern = "\\.txt\\.gz$", full.names = TRUE)
  names(files) <- sub("_.*", "", basename(files))
  stopifnot(setequal(names(files), samples$gsm))
  x <- read.maimages(files[samples$gsm], source = "agilent", green.only = TRUE,
                     other.columns = "gIsWellAboveBG", names = samples$gsm, verbose = FALSE)
  y <- backgroundCorrect(x, method = "normexp", offset = 16, verbose = FALSE)
  y <- normalizeBetweenArrays(y, method = "quantile")            # log2 scale
  is_ctrl <- y$genes$ControlType != 0
  is_expr <- rowSums(y$other$gIsWellAboveBG > 0) >= min_n
  y <- y[!is_ctrl & is_expr, ]
  y <- avereps(y, ID = y$genes$ProbeName)                        # duplicate spots -> one value
  cat(gse, ": kept", nrow(y), "probes (non-control, well above background in >=", min_n, "arrays)\n")
  y
}

gene_level <- function(tt, y) {
  tt$probe <- y$genes$ProbeName
  m <- match(tt$probe, gpl$ID)
  tt$entrez <- gpl$LOCUSLINK_ID[m]; tt$symbol <- gpl$GENE_SYMBOL[m]
  tt <- tt[!is.na(tt$entrez), ]
  tt <- tt[order(tt$entrez, -tt$AveExpr), ]                      # one probe per gene: highest mean
  tt <- tt[!duplicated(tt$entrez), ]
  tt$adj.P.Val <- p.adjust(tt$P.Value, "BH")
  tt[order(tt$P.Value), c("entrez", "symbol", "probe", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
}

report <- function(name, tt) {
  cat(name, ": genes tested", nrow(tt), "\n")
  for (f in c(0.05, 0.1, 0.25)) cat(sprintf("  FDR < %.2f: %d up, %d down\n", f,
    sum(tt$adj.P.Val < f & tt$logFC > 0), sum(tt$adj.P.Val < f & tt$logFC < 0)))
}

save_expr <- function(gse, y, samples) {
  m <- match(y$genes$ProbeName, gpl$ID)
  out <- data.frame(probe = y$genes$ProbeName, entrez = gpl$LOCUSLINK_ID[m], symbol = gpl$GENE_SYMBOL[m],
                    y$E, check.names = FALSE)
  write.csv(out, file.path("data/processed", paste0(gse, "_expr.csv")), row.names = FALSE)
  write.csv(samples, file.path("data/processed", paste0(gse, "_samples.csv")), row.names = FALSE)
}

pheno <- function(gse) {
  e <- getGEO(filename = file.path("data/raw", gse, paste0(gse, "_series_matrix.txt.gz")),
              getGPL = FALSE, returnType = "ExpressionSet")
  pData(e)
}

# ================= GSE90594: AGA vs healthy, unpaired =================
pd <- pheno("GSE90594")
s1 <- data.frame(gsm = pd$geo_accession, title = pd$title,
                 status = ifelse(pd$`disease state:ch1` == "alopecia", "AGA", "Healthy"))
stopifnot(sum(s1$status == "AGA") == 14, sum(s1$status == "Healthy") == 14)
y1 <- load_agilent("GSE90594", s1, min_n = 14)
status <- factor(s1$status, levels = c("Healthy", "AGA"))
fit1 <- eBayes(lmFit(y1, model.matrix(~ status)), trend = TRUE, robust = TRUE)
tt1 <- gene_level(topTable(fit1, coef = "statusAGA", number = Inf, sort.by = "none"), y1)
write.csv(tt1, "results/de/GSE90594_limma.csv", row.names = FALSE)
report("GSE90594 (AGA vs healthy)", tt1)
save_expr("GSE90594", y1, s1)

# ================= GSE78722: affected vs occiput, paired =================
pd <- pheno("GSE78722")
s2 <- data.frame(gsm = pd$geo_accession, title = pd$title,
                 subject = sub(" .*", "", pd$title), region = pd$`region:ch1`)
stopifnot(all(table(s2$subject, s2$region) == 1), nrow(s2) == 18)
y2 <- load_agilent("GSE78722", s2, min_n = 6)
region  <- factor(s2$region, levels = c("occiput", "frontal", "vertex"))
subject <- factor(s2$subject)
design2 <- model.matrix(~ 0 + region + subject)
colnames(design2) <- make.names(colnames(design2))
cm <- makeContrasts(affected = (regionfrontal + regionvertex) / 2 - regionocciput,
                    frontal  = regionfrontal - regionocciput,
                    vertex   = regionvertex - regionocciput, levels = design2)
fit2 <- eBayes(contrasts.fit(lmFit(y2, design2), cm), trend = TRUE, robust = TRUE)
tt2 <- gene_level(topTable(fit2, coef = "affected", number = Inf, sort.by = "none"), y2)
write.csv(tt2, "results/de/GSE78722_limma.csv", row.names = FALSE)
report("GSE78722 (frontal+vertex vs occiput)", tt2)
for (k in c("frontal", "vertex")) {
  tk <- gene_level(topTable(fit2, coef = k, number = Inf, sort.by = "none"), y2)
  write.csv(tk, sprintf("results/de/GSE78722_%s_vs_occiput_limma.csv", k), row.names = FALSE)
  report(sprintf("GSE78722 (%s vs occiput)", k), tk)
}
save_expr("GSE78722", y2, s2)

writeLines(capture.output(sessionInfo()), "results/de/agilent_sessionInfo.txt")
cat("done\n")
