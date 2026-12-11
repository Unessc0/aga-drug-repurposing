# 19_deconv_fractions.R — cell-type fractions of the bulk scalp samples (GSE36169, GSE90594) from the healthy scalp
# single-cell reference (18_scref_build.py), plus part (a): composition change balding vs haired.
# Plan fixed in RESEARCH_LOG 2026-12-10 before results:
#   primary Bisque (reference-based; corrects gene-wise scRNA-vs-bulk bias; estimates are for comparing samples),
#   sensitivity dtangle (log scale, quantile-normalised together with the references, data_type microarray-gene);
#   markers = top 50 per type (reference_markers.csv) measured in the bulk dataset;
#   resolvable type = (1) leave-one-donor-out in-silico mixtures: Pearson r >= 0.8 for both methods, and
#                     (2) Bisque vs dtangle Spearman r >= 0.5 on the real bulk, in both datasets
#                     ("weak" if (1) and (2) in one dataset only; otherwise "not resolvable");
#   (a) GSE36169 paired bald - haired (t CI, df 4); GSE90594 AGA - healthy (Welch CI); BH within dataset;
#       stability: Bisque rerun leaving out each reference donor.
# Output: results/deconv/fractions_<GSE>_{bisque,dtangle}.csv, insilico.csv, resolvability.csv,
#         composition_change.csv, composition_loro.csv
suppressPackageStartupMessages({
  library(Matrix); library(Biobase); library(BisqueRNA); library(dtangle); library(limma); library(data.table)
})
set.seed(20261210)
OUT <- "results/deconv"; PROC <- "data/processed"

# ---------------- reference ----------------
cells <- fread(file.path(PROC, "scref/cells.csv"))
setnames(cells, 1, "cell")
genes_sc <- readLines(file.path(PROC, "scref/genes.txt"))
X <- as(t(readMM(file.path(PROC, "scref/sc_counts_markers.mtx"))), "CsparseMatrix")   # genes x cells
dimnames(X) <- list(genes_sc, cells$cell)
pb <- fread(file.path(PROC, "scref/pseudobulk_counts.csv.gz"))
pbm <- as.matrix(pb[, -1]); rownames(pbm) <- pb[[1]]
mk <- fread(file.path(OUT, "reference_markers.csv"))
types <- sort(unique(cells$cell_type))
donors <- sort(unique(cells$sample))
cat("reference:", ncol(X), "cells,", length(types), "types,", length(donors), "donors\n")

# ---------------- bulk (gene level: one probe per gene, highest mean, as in phase 1) ----------------
read_bulk <- function(gse) {
  e <- fread(file.path(PROC, paste0(gse, "_expr.csv")))
  s <- fread(file.path(PROC, paste0(gse, "_samples.csv")))
  m <- as.matrix(e[, s$gsm, with = FALSE]); rownames(m) <- e$probe
  e[, mean := rowMeans(m)]
  e <- e[!is.na(symbol) & symbol != ""][order(-mean)][!duplicated(symbol)]
  m <- m[e$probe, , drop = FALSE]; rownames(m) <- e$symbol
  list(log2 = m, samples = s)
}
bulk <- list(GSE36169 = read_bulk("GSE36169"), GSE90594 = read_bulk("GSE90594"))

markers_for <- function(genes_avail) {
  mm <- mk[names %in% genes_avail & names %in% genes_sc]
  mm[, .(names, cell_type)]
}

# ---------------- methods ----------------
run_bisque <- function(bulk_lin, keep_cells, marker_genes) {
  g <- intersect(marker_genes, rownames(bulk_lin))
  sc <- X[g, keep_cells, drop = FALSE]
  pd <- data.frame(cellType = cells$cell_type[match(keep_cells, cells$cell)],
                   SubjectName = cells$sample[match(keep_cells, cells$cell)], row.names = keep_cells)
  sc.eset <- ExpressionSet(assayData = as.matrix(sc), phenoData = AnnotatedDataFrame(pd))
  b.eset <- ExpressionSet(assayData = bulk_lin[g, , drop = FALSE])
  r <- suppressMessages(suppressWarnings(
    ReferenceBasedDecomposition(b.eset, sc.eset, markers = g, use.overlap = FALSE, verbose = FALSE)))
  t(r$bulk.props)   # samples x types
}
ref_log2cpm <- function(use_donors, genes) {
  cols <- grep(paste0("^(", paste(use_donors, collapse = "|"), ")\\|"), colnames(pbm), value = TRUE)
  cpm <- t(t(pbm[, cols, drop = FALSE]) / colSums(pbm[, cols, drop = FALSE]) * 1e6)
  log2(cpm[genes, , drop = FALSE] + 1)
}
run_dtangle <- function(mix_log2, use_donors, mm, data_type) {
  g <- intersect(intersect(rownames(mix_log2), rownames(pbm)), mm$names)
  ref <- ref_log2cpm(use_donors, g)
  Y <- normalizeBetweenArrays(cbind(mix_log2[g, , drop = FALSE], ref), method = "quantile")
  Y <- t(Y)
  ref_type <- sub("^[^|]+\\|", "", colnames(ref))
  pure <- lapply(types, function(t) nrow(mix_log2[g, , drop = FALSE]) * 0 + ncol(mix_log2) + which(ref_type == t))
  names(pure) <- types
  present <- vapply(pure, length, 1L) > 0
  mlist <- lapply(types[present], function(t) which(g %in% mm[cell_type == t]$names))
  names(mlist) <- types[present]
  r <- dtangle(Y, pure_samples = pure[present], markers = mlist, data_type = data_type)
  est <- r$estimates[seq_len(ncol(mix_log2)), , drop = FALSE]
  out <- matrix(0, nrow(est), length(types), dimnames = list(rownames(est), types))
  out[, colnames(est)] <- est
  out
}

# ---------------- (1) in-silico: leave-one-donor-out mixtures ----------------
pi_ref <- prop.table(table(cells$cell_type))[types]
mm_all <- markers_for(genes_sc)
sim <- list()
for (d in donors) {
  cd <- cells[sample == d]
  prof <- sapply(types, function(t) {                      # mean counts per cell of type t in the held-out donor
    cc <- cd[cell_type == t]$cell
    if (length(cc) < 3) return(rep(NA_real_, nrow(X)))
    Matrix::rowMeans(X[, cc, drop = FALSE])
  })
  avail <- colSums(is.na(prof)) == 0
  P <- t(sapply(1:30, function(i) {
    a <- 20 * as.numeric(pi_ref) + 0.2
    p <- rgamma(length(a), a); p[!avail] <- 0; p / sum(p)
  }))
  colnames(P) <- types
  prof[is.na(prof)] <- 0
  mix <- prof %*% t(P) * 1e4                               # genes x mixtures: sums of 10,000 cells
  colnames(mix) <- paste0(d, "_mix", 1:30)
  others <- setdiff(donors, d)
  b <- run_bisque(mix, cells[sample %in% others]$cell, mm_all$names)
  mix_log2 <- log2(t(t(mix) / colSums(mix) * 1e6) + 1)
  dt <- run_dtangle(mix_log2, others, mm_all, "rna-seq")
  sim[[d]] <- data.table(donor = d, mixture = rep(colnames(mix), length(types)), cell_type = rep(types, each = 30),
                         true = as.vector(P), bisque = as.vector(b[colnames(mix), types]),
                         dtangle = as.vector(dt[colnames(mix), types]))
}
sim <- rbindlist(sim)
fwrite(sim, file.path(OUT, "insilico.csv"))
insil <- sim[, .(r_bisque = cor(true, bisque), r_dtangle = cor(true, dtangle), mean_true = mean(true)), by = cell_type]

# ---------------- real bulk ----------------
res <- list(); agree <- list()
for (gse in names(bulk)) {
  B <- bulk[[gse]]; mmg <- markers_for(rownames(B$log2))
  cat(gse, ": markers measured", nrow(mmg), "of", nrow(mk), "\n")
  fb <- run_bisque(2^B$log2, cells$cell, mmg$names)
  fd <- run_dtangle(B$log2, donors, mmg, "microarray-gene")
  fwrite(data.table(gsm = rownames(fb), fb), file.path(OUT, paste0("fractions_", gse, "_bisque.csv")))
  fwrite(data.table(gsm = rownames(fd), fd), file.path(OUT, paste0("fractions_", gse, "_dtangle.csv")))
  agree[[gse]] <- data.table(dataset = gse, cell_type = types,
                             rho = sapply(types, function(t) suppressWarnings(cor(fb[, t], fd[B$samples$gsm, t], method = "spearman"))),
                             n_markers = sapply(types, function(t) sum(mmg$cell_type == t)))
  res[[gse]] <- list(fb = fb, B = B, mmg = mmg)
}
agree <- rbindlist(agree)
rv <- dcast(agree, cell_type ~ dataset, value.var = c("rho", "n_markers"))
rv <- merge(insil, rv, by = "cell_type")
rv[, insilico_ok := r_bisque >= 0.8 & r_dtangle >= 0.8]
rv[, n_agree := (rho_GSE36169 >= 0.5 & !is.na(rho_GSE36169)) + (rho_GSE90594 >= 0.5 & !is.na(rho_GSE90594))]
rv[, resolvable := fifelse(insilico_ok & n_agree == 2, "resolvable", fifelse(insilico_ok & n_agree == 1, "weak", "not resolvable"))]
fwrite(rv, file.path(OUT, "resolvability.csv"))
print(rv[, .(cell_type, mean_true = round(mean_true, 3), r_bisque = round(r_bisque, 2), r_dtangle = round(r_dtangle, 2),
             rho_GSE36169 = round(rho_GSE36169, 2), rho_GSE90594 = round(rho_GSE90594, 2), resolvable)])

# ---------------- (a) composition change ----------------
comp_test <- function(f, s, gse) {
  if (gse == "GSE36169") {
    w <- dcast(data.table(subject = s$subject, status = s$status, f[s$gsm, , drop = FALSE]), subject ~ status,
               value.var = types)
    rbindlist(lapply(types, function(t) {
      d <- w[[paste0(t, "_Bald")]] - w[[paste0(t, "_Haired")]]
      tt <- t.test(d)
      data.table(dataset = gse, design = "paired bald - haired (5 men)", cell_type = t,
                 mean_haired = mean(w[[paste0(t, "_Haired")]]), mean_balding = mean(w[[paste0(t, "_Bald")]]),
                 diff = mean(d), ci_low = tt$conf.int[1], ci_high = tt$conf.int[2], p = tt$p.value,
                 n_pairs_up = sum(d > 0))
    }))
  } else {
    a <- s$gsm[s$status == "AGA"]; h <- s$gsm[s$status == "Healthy"]
    rbindlist(lapply(types, function(t) {
      tt <- t.test(f[a, t], f[h, t])
      data.table(dataset = gse, design = "AGA - healthy (14 vs 14, unpaired)", cell_type = t,
                 mean_haired = mean(f[h, t]), mean_balding = mean(f[a, t]),
                 diff = mean(f[a, t]) - mean(f[h, t]), ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
                 p = tt$p.value, n_pairs_up = NA_integer_)
    }))
  }
}
cc <- rbindlist(lapply(names(res), function(g) comp_test(res[[g]]$fb, res[[g]]$B$samples, g)))
cc[, fdr := p.adjust(p, "BH"), by = dataset]

# stability: Bisque leaving out each reference donor
loro <- rbindlist(lapply(names(res), function(g) rbindlist(lapply(donors, function(d) {
  f <- run_bisque(2^res[[g]]$B$log2, cells[sample != d]$cell, res[[g]]$mmg$names)
  comp_test(f, res[[g]]$B$samples, g)[, .(dataset, cell_type, left_out = d, diff)]
}))))
fwrite(loro, file.path(OUT, "composition_loro.csv"))
st <- loro[, .(loro_min = min(diff), loro_max = max(diff), loro_same_sign = all(sign(diff) == sign(diff[1]))),
           by = .(dataset, cell_type)]
cc <- merge(cc, st, by = c("dataset", "cell_type"))
cc <- merge(cc, rv[, .(cell_type, resolvable)], by = "cell_type")
cc[, flag := fifelse(resolvable == "not resolvable", "not resolvable: no claim",
              fifelse(dataset == "GSE36169", "underpowered (5 pairs)", ""))]
setorder(cc, dataset, cell_type)
fwrite(cc, file.path(OUT, "composition_change.csv"))
print(cc[, .(dataset, cell_type, haired = round(mean_haired, 3), diff = round(diff, 3), ci_low = round(ci_low, 3),
             ci_high = round(ci_high, 3), p = signif(p, 2), fdr = signif(fdr, 2), loro_same_sign, resolvable)])
