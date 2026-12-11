# 20_deconv_ctsde.R — parts (b) and (c) of the deconvolution fallback.
# (b) cell-type-specific DE with TCA, GSE90594 only (n = 28; GSE36169's 10 samples cannot fit 2k cell-type terms plus
#     4 subject terms). W = Bisque fractions; a requested type (D_Papilla, D_Fib, HF_ORS, Mast) is kept separate only
#     if it is resolvable (19_deconv_fractions.R); everything else is merged into broad groups (k <= 6).
#     Broad-group resolvability uses the same criteria on summed fractions. Calibration: TCA rerun on 5 label
#     permutations (expected 5% of p < 0.05).
# (c) KIT, BCHE, PIK3R1, ITPR1 (+ AR, PTGDS as context): which reference cell type carries each gene's bulk signal,
#     does that type's fraction move, and does the bulk logFC survive adjusting for it.
#     Rule (RESEARCH_LOG 2026-12-10): "composition" if the top-share type's fraction moves in the gene's direction
#     (CI excludes 0 in >= 1 dataset, same sign in both) and the adjusted logFC keeps < 50% of the effect in both
#     datasets; "within-cell" if the adjusted logFC keeps >= 50% with adjusted p < 0.05 in >= 1 dataset and the same
#     sign in both; else "unresolved".
# Output: results/deconv/resolvability_groups.csv, composition_change_groups.csv, tca_GSE90594.csv.gz,
#         tca_calibration.csv, targets_composition.csv
suppressPackageStartupMessages({ library(TCA); library(limma); library(data.table) })
set.seed(20261210)
OUT <- "results/deconv"; PROC <- "data/processed"
GROUPS <- list(Epithelial = c("Kc_basal", "Kc_spinous", "HF_ORS", "Eccrine"), Fibroblast = c("D_Fib", "D_Sheath"),
               Vascular = c("Vasc_endo", "Lymph_endo", "Muscle_pericyte"), Immune = c("T_NK", "Myeloid", "Mast"),
               Melanocytes = "Melanocytes")
REQUESTED <- c("D_Papilla", "D_Fib", "HF_ORS", "Mast")
TARGETS <- c("KIT", "BCHE", "PIK3R1", "ITPR1"); CONTEXT <- c("AR", "PTGDS")

rv <- fread(file.path(OUT, "resolvability.csv"))
sim <- fread(file.path(OUT, "insilico.csv"))
comp <- fread(file.path(OUT, "composition_change.csv"))
read_bulk <- function(gse) {   # same gene-level rule as 19 (one probe per gene, highest mean)
  e <- fread(file.path(PROC, paste0(gse, "_expr.csv"))); s <- fread(file.path(PROC, paste0(gse, "_samples.csv")))
  m <- as.matrix(e[, s$gsm, with = FALSE]); e[, mean := rowMeans(m)]
  e <- e[!is.na(symbol) & symbol != ""][order(-mean)][!duplicated(symbol)]
  m <- as.matrix(e[, s$gsm, with = FALSE]); rownames(m) <- e$symbol
  list(x = m, s = s)
}
B <- list(GSE36169 = read_bulk("GSE36169"), GSE90594 = read_bulk("GSE90594"))
frac <- function(gse, method) {
  f <- fread(file.path(OUT, sprintf("fractions_%s_%s.csv", gse, method)))
  m <- as.matrix(f[, -1]); rownames(m) <- f$gsm; m[B[[gse]]$s$gsm, , drop = FALSE]
}
to_groups <- function(m) sapply(GROUPS, function(g) rowSums(m[, intersect(g, colnames(m)), drop = FALSE]))

# ---------------- which units go into W ----------------
keep_sep <- intersect(REQUESTED, rv[resolvable == "resolvable", cell_type])
cat("requested types resolvable (kept separate):", if (length(keep_sep)) keep_sep else "none", "\n")
cat("D_Papilla: not in the reference (no DP population found; results/deconv/reference_dp_check.txt)\n")

# group-level resolvability (same criteria, on summed fractions)
gsim <- rbindlist(lapply(names(GROUPS), function(g) sim[cell_type %in% GROUPS[[g]],
  .(true = sum(true), bisque = sum(bisque), dtangle = sum(dtangle)), by = mixture][, group := g]))
rg <- gsim[, .(r_bisque = cor(true, bisque), r_dtangle = cor(true, dtangle)), by = group]
for (gse in names(B)) {
  rho <- sapply(names(GROUPS), function(g) cor(to_groups(frac(gse, "bisque"))[, g], to_groups(frac(gse, "dtangle"))[, g],
                                             method = "spearman"))
  rg[, paste0("rho_", gse) := rho[group]]
}
rg[, insilico_ok := r_bisque >= 0.8 & r_dtangle >= 0.8]
rg[, n_agree := (rho_GSE36169 >= 0.5) + (rho_GSE90594 >= 0.5)]
rg[, resolvable := fifelse(insilico_ok & n_agree == 2, "resolvable", fifelse(insilico_ok & n_agree == 1, "weak", "not resolvable"))]
fwrite(rg, file.path(OUT, "resolvability_groups.csv"))
print(rg[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

# group-level composition change (same tests as 19)
gcomp <- rbindlist(lapply(names(B), function(gse) {
  f <- to_groups(frac(gse, "bisque")); s <- B[[gse]]$s
  rbindlist(lapply(names(GROUPS), function(g) {
    if (gse == "GSE36169") {
      w <- dcast(data.table(subject = s$subject, status = s$status, v = f[s$gsm, g]), subject ~ status, value.var = "v")
      tt <- t.test(w$Bald - w$Haired); h <- mean(w$Haired); d <- mean(w$Bald - w$Haired)
    } else {
      a <- s$gsm[s$status == "AGA"]; hh <- s$gsm[s$status == "Healthy"]
      tt <- t.test(f[a, g], f[hh, g]); h <- mean(f[hh, g]); d <- mean(f[a, g]) - mean(f[hh, g])
    }
    data.table(dataset = gse, group = g, mean_haired = h, diff = d, ci_low = tt$conf.int[1], ci_high = tt$conf.int[2],
               p = tt$p.value)
  }))
}))
gcomp[, fdr := p.adjust(p, "BH"), by = dataset]
gcomp <- merge(gcomp, rg[, .(group, resolvable)], by = "group")
gcomp[, flag := fifelse(resolvable == "not resolvable", "not resolvable: no claim",
                fifelse(dataset == "GSE36169", "underpowered (5 pairs)", ""))]
fwrite(gcomp, file.path(OUT, "composition_change_groups.csv"))
print(gcomp[order(dataset, group), .(dataset, group, haired = round(mean_haired, 3), diff = round(diff, 3),
                                    ci_low = round(ci_low, 3), ci_high = round(ci_high, 3), p = signif(p, 2), resolvable)])

# ---------------- (b) TCA, GSE90594 ----------------
units <- c(setNames(as.list(keep_sep), keep_sep),
           lapply(GROUPS, function(g) setdiff(g, keep_sep)))
units <- units[vapply(units, length, 1L) > 0]
f90 <- frac("GSE90594", "bisque")
W <- sapply(units, function(u) rowSums(f90[, u, drop = FALSE])); W <- W / rowSums(W)
s90 <- B$GSE90594$s
X <- B$GSE90594$x
X <- X[apply(X, 1, sd) > 0, ]
C1 <- matrix(as.numeric(s90$status == "AGA"), ncol = 1, dimnames = list(s90$gsm, "AGA"))
cat("TCA: GSE90594,", nrow(X), "genes,", ncol(W), "units:", paste(colnames(W), collapse = ", "), "\n")
fit <- tca(X = X, W = W, C1 = C1, refit_W = FALSE, verbose = FALSE, log_file = NULL)
tc <- rbindlist(lapply(seq_len(ncol(W)), function(j) data.table(
  gene = rownames(X), unit = colnames(W)[j], gamma = fit$gammas_hat[, j], p = fit$gammas_hat_pvals[, j])))
tc[, fdr := p.adjust(p, "BH"), by = unit]
unit_res <- rbind(rv[cell_type %in% keep_sep, .(unit = cell_type, resolvable)], rg[, .(unit = group, resolvable)])
tc <- merge(tc, unit_res, by = "unit", all.x = TRUE)
fwrite(tc, file.path(OUT, "tca_GSE90594.csv.gz"))
print(tc[, .(n_genes = .N, n_fdr05 = sum(fdr < 0.05), n_p01 = sum(p < 0.01), resolvable = resolvable[1]), by = unit])

# calibration: permuted labels (balanced: 14 AGA, 14 healthy)
cal <- rbindlist(lapply(1:5, function(i) {
  C1p <- C1; C1p[, 1] <- sample(C1[, 1])
  fp <- tca(X = X, W = W, C1 = C1p, refit_W = FALSE, verbose = FALSE, log_file = NULL)
  data.table(perm = i, unit = colnames(W), frac_p05 = colMeans(fp$gammas_hat_pvals < 0.05),
             n_fdr05 = colSums(matrix(p.adjust(fp$gammas_hat_pvals, "BH"), ncol = ncol(W)) < 0.05))
}))
fwrite(cal, file.path(OUT, "tca_calibration.csv"))
print(cal[, .(mean_frac_p05 = round(mean(frac_p05), 3), max_n_fdr05 = max(n_fdr05)), by = unit])

# ---------------- (c) targets ----------------
ex <- fread(file.path(OUT, "reference_gene_expression.csv"))
cpm <- dcast(ex, gene ~ cell_type, value.var = "cpm_pooled")
limma_fit <- function(gse, extra = NULL) {
  s <- B[[gse]]$s; x <- B[[gse]]$x
  df <- data.frame(status = factor(s$status, levels = if (gse == "GSE36169") c("Haired", "Bald") else c("Healthy", "AGA")))
  if (gse == "GSE36169") df$subject <- factor(s$subject)
  if (!is.null(extra)) df <- cbind(df, extra[s$gsm, , drop = FALSE])
  des <- model.matrix(~ ., data = df)
  fit <- eBayes(lmFit(x, des), trend = TRUE, robust = TRUE)
  coef <- grep("^status", colnames(des), value = TRUE)
  topTable(fit, coef = coef, number = Inf, sort.by = "none", confint = TRUE)
}
base <- lapply(names(B), limma_fit); names(base) <- names(B)
rows <- list()
for (gn in c(TARGETS, CONTEXT)) {
  e <- unlist(cpm[gene == gn, -1])
  for (gse in names(B)) {
    s <- B[[gse]]$s; fb <- frac(gse, "bisque")
    ref_grp <- if (gse == "GSE36169") s$gsm[s$status == "Haired"] else s$gsm[s$status == "Healthy"]
    share <- e[colnames(fb)] * colMeans(fb[ref_grp, , drop = FALSE]); share <- share / sum(share)
    top <- names(which.max(share))
    adj <- limma_fit(gse, fb[, top, drop = FALSE])
    adj_all <- if (gse == "GSE90594") limma_fit(gse, to_groups(fb)[, setdiff(names(GROUPS), "Epithelial"), drop = FALSE]) else NULL
    u <- base[[gse]][gn, ]; a <- adj[gn, ]
    cc <- comp[dataset == gse & cell_type == top]
    grp <- names(GROUPS)[vapply(GROUPS, function(g) top %in% g, TRUE)]
    tcr <- if (gse == "GSE90594") tc[gene == gn & unit == grp] else NULL
    rows[[paste(gn, gse)]] <- data.table(
      gene = gn, role = if (gn %in% TARGETS) "shortlist target" else "context",
      dataset = gse, top_share_type = top, top_share = share[top],
      shares = paste(sprintf("%s %.0f%%", names(sort(share, decreasing = TRUE))[1:3], 100 * sort(share, decreasing = TRUE)[1:3]), collapse = "; "),
      top_type_resolvable = rv[cell_type == top, resolvable],
      top_type_frac_diff = cc$diff, top_type_frac_ci = sprintf("%.3f to %.3f", cc$ci_low, cc$ci_high),
      logFC = u$logFC, logFC_p = u$P.Value,
      logFC_adj_top = a$logFC, adj_ci = sprintf("%.2f to %.2f", a$CI.L, a$CI.R), adj_p = a$P.Value,
      retained = a$logFC / u$logFC,
      logFC_adj_groups = if (is.null(adj_all)) NA_real_ else adj_all[gn, "logFC"],
      tca_unit = if (is.null(tcr) || !nrow(tcr)) NA_character_ else grp,
      tca_gamma = if (is.null(tcr) || !nrow(tcr)) NA_real_ else tcr$gamma,
      tca_p = if (is.null(tcr) || !nrow(tcr)) NA_real_ else tcr$p)
  }
}
T <- rbindlist(rows)
cls <- T[, {
  frac_moves <- all(sign(top_type_frac_diff) == sign(logFC)) &&
    any(sapply(top_type_frac_ci, function(z) { v <- as.numeric(strsplit(z, " to ")[[1]]); prod(v) > 0 }))
  compo <- frac_moves && all(retained < 0.5)
  within <- !compo && any(retained >= 0.5 & adj_p < 0.05) && all(sign(logFC_adj_top) == sign(logFC)) &&
    all(sign(logFC) == sign(logFC[1]))
  .(call = if (compo) "composition" else if (within) "within-cell" else "unresolved",
    same_top_type = uniqueN(top_share_type) == 1)
}, by = gene]
T <- merge(T, cls, by = "gene", sort = FALSE)
T[, flag := paste0(fifelse(top_type_resolvable == "not resolvable", "expressing type not resolvable; ", ""),
                   fifelse(dataset == "GSE36169", "5 pairs, underpowered; ", ""),
                   fifelse(!same_top_type, "top type differs between datasets; ", ""))]
fwrite(T, file.path(OUT, "targets_composition.csv"))
print(T[, .(gene, dataset, top_share_type, top = round(top_share, 2), frac_diff = round(top_type_frac_diff, 3),
            logFC = round(logFC, 2), adj = round(logFC_adj_top, 2), retained = round(retained, 2),
            adj_p = signif(adj_p, 2), tca_gamma = round(tca_gamma, 2), tca_p = signif(tca_p, 2), call)])
