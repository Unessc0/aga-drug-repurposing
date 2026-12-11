"""18_scref_build.py — healthy human scalp single-cell reference for deconvolution (GSE212447 healthy samples).

Steps (RESEARCH_LOG 2026-12-10; the labelling rule was revised once, before any deconvolution, see the log):
  QC 200-6,000 genes, <20% mito, genes in >=3 cells; scrublet doublets removed per sample; normalize 1e4 + log1p;
  2,000 HVGs (seurat_v3, batch = sample); 30 PCs; Harmony by sample; Leiden 0.5 -> compartments; Leiden 1.0 within
  each compartment -> subclusters, labelled by these rules:
    1. mixed: the subcluster's best compartment score is not its own compartment, or a second compartment scores
       >= 0.3 and >= half the best -> excluded (doublets / contamination; scrublet called very few doublets)
    2. low quality: median mito >= 10% or >= 3 of its top 8 genes are MT-/MTRNR2L/MALAT1 -> excluded
    3. a specialised type (e.g. D_Papilla, D_Sheath, HF_ORS) needs its marker-set score >= 0.3 and the highest among
       the specialised sets; otherwise the subcluster gets the best-scoring default type of its compartment
  Types with <30 cells or present (>=3 cells) in <3 donors are merged into their parent type.
  Marker sets follow Ober-Reynolds' vocabulary (GitHub GreenleafLab/scScalpChromatin, cluster_labels.R).
Input : data/raw/GSE212447/ (17_scref_download.py)
Output: results/deconv/reference_cells.csv            cells per type x donor (excluded cells listed by reason)
        results/deconv/reference_clusters.csv         subcluster audit: scores, top genes, label, reason
        results/deconv/reference_dp_check.txt         is there a dermal papilla population at all?
        results/deconv/reference_markers.csv          top 50 markers per type (Wilcoxon vs rest)
        results/deconv/reference_gene_expression.csv  targets + context genes: CPM and % cells per type
        data/processed/scref/pseudobulk_counts.csv.gz genes x (donor|type) summed counts
        data/processed/scref/sc_counts_markers.mtx + cells.csv + genes.txt  per-cell counts of marker genes (for Bisque)
"""
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE212447"
PROC = ROOT / "data" / "processed" / "scref"
OUT = ROOT / "results" / "deconv"
PROC.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
SEED = 20261210
SAMPLES = {"GSM6532923": "C_PB1", "GSM6532924": "C_PB2", "GSM6532925": "C_PB3",
           "GSM6532926": "C_SD1", "GSM6532927": "C_SD2", "GSM6532928": "C_SD3"}
CACHE = PROC / "stage1_qc_harmony.h5ad"  # QC + doublets + normalization + Harmony + neighbors (delete to recompute)

COMPARTMENT = {  # level 1
    "Keratinocyte": ["KRT5", "KRT14", "KRT1", "KRT10", "KRT17", "SFN"],
    "Glands": ["KRT7", "KRT8", "KRT18", "KRT19", "AQP5", "SCGB2A2", "DCD", "MUCL1"],
    "Fibroblast": ["PDGFRA", "DCN", "LUM", "COL1A2", "COL1A1", "APOD"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "LYVE1", "PROX1", "CCL21"],
    "Mural": ["ACTA2", "MYH11", "TAGLN", "RGS5", "DES"],
    "Melanocyte": ["PMEL", "MLANA", "DCT", "TYRP1"],
    "Immune": ["PTPRC", "CD3D", "CD68", "LYZ", "JCHAIN", "MZB1"],
    "Mast": ["TPSAB1", "CPA3", "MS4A2", "HDC"],
}
# per compartment: (default types, specialised types)
TYPES = {
    "Keratinocyte": ({"Kc_basal": ["KRT5", "KRT14", "COL17A1"], "Kc_spinous": ["KRT1", "KRT10"]},
                     {"HF_ORS": ["SOX9", "KRT75", "LHX2", "KRT6B", "KRT17", "LGR5"],
                      "HF_matrix_IRS": ["KRT35", "KRT85", "KRT71", "TCHH", "MSX2"],
                      "Sebaceous": ["MGST1", "ACSBG1", "CYP4F8", "PPARG", "FADS2"]}),
    "Glands": ({"Eccrine": ["AQP5", "KRT7", "KRT19", "SCGB2A2", "DCD", "MUCL1"]}, {}),
    "Fibroblast": ({"D_Fib": ["PDGFRA", "DCN", "LUM", "APOD"]},
                   {"D_Sheath": ["COL11A1", "EDNRA", "ACTA2"], "D_Papilla": ["HHIP", "PTCH1", "CORIN", "SOX2", "WIF1"]}),
    "Endothelial": ({"Vasc_endo": ["PECAM1", "VWF", "CDH5"]}, {"Lymph_endo": ["LYVE1", "PROX1", "CCL21"]}),
    "Mural": ({"Muscle_pericyte": ["ACTA2", "MYH11", "TAGLN", "RGS5"]}, {}),
    "Melanocyte": ({"Melanocytes": ["PMEL", "MLANA", "DCT", "TYRP1"]}, {}),
    "Immune": ({"T_NK": ["CD3D", "CD3E", "NKG7", "GNLY"], "Myeloid": ["CD68", "CD14", "LYZ", "CD1C", "CD207"]},
               {"Plasma_B": ["JCHAIN", "MZB1", "MS4A1"]}),
    "Mast": ({"Mast": ["TPSAB1", "CPA3", "MS4A2", "KIT"]}, {}),
}
PARENT = {"HF_matrix_IRS": "HF_ORS", "Sebaceous": "HF_ORS", "D_Papilla": "D_Fib", "D_Sheath": "D_Fib",
          "Lymph_endo": "Vasc_endo", "Plasma_B": "T_NK", "Mast": "Myeloid", "Kc_spinous": "Kc_basal",
          "HF_ORS": "Kc_basal", "Eccrine": "Kc_basal", "Melanocytes": "Kc_basal", "Muscle_pericyte": "Vasc_endo"}
SPECIALISED_MIN, MIXED_MIN, MIXED_RATIO, MITO_MAX = 0.3, 0.3, 0.5, 10.0
GENES_OF_INTEREST = ["KIT", "BCHE", "PIK3R1", "ITPR1", "AR", "PTGDS", "SRD5A2", "HPGDS"]
MIN_CELLS, MIN_DONORS, PRESENT = 30, 3, 3


def load() -> sc.AnnData:
    ads = []
    for gsm, name in SAMPLES.items():
        a = sc.read_10x_mtx(RAW, prefix=f"{gsm}_{name}_", var_names="gene_symbols", make_unique=True)
        a.obs_names = [f"{name}_{b}" for b in a.obs_names]
        a.obs["sample"] = name
        ads.append(a)
    ad = sc.concat(ads, join="outer")
    ad.obs["sample"] = ad.obs["sample"].astype("category")
    return ad


def stage1() -> sc.AnnData:
    if CACHE.exists():
        return sc.read_h5ad(CACHE)
    ad = load()
    n0 = ad.n_obs
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    ad = ad[(ad.obs.n_genes_by_counts >= 200) & (ad.obs.n_genes_by_counts <= 6000) & (ad.obs.pct_counts_mt < 20)].copy()
    sc.pp.filter_genes(ad, min_cells=3)
    n_qc = ad.n_obs
    sc.pp.scrublet(ad, batch_key="sample", random_state=SEED)
    ad = ad[~ad.obs.predicted_doublet].copy()
    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, flavor="seurat_v3", layer="counts", batch_key="sample")
    sc.pp.pca(ad, n_comps=30, mask_var="highly_variable", random_state=SEED)
    sc.external.pp.harmony_integrate(ad, "sample", random_state=SEED)
    sc.pp.neighbors(ad, use_rep="X_pca_harmony", random_state=SEED)
    ad.uns["stage1_log"] = f"cells: {n0} loaded -> {n_qc} after QC -> {ad.n_obs} after doublet removal; genes {ad.n_vars}"
    ad.write_h5ad(CACHE, compression="gzip")
    return ad


def score(ad, sets, prefix="s_"):
    for name, genes in sets.items():
        g = [x for x in genes if x in ad.var_names]
        sc.tl.score_genes(ad, g, score_name=f"{prefix}{name}", random_state=SEED, use_raw=False)
    return [f"{prefix}{n}" for n in sets]


def top_genes(ad, key, n=8):
    if ad.obs[key].nunique() < 2:
        return {c: "" for c in ad.obs[key].cat.categories}
    sc.tl.rank_genes_groups(ad, key, method="wilcoxon", use_raw=False)
    return {g: ", ".join(sc.get.rank_genes_groups_df(ad, g).names.head(n)) for g in ad.obs[key].cat.categories}


def main() -> None:
    sc.settings.verbosity = 1
    ad = stage1()
    print(ad.uns["stage1_log"])
    comp_cols = score(ad, COMPARTMENT, "c_")

    # level 1: compartments (argmax of z-scored cluster means; every compartment is a large, distinct population)
    sc.tl.leiden(ad, resolution=0.5, flavor="igraph", n_iterations=2, random_state=SEED, key_added="leiden1")
    m1 = ad.obs.groupby("leiden1", observed=True)[comp_cols].mean()
    z1 = (m1 - m1.mean()) / m1.std(ddof=0)
    ad.obs["compartment"] = ad.obs.leiden1.map(z1.idxmax(axis=1).str[2:]).astype(str)

    # level 2: subclusters within each compartment, labelled by the rules in the docstring
    ad.obs["cell_type"], ad.obs["subcluster"], audit = "", "", []
    for c, (defaults, special) in TYPES.items():
        idx = (ad.obs.compartment == c).values
        if idx.sum() == 0:
            continue
        sub = ad[idx].copy()
        if sub.n_obs >= 50:
            sc.pp.neighbors(sub, use_rep="X_pca_harmony", random_state=SEED)
            sc.tl.leiden(sub, resolution=1.0, flavor="igraph", n_iterations=2, random_state=SEED, key_added="sub")
        else:
            sub.obs["sub"] = pd.Categorical(["0"] * sub.n_obs)
        dcols, scols = score(sub, defaults), score(sub, special)
        g = sub.obs.groupby("sub", observed=True)
        m = g[comp_cols + dcols + scols].mean()
        mito = g["pct_counts_mt"].median()
        tops = top_genes(sub, "sub")
        lab = {}
        for cl in m.index:
            cs = m.loc[cl, comp_cols].sort_values(ascending=False)
            best, second = cs.index[0][2:], cs.iloc[1]
            n_mt = sum(t.startswith(("MT-", "MTRNR2L", "MALAT1")) for t in tops[cl].split(", "))
            if best != c or (second >= MIXED_MIN and second >= MIXED_RATIO * cs.iloc[0]):
                lab[cl], why = "excluded_mixed", f"best compartment {best} ({cs.iloc[0]:.2f}), next {cs.index[1][2:]} ({second:.2f})"
            elif mito[cl] >= MITO_MAX or n_mt >= 3:
                lab[cl], why = "excluded_lowquality", f"median mito {mito[cl]:.1f}%, {n_mt} MT/MALAT1 genes in top 8"
            elif scols and m.loc[cl, scols].max() >= SPECIALISED_MIN:
                lab[cl], why = m.loc[cl, scols].idxmax()[2:], f"specialised score {m.loc[cl, scols].max():.2f}"
            else:
                lab[cl] = m.loc[cl, dcols].idxmax()[2:]
                why = "default" + (f" (best specialised {m.loc[cl, scols].idxmax()[2:]} {m.loc[cl, scols].max():.2f} < {SPECIALISED_MIN})" if scols else "")
            audit.append({"compartment": c, "subcluster": f"{c}:{cl}", "n_cells": int((sub.obs["sub"] == cl).sum()),
                          "label": lab[cl], "reason": why, "median_mito": round(mito[cl], 1),
                          **{k[2:]: round(v, 3) for k, v in m.loc[cl].items()}, "top_genes": tops[cl]})
        ad.obs.loc[idx, "cell_type"] = sub.obs["sub"].map(lab).astype(str).values
        ad.obs.loc[idx, "subcluster"] = (c + ":" + sub.obs["sub"].astype(str)).values
    pd.DataFrame(audit).to_csv(OUT / "reference_clusters.csv", index=False)

    # is there a dermal papilla population? (cell-level check, reported whatever the cluster rule says)
    fb = ad[ad.obs.compartment == "Fibroblast"]
    core = [x for x in ["HHIP", "PTCH1", "CORIN", "SOX2", "WIF1"] if x in ad.var_names]
    k = (fb[:, core].layers["counts"] > 0).sum(axis=1).A1 if sp.issparse(fb.layers["counts"]) else None
    dp_sub = pd.DataFrame(audit).query("compartment == 'Fibroblast'")
    (OUT / "reference_dp_check.txt").write_text(
        f"Fibroblast-compartment cells: {fb.n_obs}\n"
        f"Cells expressing >=2 / >=3 of the 5 core DP markers ({', '.join(core)}): {(k >= 2).sum()} / {(k >= 3).sum()}\n"
        f"Highest D_Papilla set score of any fibroblast subcluster: {dp_sub['D_Papilla'].max():.3f} "
        f"(threshold for a DP label {SPECIALISED_MIN})\n"
        f"% of each core marker's expressing cells: "
        + ", ".join(f"{gn} {100 * (fb[:, gn].layers['counts'] > 0).mean():.1f}%" for gn in core) + "\n")

    keep = ~ad.obs.cell_type.str.startswith("excluded")
    excl = ad.obs.loc[~keep, "cell_type"].value_counts().to_dict()
    ad = ad[keep].copy()
    merged = []
    for _ in range(3):  # a merge can make a parent big enough, or feed a parent that is itself too small
        ct = pd.crosstab(ad.obs.cell_type, ad.obs["sample"])
        bad = [t for t in ct.index if ct.loc[t].sum() < MIN_CELLS or (ct.loc[t] >= PRESENT).sum() < MIN_DONORS]
        if not bad:
            break
        for t in bad:
            merged.append(f"{t} ({int(ct.loc[t].sum())} cells, {(ct.loc[t] >= PRESENT).sum()} donors) -> {PARENT.get(t)}")
            ad.obs.loc[ad.obs.cell_type == t, "cell_type"] = PARENT.get(t, t)
    ad.obs["cell_type"] = ad.obs.cell_type.astype("category")
    ct = pd.crosstab(ad.obs.cell_type, ad.obs["sample"], margins=True, margins_name="total")
    ct.to_csv(OUT / "reference_cells.csv")
    with open(OUT / "reference_cells.csv", "a", newline="\n") as f:
        f.write(f"# excluded cells: {excl}\n# merged: {merged or 'none'}\n")
    print(f"excluded: {excl}\nmerged: {merged or 'none'}")
    print(ct.to_string())
    print((OUT / "reference_dp_check.txt").read_text())

    # markers per final type
    sc.tl.rank_genes_groups(ad, "cell_type", method="wilcoxon", use_raw=False, pts=True)
    mk = []
    for t in ad.obs.cell_type.cat.categories:
        d = sc.get.rank_genes_groups_df(ad, t)
        d = d[(d.pvals_adj < 0.05) & (d.logfoldchanges > 1)].head(50)
        d.insert(0, "cell_type", t)
        mk.append(d)
    mk = pd.concat(mk)
    mk.to_csv(OUT / "reference_markers.csv", index=False, float_format="%.4g")
    print("markers per type:", mk.groupby("cell_type").size().to_dict())

    # pseudobulk counts per donor x type (all genes)
    counts = ad.layers["counts"].tocsr()
    groups = ad.obs["sample"].astype(str) + "|" + ad.obs.cell_type.astype(str)
    pb = pd.DataFrame({g: np.asarray(counts[(groups == g).values].sum(axis=0)).ravel()
                       for g in sorted(groups.unique())}, index=ad.var_names)
    pb.to_csv(PROC / "pseudobulk_counts.csv.gz")

    # genes of interest: CPM per type (donors pooled) and % cells expressing
    lib = np.asarray(counts.sum(axis=1)).ravel()
    rows = []
    for gname in [x for x in GENES_OF_INTEREST if x in ad.var_names]:
        x = counts[:, ad.var_names.get_loc(gname)].toarray().ravel()
        for t in ad.obs.cell_type.cat.categories:
            i = (ad.obs.cell_type == t).values
            rows.append({"gene": gname, "cell_type": t, "n_cells": int(i.sum()),
                         "cpm_pooled": x[i].sum() / lib[i].sum() * 1e6, "pct_cells_expressing": (x[i] > 0).mean() * 100})
    pd.DataFrame(rows).to_csv(OUT / "reference_gene_expression.csv", index=False, float_format="%.4g")

    # per-cell counts of marker genes (+ genes of interest) for Bisque
    genes = sorted(set(mk.names) | {x for x in GENES_OF_INTEREST if x in ad.var_names})
    jj = [ad.var_names.get_loc(x) for x in genes]
    scipy.io.mmwrite(PROC / "sc_counts_markers.mtx", sp.csr_matrix(counts[:, jj]).astype(np.int32))
    (PROC / "genes.txt").write_text("\n".join(genes) + "\n")
    ad.obs[["sample", "compartment", "subcluster", "cell_type", "total_counts", "pct_counts_mt"]].to_csv(PROC / "cells.csv")
    print(f"saved: {len(genes)} marker genes x {ad.n_obs} cells; pseudobulk {pb.shape}")


if __name__ == "__main__":
    main()
