"""21_deconv_markercheck_fig.py — POST-HOC marker check for part (c), and the composition figure.

Why post hoc (RESEARCH_LOG 2026-12-10): the pre-set rule in 20_deconv_ctsde.R adjusts each target for the Bisque
fraction of its main expressing cell type, but those types (Mast for KIT, D_Fib for BCHE, ...) did not pass the
resolvability bar, so an adjustment can leave a composition effect in place. Independent check, no deconvolution:
do the most specific reference markers of the expressing cell type (top 10 by Wilcoxon score, the gene itself and
the other targets/context genes excluded) move in the bulk data as much as the target does?
  "markers support composition" = median marker logFC >= 50% of the target's logFC, same sign, in BOTH datasets.
Input : results/deconv/targets_composition.csv, reference_markers.csv, reference_gene_expression.csv,
        composition_change.csv, composition_change_groups.csv; results/signature.csv (phase-1 per-dataset DE)
Output: results/deconv/targets_marker_proxy.csv, results/deconv/composition_change.png
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "deconv"
DATASETS = ["GSE36169", "GSE90594"]
GENES = ["KIT", "BCHE", "PIK3R1", "ITPR1", "AR", "PTGDS"]
BLUE, INK, INK2, GRID = "#257de0", "#191919", "#666666", "#e7e7e7"   # phase-1 validated slots / inks
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "text.color": INK})


def marker_proxy() -> pd.DataFrame:
    T = pd.read_csv(OUT / "targets_composition.csv")
    mk = pd.read_csv(OUT / "reference_markers.csv").sort_values("scores", ascending=False)
    ex = pd.read_csv(OUT / "reference_gene_expression.csv")
    sig = pd.read_csv(ROOT / "results/signature.csv", low_memory=False)
    de = sig[sig.dataset.isin(DATASETS)].set_index(["dataset", "gene_symbol"])[["logFC", "fdr"]]
    rows = []
    for gene in GENES:
        t = T[T.gene == gene]
        # top-2 expressing types by share of bulk signal (as computed in 20, GSE90594 shares; same order in both)
        types = [s.split(" ")[0] for s in t.shares.iloc[-1].split("; ")[:2]]
        for typ in types:
            share = float(t.shares.iloc[-1].split(f"{typ} ")[1].split("%")[0])
            for d in DATASETS:
                cand = [g for g in mk[mk.cell_type == typ].names if g not in GENES and (d, g) in de.index]
                m = de.loc[[(d, g) for g in cand[:10]]]
                g_lfc = de.loc[(d, gene), "logFC"] if (d, gene) in de.index else np.nan
                rows.append({"gene": gene, "expressing_type": typ, "share_pct": share, "dataset": d,
                             "gene_logFC": g_lfc, "gene_fdr": de.loc[(d, gene), "fdr"] if (d, gene) in de.index else np.nan,
                             "marker_median_logFC": m.logFC.median(), "markers_up_fdr05": int(((m.fdr < 0.05) & (m.logFC > 0)).sum()),
                             "markers_down_fdr05": int(((m.fdr < 0.05) & (m.logFC < 0)).sum()), "n_markers": len(m),
                             "markers": ", ".join(cand[:10])})
    P = pd.DataFrame(rows)
    P["ratio"] = P.marker_median_logFC / P.gene_logFC
    sup = P.groupby(["gene", "expressing_type"]).apply(
        lambda d: bool(((d.ratio >= 0.5) & (np.sign(d.marker_median_logFC) == np.sign(d.gene_logFC))).all()),
        include_groups=False).rename("markers_support_composition")
    P = P.join(sup, on=["gene", "expressing_type"])
    P.to_csv(OUT / "targets_marker_proxy.csv", index=False, float_format="%.4g")
    return P


def figure() -> None:
    fine = pd.read_csv(OUT / "composition_change.csv")
    grp = pd.read_csv(OUT / "composition_change_groups.csv").rename(columns={"group": "cell_type"})
    order = {"Epithelial": ["Kc_basal", "Kc_spinous", "HF_ORS", "Eccrine"], "Fibroblast": ["D_Fib", "D_Sheath"],
             "Immune": ["T_NK", "Myeloid", "Mast"], "Melanocytes": [], "Vascular": ["Vasc_endo", "Lymph_endo", "Muscle_pericyte"]}
    rows = []
    for g, kids in order.items():
        rows.append((g, True))
        rows += [(k, False) for k in kids]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 6.4), sharey=True)
    titles = {"GSE36169": "GSE36169: bald − haired, same 5 men (paired)",
              "GSE90594": "GSE90594: AGA − healthy, 14 vs 14 (unpaired)"}
    for ax, d in zip(axes, DATASETS):
        for i, (name, is_group) in enumerate(rows):
            src = grp if is_group else fine
            r = src[(src.dataset == d) & (src.cell_type == name)].iloc[0]
            y = len(rows) - 1 - i
            ok = r.resolvable in ("resolvable", "weak")
            ax.plot([100 * r.ci_low, 100 * r.ci_high], [y, y], color=BLUE, lw=2, solid_capstyle="round", zorder=2)
            ax.scatter(100 * r["diff"], y, s=64 if is_group else 40, zorder=3, linewidths=2,
                       facecolor=BLUE if ok else "white", edgecolor=BLUE)
            if r.resolvable == "resolvable":
                ax.annotate("resolvable", (100 * r.ci_high, y), xytext=(6, -3), textcoords="offset points",
                            fontsize=7, color=INK2)
        ax.axvline(0, color=INK2, lw=1, zorder=1)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_title(titles[d], fontsize=9, loc="left")
        ax.set_xlabel("change in estimated fraction (percentage points), 95% CI")
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([("" if g else "   ") + n.replace("_", " ") for n, g in reversed(rows)])
    for lab, (n, g) in zip(reversed(axes[0].get_yticklabels()), rows):
        if g:
            lab.set_fontweight("bold")
    h1 = plt.Line2D([], [], marker="o", ls="", markersize=7, markerfacecolor=BLUE, markeredgecolor=BLUE, mew=2,
                    label="resolvable (labelled) or weak")
    h2 = plt.Line2D([], [], marker="o", ls="", markersize=7, markerfacecolor="white", markeredgecolor=BLUE, mew=2,
                    label="not resolvable: no claim")
    fig.legend(handles=[h1, h2], loc="lower left", frameon=False, fontsize=8, ncol=2, bbox_to_anchor=(0.01, 0.0))
    fig.suptitle("Scalp cell-type composition, balding vs haired (Bisque deconvolution, healthy-scalp scRNA reference)",
                 x=0.01, ha="left", fontsize=10)
    fig.text(0.01, 0.935, "Bold = broad group (sum of its types). Dermal papilla: not present in the reference. "
             "GSE36169 has 5 pairs: underpowered.", fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.05, 1, 0.92))
    fig.savefig(OUT / "composition_change.png", dpi=200)


def main() -> None:
    P = marker_proxy()
    pd.set_option("display.width", 220)
    print(P[["gene", "expressing_type", "share_pct", "dataset", "gene_logFC", "marker_median_logFC",
             "markers_up_fdr05", "n_markers", "markers_support_composition"]].round(3).to_string(index=False))
    figure()
    print("figure: results/deconv/composition_change.png")


if __name__ == "__main__":
    main()
